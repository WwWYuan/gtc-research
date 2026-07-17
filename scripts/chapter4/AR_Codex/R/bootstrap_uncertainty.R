# Bootstrap-uncertainty experiment helpers.

ar_codex_boot_uncertainty_dirs <- function(mode = "production") {
  base_results <- file.path(AR_CODEX_ROOT, "results", "bootstrap_uncertainty", mode)
  base_plots <- file.path(AR_CODEX_ROOT, "plots", "bootstrap_uncertainty", mode)
  dirs <- list(
    results = base_results,
    raw = file.path(base_results, "raw"),
    plots = base_plots
  )
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
  dirs
}

ar_codex_boot_scenarios <- function() {
  list(
    equicorr_030 = function(d, labels) {
      S <- matrix(0.30, d, d)
      diag(S) <- 1
      S
    },
    equicorr_085 = function(d, labels) {
      S <- matrix(0.85, d, d)
      diag(S) <- 1
      S
    },
    ar1_075 = function(d, labels) {
      outer(seq_len(d), seq_len(d), function(i, j) 0.75^abs(i - j))
    },
    block_075_025 = function(d, labels) {
      S <- matrix(0.25, d, d)
      S[outer(labels, labels, "==")] <- 0.75
      diag(S) <- 1
      S
    }
  )
}

ar_codex_boot_nu_gaps <- function() {
  list(
    small_gap = c(4, 4, 5, 5, 6, 6, 8, 8, 8),
    medium_gap = c(2, 2, 4, 4, 7, 7, 12, 12, 12),
    large_gap = c(2, 2, 5, 5, 10, 10, 25, 25, 25)
  )
}

ar_codex_boot_settings <- function(mode = Sys.getenv("AR_CODEX_BOOT_MODE", unset = "production")) {
  mode <- tolower(mode)
  if (mode %in% c("smoke", "quick")) {
    n <- as.integer(Sys.getenv("AR_CODEX_BOOT_N", unset = "80"))
    B <- as.integer(Sys.getenv("AR_CODEX_BOOT_B", unset = "4"))
    reps <- as.integer(Sys.getenv("AR_CODEX_BOOT_REPS", unset = "2"))
    sigma_names <- ar_codex_parse_csv_env("AR_CODEX_BOOT_SIGMAS", "equicorr_030")
    gap_names <- ar_codex_parse_csv_env("AR_CODEX_BOOT_GAPS", "small_gap")
    mode <- "smoke"
  } else {
    n <- as.integer(Sys.getenv("AR_CODEX_BOOT_N", unset = "1000"))
    B <- as.integer(Sys.getenv("AR_CODEX_BOOT_B", unset = "100"))
    reps <- as.integer(Sys.getenv("AR_CODEX_BOOT_REPS", unset = "20"))
    sigma_names <- ar_codex_parse_csv_env(
      "AR_CODEX_BOOT_SIGMAS",
      c("equicorr_030", "equicorr_085", "ar1_075", "block_075_025")
    )
    gap_names <- ar_codex_parse_csv_env(
      "AR_CODEX_BOOT_GAPS",
      c("small_gap", "medium_gap", "large_gap")
    )
    mode <- "production"
  }

  list(
    mode = mode,
    n = n,
    B = B,
    reps = reps,
    q = 0.5,
    K_true = length(unique(AR_CODEX_TRUE_LABELS)),
    linkage = "complete",
    variants = c("V01", "V03", "V04", "V07", "V09a"),
    sigma_names = sigma_names,
    gap_names = gap_names,
    q_grid = AR_CODEX_Q_GRID,
    a = AR_CODEX_PSEUDOCOUNT,
    epsilon = AR_CODEX_EPSILON,
    seed_base = as.integer(Sys.getenv("AR_CODEX_BOOT_SEED", unset = "20260611"))
  )
}

ar_codex_boot_pair_table <- function(labels) {
  idx <- which(lower.tri(matrix(FALSE, length(labels), length(labels))), arr.ind = TRUE)
  data.frame(
    pair_id = seq_len(nrow(idx)),
    i = idx[, 1],
    j = idx[, 2],
    pair_type = ifelse(labels[idx[, 1]] == labels[idx[, 2]], "within", "between")
  )
}

ar_codex_boot_distance_one <- function(Ub, variant, settings) {
  d <- ncol(Ub)
  variant_internal <- if (identical(variant, "V09a")) "V09" else variant
  A <- B <- ell <- matrix(NA_real_, d, d)
  region <- matrix(NA_character_, d, d)
  q_ell <- q_A <- q_B <- NULL

  if (variant_internal %in% c("V01", "V03", "V04", "V09")) {
    cnt <- ar_codex_count_matrices(Ub, q = settings$q, region = "existing")
    A <- cnt$A
    B <- cnt$B
    ell <- ar_codex_safe_log_ratio(A, B, a = settings$a)
    diag(ell) <- 0
    D <- ar_codex_distance_from_counts(A, B, variant_internal, a = settings$a, epsilon = settings$epsilon)
  } else if (variant_internal == "V05") {
    q_count <- length(settings$q_grid)
    q_ell <- array(NA_real_, dim = c(d, d, q_count))
    q_A <- array(NA_real_, dim = c(d, d, q_count))
    q_B <- array(NA_real_, dim = c(d, d, q_count))
    values <- weights <- list()
    for (qq_idx in seq_along(settings$q_grid)) {
      cnt <- ar_codex_count_matrices(Ub, q = settings$q_grid[qq_idx], region = "existing")
      q_A[, , qq_idx] <- cnt$A
      q_B[, , qq_idx] <- cnt$B
      q_ell[, , qq_idx] <- ar_codex_safe_log_ratio(cnt$A, cnt$B, a = settings$a)
      for (i in seq_len(d - 1L)) {
        for (j in (i + 1L):d) {
          key <- paste(i, j, sep = "_")
          e <- ar_codex_safe_log_ratio(cnt$A[i, j], cnt$B[i, j], a = settings$a)
          se <- ar_codex_safe_se(cnt$A[i, j], cnt$B[i, j], a = settings$a)
          values[[key]] <- c(values[[key]], abs(e))
          weights[[key]] <- c(weights[[key]], 1 / (se^2 + settings$epsilon))
        }
      }
    }
    D <- ar_codex_weighted_profile_distance(values, weights, d)
  } else if (variant_internal == "V07") {
    tau <- suppressWarnings(stats::cor(Ub, method = "kendall"))
    rho <- sin(pi * tau / 2)
    A <- B <- ell <- matrix(NA_real_, d, d)
    D <- matrix(0, d, d)
    for (i in seq_len(d - 1L)) {
      for (j in (i + 1L):d) {
        reg <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
        cnt <- ar_codex_pair_counts(Ub[, i], Ub[, j], q = max(settings$q, 0.6), region = reg)
        A[i, j] <- cnt["A"]
        B[i, j] <- cnt["B"]
        A[j, i] <- cnt["B"]
        B[j, i] <- cnt["A"]
        e <- ar_codex_safe_log_ratio(cnt["A"], cnt["B"], a = settings$a)
        ell[i, j] <- e
        ell[j, i] <- -e
        D[i, j] <- D[j, i] <- abs(e)
        region[i, j] <- region[j, i] <- reg
      }
    }
    diag(A) <- diag(B) <- NA_real_
    diag(ell) <- 0
    diag(D) <- 0
    D <- ar_codex_symmetrise_distance(D)
  } else {
    stop("Unsupported bootstrap uncertainty variant: ", variant, call. = FALSE)
  }

  list(
    D = D, A = A, B = B, ell = ell, region = region,
    q_ell = q_ell, q_A = q_A, q_B = q_B,
    region_definition = AR_CODEX_C02_REGION_DEFINITION
  )
}

ar_codex_boot_compute_variant <- function(U, indices, variant, settings, true_labels) {
  d <- ncol(U)
  Bn <- nrow(indices)
  D_array <- array(NA_real_, dim = c(d, d, Bn))
  A_array <- B_array <- ell_array <- array(NA_real_, dim = c(d, d, Bn))
  region_array <- array(NA_character_, dim = c(d, d, Bn))
  q_ell_array <- q_A_array <- q_B_array <- NULL
  if (identical(variant, "V05")) {
    qn <- length(settings$q_grid)
    q_ell_array <- array(NA_real_, dim = c(d, d, qn, Bn))
    q_A_array <- q_B_array <- q_ell_array
  }
  labels_array <- matrix(NA_integer_, nrow = Bn, ncol = d)
  ari <- rep(NA_real_, Bn)
  sep <- rep(NA_real_, Bn)

  for (b in seq_len(Bn)) {
    one <- ar_codex_boot_distance_one(U[indices[b, ], , drop = FALSE], variant, settings)
    D_array[, , b] <- one$D
    A_array[, , b] <- one$A
    B_array[, , b] <- one$B
    ell_array[, , b] <- one$ell
    region_array[, , b] <- one$region
    if (!is.null(one$q_ell)) {
      q_ell_array[, , , b] <- one$q_ell
      q_A_array[, , , b] <- one$q_A
      q_B_array[, , , b] <- one$q_B
    }
    hc <- stats::hclust(stats::as.dist(one$D), method = settings$linkage)
    labs <- ar_codex_normalize_grouping(stats::cutree(hc, k = settings$K_true))
    labels_array[b, ] <- labs
    ari[b] <- mclust::adjustedRandIndex(labs, true_labels)
    low <- one$D[lower.tri(one$D)]
    pair_type <- ar_codex_boot_pair_table(true_labels)$pair_type
    sep[b] <- mean(low[pair_type == "between"], na.rm = TRUE) - mean(low[pair_type == "within"], na.rm = TRUE)
  }

  list(
    D_array = D_array,
    A_array = A_array,
    B_array = B_array,
    ell_array = ell_array,
    region_array = region_array,
    q_ell_array = q_ell_array,
    q_A_array = q_A_array,
    q_B_array = q_B_array,
    D_median = apply(D_array, c(1, 2), stats::median, na.rm = TRUE),
    labels_array = labels_array,
    bootstrap_ARI = ari,
    separation = sep
  )
}

ar_codex_boot_rep_path <- function(dirs, scenario, gap_name, rep_id) {
  file.path(dirs$raw, scenario, gap_name, sprintf("rep_%03d.rds", rep_id))
}

ar_codex_run_boot_uncertainty_compute <- function(settings, dirs, force = FALSE) {
  scenarios <- ar_codex_boot_scenarios()
  gaps <- ar_codex_boot_nu_gaps()
  manifest <- list()
  row_id <- 0L

  for (scenario in settings$sigma_names) {
    for (gap_name in settings$gap_names) {
      nu <- gaps[[gap_name]]
      true_labels <- as.integer(factor(nu, levels = unique(nu)))
      Sigma <- scenarios[[scenario]](length(nu), true_labels)
      for (rep_id in seq_len(settings$reps)) {
        row_id <- row_id + 1L
        seed <- settings$seed_base +
          match(scenario, names(scenarios)) * 100000L +
          match(gap_name, names(gaps)) * 10000L +
          rep_id
        path <- ar_codex_boot_rep_path(dirs, scenario, gap_name, rep_id)
        if (file.exists(path) && !force) {
          manifest[[row_id]] <- data.frame(
            scenario = scenario, gap = gap_name, rep = rep_id, seed = seed,
            path = path, status = "skipped_existing", stringsAsFactors = FALSE
          )
          next
        }
        dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
        set.seed(seed)
        U <- sim_grouped_t_copula(settings$n, nu, Sigma)
        indices <- matrix(sample.int(settings$n, settings$B * settings$n, replace = TRUE),
                          nrow = settings$B, ncol = settings$n)
        variants <- list()
        for (variant in settings$variants) {
          variants[[variant]] <- ar_codex_boot_compute_variant(U, indices, variant, settings, true_labels)
        }
        saveRDS(list(
          region_definition = AR_CODEX_C02_REGION_DEFINITION,
          scenario = scenario,
          gap = gap_name,
          rep = rep_id,
          seed = seed,
          settings = settings,
          nu = nu,
          S_true = true_labels,
          Sigma = Sigma,
          U = U,
          bootstrap_indices = indices,
          variants = variants
        ), path)
        manifest[[row_id]] <- data.frame(
          scenario = scenario, gap = gap_name, rep = rep_id, seed = seed,
          path = path, status = "computed", stringsAsFactors = FALSE
        )
      }
    }
  }
  out <- do.call(rbind, manifest)
  ar_codex_write_csv(out, file.path(dirs$results, "manifest.csv"))
  out
}

ar_codex_boot_summarise_vector <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    return(c(mean = NA_real_, median = NA_real_, trimmed_mean_10 = NA_real_,
             se = NA_real_, iqr = NA_real_, q05 = NA_real_, q95 = NA_real_))
  }
  c(
    mean = mean(x),
    median = stats::median(x),
    trimmed_mean_10 = mean(x, trim = 0.1),
    se = if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_,
    iqr = stats::IQR(x),
    q05 = unname(stats::quantile(x, 0.05, names = FALSE)),
    q95 = unname(stats::quantile(x, 0.95, names = FALSE))
  )
}

ar_codex_boot_load_raw <- function(dirs) {
  paths <- list.files(dirs$raw, pattern = "[.]rds$", recursive = TRUE, full.names = TRUE)
  lapply(paths, readRDS)
}

ar_codex_analyze_boot_uncertainty <- function(settings, dirs) {
  raw <- ar_codex_boot_load_raw(dirs)
  if (!length(raw)) stop("No bootstrap-uncertainty raw RDS files found.", call. = FALSE)

  pair_rows <- list()
  separation_rows <- list()
  beat_rows <- list()
  rank_rows <- list()
  co_rows <- list()
  validation_rows <- list()
  pr_id <- sep_id <- beat_id <- rank_id <- co_id <- val_id <- 0L

  for (obj in raw) {
    pair_tbl <- ar_codex_boot_pair_table(obj$S_true)
    dim_ok <- all(vapply(obj$variants, function(v) {
      identical(dim(v$D_array), c(length(obj$S_true), length(obj$S_true), settings$B))
    }, logical(1)))
    finite_ok <- all(vapply(obj$variants, function(v) all(is.finite(v$D_array)), logical(1)))
    same_index_ok <- identical(dim(obj$bootstrap_indices), c(settings$B, settings$n))
    cluster_ok <- all(vapply(obj$variants, function(v) {
      identical(dim(v$labels_array), c(settings$B, length(obj$S_true))) && !anyNA(v$labels_array)
    }, logical(1)))
    val_id <- val_id + 1L
    validation_rows[[val_id]] <- data.frame(
      scenario = obj$scenario, gap = obj$gap, rep = obj$rep, seed = obj$seed,
      dim_ok = dim_ok, finite_ok = finite_ok, same_index_ok = same_index_ok,
      bootstrap_cluster_ok = cluster_ok, stringsAsFactors = FALSE
    )

    sep_matrix <- matrix(NA_real_, nrow = settings$B, ncol = length(settings$variants))
    colnames(sep_matrix) <- settings$variants
    for (variant in settings$variants) {
      v <- obj$variants[[variant]]
      sep_matrix[, variant] <- v$separation
      for (p in seq_len(nrow(pair_tbl))) {
        vals <- v$D_array[pair_tbl$i[p], pair_tbl$j[p], ]
        s <- ar_codex_boot_summarise_vector(vals)
        pr_id <- pr_id + 1L
        pair_rows[[pr_id]] <- data.frame(
          scenario = obj$scenario, gap = obj$gap, rep = obj$rep, method = variant,
          pair_id = pair_tbl$pair_id[p], i = pair_tbl$i[p], j = pair_tbl$j[p],
          pair_type = pair_tbl$pair_type[p], t(s), stringsAsFactors = FALSE
        )
      }
      within <- which(pair_tbl$pair_type == "within")
      between <- which(pair_tbl$pair_type == "between")
      probs <- rep(NA_real_, settings$B)
      for (b in seq_len(settings$B)) {
        vals <- v$D_array[, , b]
        w <- vals[cbind(pair_tbl$i[within], pair_tbl$j[within])]
        be <- vals[cbind(pair_tbl$i[between], pair_tbl$j[between])]
        probs[b] <- mean(outer(be, w, ">"))
      }
      s_prob <- ar_codex_boot_summarise_vector(probs)
      s_sep <- ar_codex_boot_summarise_vector(v$separation)
      sep_id <- sep_id + 1L
      separation_rows[[sep_id]] <- data.frame(
        scenario = obj$scenario, gap = obj$gap, rep = obj$rep, method = variant,
        prob_between_gt_within_mean = s_prob["mean"],
        prob_between_gt_within_median = s_prob["median"],
        separation_mean = s_sep["mean"],
        separation_median = s_sep["median"],
        ARI_mean = mean(v$bootstrap_ARI, na.rm = TRUE),
        ARI_median = stats::median(v$bootstrap_ARI, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      M <- ar_codex_coclustering_matrix(split(v$labels_array, row(v$labels_array)))
      for (i in seq_len(nrow(M))) {
        for (j in seq_len(ncol(M))) {
          co_id <- co_id + 1L
          co_rows[[co_id]] <- data.frame(
            scenario = obj$scenario, gap = obj$gap, rep = obj$rep, method = variant,
            i = i, j = j, value = M[i, j], stringsAsFactors = FALSE
          )
        }
      }
    }

    ranks <- t(apply(-sep_matrix, 1, rank, ties.method = "average"))
    for (variant in settings$variants) {
      r <- ranks[, variant]
      rank_id <- rank_id + 1L
      rank_rows[[rank_id]] <- data.frame(
        scenario = obj$scenario, gap = obj$gap, rep = obj$rep, method = variant,
        mean_rank = mean(r, na.rm = TRUE),
        median_rank = stats::median(r, na.rm = TRUE),
        rank_sd = stats::sd(r, na.rm = TRUE),
        p_rank_1 = mean(r == 1, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }

    cmb <- utils::combn(settings$variants, 2)
    for (cc in seq_len(ncol(cmb))) {
      a <- cmb[1, cc]
      b <- cmb[2, cc]
      beat_id <- beat_id + 1L
      beat_rows[[beat_id]] <- data.frame(
        scenario = obj$scenario, gap = obj$gap, rep = obj$rep,
        variant_A = a, variant_B = b,
        p_A_beats_B = mean(sep_matrix[, a] > sep_matrix[, b], na.rm = TRUE),
        p_B_beats_A = mean(sep_matrix[, b] > sep_matrix[, a], na.rm = TRUE),
        p_tie = mean(sep_matrix[, a] == sep_matrix[, b], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }
  }

  pair_summary <- do.call(rbind, pair_rows)
  sep_summary <- do.call(rbind, separation_rows)
  beats <- do.call(rbind, beat_rows)
  ranks <- do.call(rbind, rank_rows)
  co <- do.call(rbind, co_rows)
  validation <- do.call(rbind, validation_rows)

  aggregate_pair <- stats::aggregate(
    pair_summary[c("mean", "median", "trimmed_mean_10", "se", "iqr", "q05", "q95")],
    pair_summary[c("scenario", "gap", "method", "pair_id", "i", "j", "pair_type")],
    mean,
    na.rm = TRUE
  )
  aggregate_sep <- stats::aggregate(
    sep_summary[c("prob_between_gt_within_mean", "prob_between_gt_within_median",
                  "separation_mean", "separation_median", "ARI_mean", "ARI_median")],
    sep_summary[c("scenario", "gap", "method")],
    mean,
    na.rm = TRUE
  )
  aggregate_beats <- stats::aggregate(
    beats[c("p_A_beats_B", "p_B_beats_A", "p_tie")],
    beats[c("scenario", "gap", "variant_A", "variant_B")],
    mean,
    na.rm = TRUE
  )
  aggregate_ranks <- stats::aggregate(
    ranks[c("mean_rank", "median_rank", "rank_sd", "p_rank_1")],
    ranks[c("scenario", "gap", "method")],
    mean,
    na.rm = TRUE
  )
  aggregate_co <- stats::aggregate(
    co["value"],
    co[c("scenario", "gap", "method", "i", "j")],
    mean,
    na.rm = TRUE
  )

  ar_codex_write_csv(validation, file.path(dirs$results, "validation_checks.csv"))
  ar_codex_write_csv(pair_summary, file.path(dirs$results, "pair_distance_summary_by_rep.csv"))
  ar_codex_write_csv(aggregate_pair, file.path(dirs$results, "pair_distance_uncertainty.csv"))
  ar_codex_write_csv(sep_summary, file.path(dirs$results, "between_within_probability_by_rep.csv"))
  ar_codex_write_csv(aggregate_sep, file.path(dirs$results, "between_within_probability.csv"))
  ar_codex_write_csv(beats, file.path(dirs$results, "matched_variant_beats_by_rep.csv"))
  ar_codex_write_csv(aggregate_beats, file.path(dirs$results, "matched_variant_beats.csv"))
  ar_codex_write_csv(ranks, file.path(dirs$results, "rank_stability_by_rep.csv"))
  ar_codex_write_csv(aggregate_ranks, file.path(dirs$results, "rank_stability.csv"))
  ar_codex_write_csv(co, file.path(dirs$results, "coclustering_stability_by_rep.csv"))
  ar_codex_write_csv(aggregate_co, file.path(dirs$results, "coclustering_stability.csv"))

  ar_codex_plot_boot_uncertainty(aggregate_pair, aggregate_co, dirs)
  list(
    validation = validation,
    pair_distance_uncertainty = aggregate_pair,
    between_within_probability = aggregate_sep,
    matched_variant_beats = aggregate_beats,
    rank_stability = aggregate_ranks,
    coclustering_stability = aggregate_co
  )
}

ar_codex_plot_boot_uncertainty <- function(pair_uncertainty, coclustering, dirs) {
  pair_uncertainty$pair <- paste(pair_uncertainty$i, pair_uncertainty$j, sep = "-")
  pair_uncertainty$scenario_gap <- paste(pair_uncertainty$scenario, pair_uncertainty$gap, sep = " / ")
  p_unc <- ggplot2::ggplot(pair_uncertainty, ggplot2::aes(pair, method, fill = iqr)) +
    ggplot2::geom_tile() +
    ggplot2::facet_wrap(~ scenario_gap, scales = "free_x") +
    ggplot2::scale_fill_viridis_c(option = "C") +
    ggplot2::labs(x = "Pair", y = "Variant", fill = "IQR") +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
  ar_codex_save_plot(p_unc, file.path(dirs$plots, "pairwise_uncertainty_iqr"), width = 14, height = 8)

  coclustering$pair <- paste(coclustering$i, coclustering$j, sep = "-")
  coclustering$scenario_gap <- paste(coclustering$scenario, coclustering$gap, sep = " / ")
  p_co <- ggplot2::ggplot(coclustering, ggplot2::aes(factor(j), factor(i), fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::facet_grid(method ~ scenario_gap) +
    ggplot2::scale_fill_viridis_c(limits = c(0, 1), option = "B") +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "Variable", y = "Variable", fill = "Pr") +
    ggplot2::theme_minimal(base_size = 8)
  ar_codex_save_plot(p_co, file.path(dirs$plots, "bootstrap_coclustering_trueK"), width = 16, height = 10)
}
