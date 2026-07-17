# Method 3 uncertainty experiment v2 helpers.

ar_codex_unc_v2_dirs <- function(mode = Sys.getenv("AR_CODEX_UNC_V2_MODE", unset = "production")) {
  mode <- tolower(mode)
  if (mode %in% c("quick")) mode <- "smoke"
  dirs <- list(
    results = file.path(AR_CODEX_ROOT, "results", "bootstrap_uncertainty_v2", mode),
    raw = file.path(AR_CODEX_ROOT, "results", "bootstrap_uncertainty_v2", mode, "raw"),
    plots = file.path(AR_CODEX_ROOT, "plots", "bootstrap_uncertainty_v2", mode)
  )
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
  dirs
}

ar_codex_unc_v2_truth_cases <- function() {
  list(
    t_small_nu = list(nu = rep(3, AR_CODEX_DIM), role = "t_null"),
    t_large_nu = list(nu = rep(15, AR_CODEX_DIM), role = "t_null"),
    gt_small_gap = list(nu = c(4, 4, 5, 5, 6, 6, 8, 8, 8), role = "grouped"),
    gt_medium_gap = list(nu = c(2, 2, 4, 4, 7, 7, 12, 12, 12), role = "grouped"),
    gt_large_gap = list(nu = c(2, 2, 5, 5, 10, 10, 25, 25, 25), role = "grouped")
  )
}

ar_codex_unc_v2_sigma_scenarios <- function(include_random = FALSE) {
  base <- list(
    equicorr_030 = function(d, labels, seed = NULL) {
      S <- matrix(0.30, d, d)
      diag(S) <- 1
      list(Sigma = S, repair_status = "none", jitter = 0)
    },
    equicorr_085 = function(d, labels, seed = NULL) {
      S <- matrix(0.85, d, d)
      diag(S) <- 1
      list(Sigma = S, repair_status = "none", jitter = 0)
    },
    equicorr_neg_005 = function(d, labels, seed = NULL) {
      S <- matrix(-0.05, d, d)
      diag(S) <- 1
      list(Sigma = S, repair_status = "none", jitter = 0)
    },
    equicorr_neg_010 = function(d, labels, seed = NULL) {
      S <- matrix(-0.10, d, d)
      diag(S) <- 1
      list(Sigma = S, repair_status = "none", jitter = 0)
    },
    ar1_neg_075 = function(d, labels, seed = NULL) {
      S <- outer(seq_len(d), seq_len(d), function(i, j) (-0.75)^abs(i - j))
      list(Sigma = S, repair_status = "none", jitter = 0)
    },
    signed_factor_050 = function(d, labels, seed = NULL) {
      signs <- rep(c(1, -1, -1, 1, -1), length.out = d)
      alpha <- 0.5
      S <- (1 - alpha) * diag(d) + alpha * tcrossprod(signs)
      diag(S) <- 1
      list(Sigma = S, repair_status = "none", jitter = 0)
    }
  )
  if (isTRUE(include_random)) {
    base$random_mixed_pd <- function(d, labels, seed = NULL) {
      if (!is.null(seed)) set.seed(seed)
      best <- NULL
      for (attempt in seq_len(200L)) {
        Z <- matrix(stats::rnorm(d * d), d, d)
        S <- stats::cov2cor(crossprod(Z))
        signs <- sample(c(-1, 1), d, replace = TRUE)
        S <- S * tcrossprod(signs)
        diag(S) <- 1
        eig <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
        off <- S[lower.tri(S)]
        neg_prop <- mean(off < 0)
        cond <- max(eig) / min(eig)
        best <- list(Sigma = S, repair_status = "none", jitter = 0)
        if (min(eig) > 1e-5 && cond < 1e4 && neg_prop > 0.25 && neg_prop < 0.75) break
      }
      best
    }
  }
  base
}

ar_codex_unc_v2_settings <- function(mode = Sys.getenv("AR_CODEX_UNC_V2_MODE", unset = "production")) {
  mode <- tolower(mode)
  include_random <- identical(tolower(Sys.getenv("AR_CODEX_UNC_V2_INCLUDE_RANDOM", unset = "false")), "true")
  if (mode %in% c("smoke", "quick")) {
    primary_n <- as.integer(Sys.getenv("AR_CODEX_UNC_V2_N", unset = "80"))
    B <- as.integer(Sys.getenv("AR_CODEX_UNC_V2_B", unset = "3"))
    reps <- as.integer(Sys.getenv("AR_CODEX_UNC_V2_REPS", unset = "1"))
    sample_sizes <- as.integer(ar_codex_parse_csv_env(
      "AR_CODEX_UNC_V2_SAMPLE_SIZES",
      c(primary_n, max(10L, floor(primary_n / 2L)), max(10L, floor(primary_n / 4L)))
    ))
    scenario_names <- ar_codex_parse_csv_env("AR_CODEX_UNC_V2_SIGMAS", "equicorr_neg_005")
    truth_names <- ar_codex_parse_csv_env("AR_CODEX_UNC_V2_TRUTHS", c("t_small_nu", "gt_medium_gap"))
    mode <- "smoke"
    workers <- as.integer(Sys.getenv("AR_CODEX_UNC_V2_WORKERS", unset = "1"))
  } else {
    primary_n <- as.integer(Sys.getenv("AR_CODEX_UNC_V2_N", unset = "1000"))
    B <- as.integer(Sys.getenv("AR_CODEX_UNC_V2_B", unset = "100"))
    reps <- as.integer(Sys.getenv("AR_CODEX_UNC_V2_REPS", unset = "20"))
    sample_sizes <- as.integer(ar_codex_parse_csv_env("AR_CODEX_UNC_V2_SAMPLE_SIZES", c(1000, 500, 200)))
    scenario_names <- ar_codex_parse_csv_env(
      "AR_CODEX_UNC_V2_SIGMAS",
      c("equicorr_neg_005", "equicorr_neg_010", "ar1_neg_075", "signed_factor_050")
    )
    truth_names <- ar_codex_parse_csv_env(
      "AR_CODEX_UNC_V2_TRUTHS",
      names(ar_codex_unc_v2_truth_cases())
    )
    mode <- "production"
    default_workers <- min(6L, max(1L, parallel::detectCores(logical = FALSE) - 1L))
    workers <- as.integer(Sys.getenv("AR_CODEX_UNC_V2_WORKERS", unset = as.character(default_workers)))
  }
  if (include_random && !("random_mixed_pd" %in% scenario_names)) {
    scenario_names <- c(scenario_names, "random_mixed_pd")
  }
  sample_sizes <- sort(unique(sample_sizes), decreasing = TRUE)
  if (!primary_n %in% sample_sizes) sample_sizes <- sort(unique(c(primary_n, sample_sizes)), decreasing = TRUE)
  if (any(sample_sizes > primary_n)) stop("All sample sizes must be <= primary N.", call. = FALSE)
  list(
    mode = mode,
    primary_n = primary_n,
    sample_sizes = sample_sizes,
    B = B,
    reps = reps,
    q = 0.5,
    linkage = "complete",
    K_range = 1:6,
    variants = c("V01", "V03", "V04", "V07", "V09a", "C01_V07_V01", "C02_V07_V04"),
    scenario_names = scenario_names,
    truth_names = truth_names,
    positive_reuse_scenarios = c("equicorr_030", "equicorr_085"),
    q_grid = AR_CODEX_Q_GRID,
    a = AR_CODEX_PSEUDOCOUNT,
    epsilon = AR_CODEX_EPSILON,
    seed_base = as.integer(Sys.getenv("AR_CODEX_UNC_V2_SEED", unset = "20260613")),
    include_random = include_random,
    workers = max(1L, workers)
  )
}

ar_codex_unc_v2_sigma_diagnostics <- function(Sigma, scenario, truth_case, rep_id, seed,
                                              repair_status = "none", jitter = 0) {
  eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  off <- Sigma[lower.tri(Sigma)]
  pos <- off[off > 0]
  neg <- off[off < 0]
  data.frame(
    scenario = scenario,
    truth_case = truth_case,
    rep = rep_id,
    sigma_seed = seed,
    symmetric = isTRUE(all.equal(Sigma, t(Sigma), tolerance = 1e-8)),
    unit_diagonal = isTRUE(all.equal(diag(Sigma), rep(1, nrow(Sigma)), tolerance = 1e-8)),
    min_eigen = min(eig),
    condition_number = max(eig) / min(eig),
    negative_offdiag_prop = mean(off < 0),
    mean_positive_rho = if (length(pos)) mean(pos) else NA_real_,
    mean_negative_rho = if (length(neg)) mean(neg) else NA_real_,
    repair_status = repair_status,
    jitter = jitter,
    stringsAsFactors = FALSE
  )
}

ar_codex_unc_v2_pair_table <- function(labels) {
  idx <- which(lower.tri(matrix(FALSE, length(labels), length(labels))), arr.ind = TRUE)
  data.frame(
    pair_id = seq_len(nrow(idx)),
    i = idx[, 1],
    j = idx[, 2],
    pair_type = ifelse(labels[idx[, 1]] == labels[idx[, 2]], "within", "between"),
    stringsAsFactors = FALSE
  )
}

ar_codex_unc_v2_subsample_indices <- function(primary_n, sample_sizes, seed) {
  out <- list()
  out[[as.character(primary_n)]] <- seq_len(primary_n)
  for (n in sample_sizes[sample_sizes < primary_n]) {
    set.seed(seed + n)
    out[[as.character(n)]] <- sort(sample.int(primary_n, n, replace = FALSE))
  }
  out
}

ar_codex_unc_v2_bootstrap_indices <- function(row_ids, B, seed) {
  set.seed(seed)
  matrix(sample(row_ids, length(row_ids) * B, replace = TRUE), nrow = B, ncol = length(row_ids))
}

ar_codex_unc_v2_region_counts <- function(U, i, j, q, region) {
  cnt <- ar_codex_pair_counts(U[, i], U[, j], q = q, region = region)
  list(A = cnt["A"], B = cnt["B"])
}

ar_codex_unc_v2_distance_one <- function(Ub, variant, settings) {
  d <- ncol(Ub)
  variant_internal <- if (identical(variant, "V09a")) "V09" else variant
  A <- B <- ell <- matrix(NA_real_, d, d)
  region <- matrix(NA_character_, d, d)
  D <- matrix(0, d, d)

  if (variant_internal %in% c("V01", "V03", "V04", "V09")) {
    cnt <- ar_codex_count_matrices(Ub, q = settings$q, region = "existing")
    A <- cnt$A
    B <- cnt$B
    ell <- ar_codex_safe_log_ratio(A, B, a = settings$a)
    diag(ell) <- 0
    D <- ar_codex_distance_from_counts(A, B, variant_internal, a = settings$a, epsilon = settings$epsilon)
    region[upper.tri(region) | lower.tri(region)] <- "existing"
  } else if (variant %in% c("V07", "C01_V07_V01", "C02_V07_V04")) {
    tau <- suppressWarnings(stats::cor(Ub, method = "kendall"))
    rho <- sin(pi * tau / 2)
    for (i in seq_len(d - 1L)) {
      for (j in (i + 1L):d) {
        reg <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
        cnt <- ar_codex_unc_v2_region_counts(Ub, i, j, q = max(settings$q, 0.6), region = reg)
        A[i, j] <- cnt$A
        B[i, j] <- cnt$B
        A[j, i] <- cnt$B
        B[j, i] <- cnt$A
        e <- ar_codex_safe_log_ratio(cnt$A, cnt$B, a = settings$a)
        ell[i, j] <- e
        ell[j, i] <- -e
        if (variant == "C01_V07_V01") {
          val <- abs(cnt$A - cnt$B) / max(cnt$A + cnt$B, settings$epsilon)
        } else if (variant == "C02_V07_V04") {
          se <- ar_codex_safe_se(cnt$A, cnt$B, a = settings$a)
          val <- max(0, abs(e) - se)
        } else {
          val <- abs(e)
        }
        D[i, j] <- D[j, i] <- val
        region[i, j] <- region[j, i] <- reg
      }
    }
    diag(A) <- diag(B) <- NA_real_
    diag(ell) <- diag(D) <- 0
    D <- ar_codex_symmetrise_distance(D)
  } else {
    stop("Unsupported uncertainty v2 variant: ", variant, call. = FALSE)
  }
  list(
    D = D, A = A, B = B, ell = ell, region = region,
    region_definition = AR_CODEX_C02_REGION_DEFINITION
  )
}

ar_codex_unc_v2_tree_summary <- function(D, true_labels, settings) {
  d <- ncol(D)
  hc <- stats::hclust(stats::as.dist(D), method = settings$linkage)
  D_vec <- D[lower.tri(D)]
  wcss_vals <- rep(NA_real_, length(settings$K_range))
  candidates <- vector("list", length(settings$K_range))
  names(candidates) <- as.character(settings$K_range)
  for (idx in seq_along(settings$K_range)) {
    k <- settings$K_range[idx]
    if (k <= d) {
      wcss_vals[idx] <- WCSS_BallHall(D_vec, k, hc)["Total_WCSS"]
      candidates[[idx]] <- ar_codex_normalize_grouping(stats::cutree(hc, k = k))
    } else {
      candidates[[idx]] <- rep(NA_integer_, d)
    }
  }
  valid <- is.finite(wcss_vals)
  knee_res <- if (sum(valid) >= 2L) find_knee(settings$K_range[valid], wcss_vals[valid]) else list(K_opt = NA_integer_)
  K_knee <- as.integer(knee_res$K_opt)
  true_K <- length(unique(true_labels))
  oracle <- ar_codex_normalize_grouping(stats::cutree(hc, k = true_K))
  knee_labels <- if (is.finite(K_knee)) ar_codex_normalize_grouping(stats::cutree(hc, k = K_knee)) else rep(NA_integer_, d)
  list(
    hc = hc,
    wcss_vals = wcss_vals,
    K_knee = K_knee,
    candidates = candidates,
    S_oracle = oracle,
    S_star_knee = knee_labels,
    oracle_ARI = if (true_K == 1L) as.numeric(all(oracle == oracle[1])) else mclust::adjustedRandIndex(oracle, true_labels),
    ARI_knee = if (true_K == 1L && all(knee_labels == knee_labels[1])) 1 else mclust::adjustedRandIndex(knee_labels, true_labels)
  )
}

ar_codex_unc_v2_separation <- function(D, true_labels) {
  pair_tbl <- ar_codex_unc_v2_pair_table(true_labels)
  vals <- D[cbind(pair_tbl$i, pair_tbl$j)]
  within <- vals[pair_tbl$pair_type == "within"]
  between <- vals[pair_tbl$pair_type == "between"]
  list(
    within_mean = if (length(within)) mean(within, na.rm = TRUE) else NA_real_,
    between_mean = if (length(between)) mean(between, na.rm = TRUE) else NA_real_,
    separation = if (length(within) && length(between)) {
      mean(between, na.rm = TRUE) - mean(within, na.rm = TRUE)
    } else {
      NA_real_
    },
    prob_between_gt_within = if (length(within) && length(between)) mean(outer(between, within, ">")) else NA_real_
  )
}

ar_codex_unc_v2_compute_variant <- function(U_primary, row_ids, boot_indices, variant, settings, true_labels) {
  d <- ncol(U_primary)
  Bn <- nrow(boot_indices)
  D_array <- array(NA_real_, c(d, d, Bn))
  A_array <- B_array <- ell_array <- array(NA_real_, c(d, d, Bn))
  region_array <- array(NA_character_, c(d, d, Bn))
  labels_array <- matrix(NA_integer_, Bn, d)
  bootstrap_ARI <- rep(NA_real_, Bn)
  separation <- prob_between_gt_within <- rep(NA_real_, Bn)
  wcss_array <- matrix(NA_real_, Bn, length(settings$K_range))
  colnames(wcss_array) <- paste0("K", settings$K_range)
  bootstrap_K_knee <- rep(NA_integer_, Bn)
  true_K <- length(unique(true_labels))

  for (b in seq_len(Bn)) {
    one <- ar_codex_unc_v2_distance_one(U_primary[boot_indices[b, ], , drop = FALSE], variant, settings)
    D_array[, , b] <- one$D
    A_array[, , b] <- one$A
    B_array[, , b] <- one$B
    ell_array[, , b] <- one$ell
    region_array[, , b] <- one$region
    tr <- ar_codex_unc_v2_tree_summary(one$D, true_labels, settings)
    labels_array[b, ] <- tr$S_oracle
    bootstrap_ARI[b] <- if (true_K == 1L) as.numeric(all(tr$S_oracle == tr$S_oracle[1])) else mclust::adjustedRandIndex(tr$S_oracle, true_labels)
    sep <- ar_codex_unc_v2_separation(one$D, true_labels)
    separation[b] <- sep$separation
    prob_between_gt_within[b] <- sep$prob_between_gt_within
    wcss_array[b, ] <- tr$wcss_vals
    bootstrap_K_knee[b] <- tr$K_knee
  }

  D_median <- apply(D_array, c(1, 2), stats::median, na.rm = TRUE)
  diag(D_median) <- 0
  D_median <- ar_codex_symmetrise_distance(D_median)
  median_tree <- ar_codex_unc_v2_tree_summary(D_median, true_labels, settings)

  list(
    row_ids = row_ids,
    bootstrap_indices = boot_indices,
    D_array = D_array,
    A_array = A_array,
    B_array = B_array,
    ell_array = ell_array,
    region_array = region_array,
    D_median = D_median,
    labels_array = labels_array,
    bootstrap_ARI = bootstrap_ARI,
    separation = separation,
    prob_between_gt_within = prob_between_gt_within,
    wcss_array = wcss_array,
    bootstrap_K_knee = bootstrap_K_knee,
    median_tree = median_tree
  )
}

ar_codex_unc_v2_raw_path <- function(dirs, scenario, truth_case, sample_size, rep_id) {
  file.path(dirs$raw, scenario, truth_case, sprintf("n_%04d", sample_size), sprintf("rep_%03d.rds", rep_id))
}

ar_codex_unc_v2_run_layer0 <- function(settings, dirs) {
  old_base <- file.path(AR_CODEX_ROOT, "results", "bootstrap_uncertainty")
  raw_paths <- list.files(file.path(old_base, "production", "raw"), pattern = "[.]rds$", recursive = TRUE, full.names = TRUE)
  manifest_rows <- list()
  validation_rows <- list()
  row_id <- 0L
  val_id <- 0L
  for (path in raw_paths) {
    parts <- strsplit(path, .Platform$file.sep, fixed = TRUE)[[1]]
    scenario <- parts[length(parts) - 2L]
    old_gap <- parts[length(parts) - 1L]
    if (!scenario %in% settings$positive_reuse_scenarios) next
    truth_case <- paste0("gt_", old_gap)
    obj <- tryCatch(readRDS(path), error = function(e) NULL)
    variants_available <- if (is.null(obj)) character() else names(obj$variants)
    missing <- c()
    if (!is.null(obj)) {
      if (!("U" %in% names(obj))) missing <- c(missing, "U_1000")
      if (!("bootstrap_indices" %in% names(obj))) missing <- c(missing, "bootstrap_indices")
      if (!all(c("V01", "V03", "V04", "V07", "V09a") %in% variants_available)) missing <- c(missing, "core_variant")
      if (!all(c("C01_V07_V01", "C02_V07_V04") %in% variants_available)) missing <- c(missing, "combined_variants")
      if (!("subsample_indices_500" %in% names(obj))) missing <- c(missing, "subsample_indices_500")
      if (!("subsample_indices_200" %in% names(obj))) missing <- c(missing, "subsample_indices_200")
      if (!("Sigma_diagnostics" %in% names(obj))) missing <- c(missing, "sigma_diagnostics")
      if (is.null(obj$settings$sample_sizes)) missing <- c(missing, "sample_size_design")
    } else {
      missing <- "unreadable_rds"
    }
    row_id <- row_id + 1L
    manifest_rows[[row_id]] <- data.frame(
      source_path = path,
      source_experiment = "bootstrap_uncertainty_v1_production",
      scenario = scenario,
      normalized_scenario = scenario,
      truth_case = truth_case,
      source_gap = old_gap,
      sample_size = if (is.null(obj)) NA_integer_ else obj$settings$n,
      rep = if (is.null(obj)) NA_integer_ else obj$rep,
      variants_available = paste(variants_available, collapse = " "),
      missing_fields = paste(unique(missing), collapse = ";"),
      reuse_status = if (length(missing)) "baseline_only_missing_v2_fields" else "direct_reuse_candidate",
      stringsAsFactors = FALSE
    )
    val_id <- val_id + 1L
    validation_rows[[val_id]] <- data.frame(
      source_path = path,
      readable = !is.null(obj),
      positive_baseline = scenario %in% settings$positive_reuse_scenarios,
      has_U = !is.null(obj) && "U" %in% names(obj),
      has_D_array = !is.null(obj) && all(vapply(obj$variants, function(x) "D_array" %in% names(x), logical(1))),
      has_required_core_variants = all(c("V01", "V03", "V04", "V07", "V09a") %in% variants_available),
      has_combined_variants = all(c("C01_V07_V01", "C02_V07_V04") %in% variants_available),
      has_subsample_indices = !is.null(obj) && all(c("subsample_indices_500", "subsample_indices_200") %in% names(obj)),
      stringsAsFactors = FALSE
    )
  }
  manifest <- if (length(manifest_rows)) do.call(rbind, manifest_rows) else data.frame()
  validation <- if (length(validation_rows)) do.call(rbind, validation_rows) else data.frame()
  ar_codex_write_csv(manifest, file.path(dirs$results, "input_manifest.csv"))
  ar_codex_write_csv(validation, file.path(dirs$results, "input_validation.csv"))
  plan <- c(
    "# Method 3 uncertainty v2 reuse plan",
    "",
    sprintf("Generated: %s", ar_codex_timestamp()),
    "",
    "Positive equicorrelation artifacts are treated as baseline-only comparisons unless all v2 fields are present.",
    "The v1 production artifacts generally lack deterministic n = 500 / n = 200 subsample indices and the C01/C02 combined variants, so they should not be silently merged into v2 Layer 1 summaries.",
    "",
    sprintf("- Audited raw positive-baseline files: %d", nrow(manifest)),
    sprintf("- Direct reuse candidates: %d", if (nrow(manifest)) sum(manifest$reuse_status == "direct_reuse_candidate") else 0L),
    sprintf("- Baseline-only files with missing v2 fields: %d", if (nrow(manifest)) sum(manifest$reuse_status == "baseline_only_missing_v2_fields") else 0L),
    "",
    "Default v2 production compute should run the missing negative and mixed-sign Sigma scenarios. Recompute positive baselines only when explicitly requested through `AR_CODEX_UNC_V2_SIGMAS`."
  )
  writeLines(plan, file.path(dirs$results, "reuse_plan.md"))
  list(manifest = manifest, validation = validation)
}

ar_codex_unc_v2_compute_task <- function(task, settings, dirs, scenarios, truths, force = FALSE) {
  scenario <- task$scenario
  truth_case <- task$truth_case
  rep_id <- task$rep
  scenario_id <- match(scenario, names(scenarios))
  truth_id <- match(truth_case, names(truths))
  truth <- truths[[truth_case]]
  true_labels <- ar_codex_normalize_grouping(truth$nu)
  sigma_seed <- settings$seed_base + scenario_id * 100000L + rep_id
  data_seed <- settings$seed_base + scenario_id * 100000L + truth_id * 10000L + rep_id
  subsample_seed <- settings$seed_base + scenario_id * 100000L + truth_id * 10000L + 5000L + rep_id
  paths <- vapply(
    settings$sample_sizes,
    function(n) ar_codex_unc_v2_raw_path(dirs, scenario, truth_case, n, rep_id),
    character(1)
  )

  if (!force && all(file.exists(paths))) {
    return(do.call(rbind, lapply(seq_along(settings$sample_sizes), function(idx) {
      data.frame(
        scenario = scenario, truth_case = truth_case, sample_size = settings$sample_sizes[idx],
        rep = rep_id, data_seed = data_seed, sigma_seed = sigma_seed,
        path = paths[idx], status = "skipped_existing", stringsAsFactors = FALSE
      )
    })))
  }

  sigma_obj <- scenarios[[scenario]](length(truth$nu), true_labels, sigma_seed)
  sigma_diag <- ar_codex_unc_v2_sigma_diagnostics(
    sigma_obj$Sigma, scenario, truth_case, rep_id, sigma_seed,
    repair_status = sigma_obj$repair_status, jitter = sigma_obj$jitter
  )
  set.seed(data_seed)
  U_primary <- sim_grouped_t_copula(settings$primary_n, truth$nu, sigma_obj$Sigma)
  subsample_indices <- ar_codex_unc_v2_subsample_indices(settings$primary_n, settings$sample_sizes, subsample_seed)

  rows <- vector("list", length(settings$sample_sizes))
  for (idx in seq_along(settings$sample_sizes)) {
    sample_size <- settings$sample_sizes[idx]
    path <- paths[idx]
    if (file.exists(path) && !force) {
      rows[[idx]] <- data.frame(
        scenario = scenario, truth_case = truth_case, sample_size = sample_size,
        rep = rep_id, data_seed = data_seed, sigma_seed = sigma_seed,
        path = path, status = "skipped_existing", stringsAsFactors = FALSE
      )
      next
    }
    row_ids <- subsample_indices[[as.character(sample_size)]]
    boot_seed <- settings$seed_base + scenario_id * 100000L + truth_id * 10000L + sample_size * 10L + rep_id
    boot_indices <- ar_codex_unc_v2_bootstrap_indices(row_ids, settings$B, boot_seed)
    variants <- list()
    for (variant in settings$variants) {
      variants[[variant]] <- ar_codex_unc_v2_compute_variant(
        U_primary = U_primary,
        row_ids = row_ids,
        boot_indices = boot_indices,
        variant = variant,
        settings = settings,
        true_labels = true_labels
      )
    }
    ar_codex_save_rds(list(
      experiment = "bootstrap_uncertainty_v2",
      region_definition = AR_CODEX_C02_REGION_DEFINITION,
      mode = settings$mode,
      scenario = scenario,
      truth_case = truth_case,
      truth_role = truth$role,
      sample_size = sample_size,
      rep = rep_id,
      settings = settings,
      data_seed = data_seed,
      sigma_seed = sigma_seed,
      subsample_seed = subsample_seed,
      bootstrap_seed = boot_seed,
      nu = truth$nu,
      S_true = true_labels,
      Sigma = sigma_obj$Sigma,
      Sigma_diagnostics = sigma_diag,
      U_1000 = U_primary,
      subsample_indices = subsample_indices,
      row_ids = row_ids,
      bootstrap_indices = boot_indices,
      variants = variants
    ), path)
    rows[[idx]] <- data.frame(
      scenario = scenario, truth_case = truth_case, sample_size = sample_size,
      rep = rep_id, data_seed = data_seed, sigma_seed = sigma_seed,
      path = path, status = "computed", stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

ar_codex_unc_v2_compute <- function(settings, dirs, force = FALSE) {
  scenarios <- ar_codex_unc_v2_sigma_scenarios(settings$include_random)
  truths <- ar_codex_unc_v2_truth_cases()
  unknown_scenarios <- setdiff(settings$scenario_names, names(scenarios))
  unknown_truths <- setdiff(settings$truth_names, names(truths))
  if (length(unknown_scenarios)) stop("Unknown v2 Sigma scenario(s): ", paste(unknown_scenarios, collapse = ", "), call. = FALSE)
  if (length(unknown_truths)) stop("Unknown v2 truth case(s): ", paste(unknown_truths, collapse = ", "), call. = FALSE)

  tasks <- expand.grid(
    scenario = settings$scenario_names,
    truth_case = settings$truth_names,
    rep = seq_len(settings$reps),
    stringsAsFactors = FALSE
  )
  task_list <- split(tasks, seq_len(nrow(tasks)))
  workers <- min(settings$workers, length(task_list))
  if (workers > 1L && .Platform$OS.type != "windows" && requireNamespace("parallel", quietly = TRUE)) {
    rows <- parallel::mclapply(
      task_list,
      ar_codex_unc_v2_compute_task,
      settings = settings,
      dirs = dirs,
      scenarios = scenarios,
      truths = truths,
      force = force,
      mc.cores = workers,
      mc.preschedule = FALSE
    )
  } else {
    rows <- lapply(
      task_list,
      ar_codex_unc_v2_compute_task,
      settings = settings,
      dirs = dirs,
      scenarios = scenarios,
      truths = truths,
      force = force
    )
  }
  out <- do.call(rbind, rows)
  ar_codex_write_csv(out, file.path(dirs$results, "manifest.csv"))
  out
}

ar_codex_unc_v2_summarise_vector <- function(x) {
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

ar_codex_unc_v2_load_raw <- function(dirs) {
  paths <- list.files(dirs$raw, pattern = "[.]rds$", recursive = TRUE, full.names = TRUE)
  lapply(paths, readRDS)
}

ar_codex_unc_v2_analyze <- function(settings, dirs) {
  raw_paths <- list.files(dirs$raw, pattern = "[.]rds$", recursive = TRUE, full.names = TRUE)
  if (!length(raw_paths)) stop("No uncertainty v2 raw RDS files found.", call. = FALSE)

  pair_rows <- sep_rows <- beat_rows <- rank_rows <- co_rows <- region_rows <- sigma_rows <- subsample_rows <- sig_rows <- validation_rows <- list()
  pr_id <- sep_id <- beat_id <- rank_id <- co_id <- reg_id <- sig_id <- sub_id <- val_id <- 0L

  for (obj_idx in seq_along(raw_paths)) {
    obj <- readRDS(raw_paths[obj_idx])
    pair_tbl <- ar_codex_unc_v2_pair_table(obj$S_true)
    sigma_rows[[length(sigma_rows) + 1L]] <- obj$Sigma_diagnostics
    for (n_name in names(obj$subsample_indices)) {
      sub_id <- sub_id + 1L
      subsample_rows[[sub_id]] <- data.frame(
        scenario = obj$scenario, truth_case = obj$truth_case, rep = obj$rep,
        sample_size = as.integer(n_name),
        indices = paste(obj$subsample_indices[[n_name]], collapse = " "),
        stringsAsFactors = FALSE
      )
    }

    dim_ok <- all(vapply(obj$variants, function(v) identical(dim(v$D_array), c(length(obj$S_true), length(obj$S_true), obj$settings$B)), logical(1)))
    finite_ok <- all(vapply(obj$variants, function(v) all(is.finite(v$D_array)), logical(1)))
    same_index_ok <- identical(dim(obj$bootstrap_indices), c(obj$settings$B, obj$sample_size))
    stored_row_index_ok <- identical(as.integer(obj$row_ids), as.integer(obj$subsample_indices[[as.character(obj$sample_size)]]))
    cluster_ok <- all(vapply(obj$variants, function(v) identical(dim(v$labels_array), c(obj$settings$B, length(obj$S_true))) && !anyNA(v$labels_array), logical(1)))
    no_bic_or_nu <- !any(vapply(obj$variants, function(v) any(grepl("bic|nu", names(v), ignore.case = TRUE)), logical(1)))
    val_id <- val_id + 1L
    validation_rows[[val_id]] <- data.frame(
      scenario = obj$scenario, truth_case = obj$truth_case, sample_size = obj$sample_size, rep = obj$rep,
      dim_ok = dim_ok, finite_ok = finite_ok, same_index_ok = same_index_ok,
      stored_row_index_ok = stored_row_index_ok, bootstrap_cluster_ok = cluster_ok,
      no_bic_or_nu = no_bic_or_nu,
      stringsAsFactors = FALSE
    )

    sep_matrix <- matrix(NA_real_, nrow = obj$settings$B, ncol = length(settings$variants))
    colnames(sep_matrix) <- settings$variants
    for (variant in settings$variants) {
      v <- obj$variants[[variant]]
      sep_matrix[, variant] <- v$separation
      for (p in seq_len(nrow(pair_tbl))) {
        vals <- v$D_array[pair_tbl$i[p], pair_tbl$j[p], ]
        s <- ar_codex_unc_v2_summarise_vector(vals)
        pr_id <- pr_id + 1L
        pair_rows[[pr_id]] <- data.frame(
          scenario = obj$scenario, truth_case = obj$truth_case, truth_role = obj$truth_role,
          sample_size = obj$sample_size, rep = obj$rep, method = variant,
          pair_id = pair_tbl$pair_id[p], i = pair_tbl$i[p], j = pair_tbl$j[p],
          pair_type = pair_tbl$pair_type[p], t(s), stringsAsFactors = FALSE
        )
      }
      s_prob <- ar_codex_unc_v2_summarise_vector(v$prob_between_gt_within)
      s_sep <- ar_codex_unc_v2_summarise_vector(v$separation)
      sep_id <- sep_id + 1L
      sep_rows[[sep_id]] <- data.frame(
        scenario = obj$scenario, truth_case = obj$truth_case, truth_role = obj$truth_role,
        sample_size = obj$sample_size, rep = obj$rep, method = variant,
        prob_between_gt_within_mean = s_prob["mean"],
        prob_between_gt_within_median = s_prob["median"],
        separation_mean = s_sep["mean"],
        separation_median = s_sep["median"],
        ARI_mean = mean(v$bootstrap_ARI, na.rm = TRUE),
        ARI_median = stats::median(v$bootstrap_ARI, na.rm = TRUE),
        median_K_knee = v$median_tree$K_knee,
        median_ARI_knee = v$median_tree$ARI_knee,
        median_oracle_ARI = v$median_tree$oracle_ARI,
        stringsAsFactors = FALSE
      )
      M <- ar_codex_coclustering_matrix(split(v$labels_array, row(v$labels_array)))
      for (i in seq_len(nrow(M))) {
        for (j in seq_len(ncol(M))) {
          co_id <- co_id + 1L
          co_rows[[co_id]] <- data.frame(
            scenario = obj$scenario, truth_case = obj$truth_case, sample_size = obj$sample_size,
            rep = obj$rep, method = variant, i = i, j = j, value = M[i, j],
            stringsAsFactors = FALSE
          )
        }
      }
      if (variant %in% c("V07", "C01_V07_V01", "C02_V07_V04")) {
        regions <- as.vector(v$region_array)
        regions <- regions[!is.na(regions)]
        tab <- table(regions)
        for (reg in names(tab)) {
          reg_id <- reg_id + 1L
          region_rows[[reg_id]] <- data.frame(
            scenario = obj$scenario, truth_case = obj$truth_case, sample_size = obj$sample_size,
            rep = obj$rep, method = variant, region = reg,
            count = as.integer(tab[[reg]]), frequency = as.numeric(tab[[reg]]) / sum(tab),
            stringsAsFactors = FALSE
          )
        }
      }
      sig_id <- sig_id + 1L
      sig_sep <- ar_codex_unc_v2_separation(v$D_median, obj$S_true)
      sig_rows[[sig_id]] <- data.frame(
        scenario = obj$scenario, truth_case = obj$truth_case, truth_role = obj$truth_role,
        sample_size = obj$sample_size, rep = obj$rep, method = variant,
        K_true = length(unique(obj$S_true)),
        K_knee = v$median_tree$K_knee,
        S_knee = ar_codex_group_string_safe(v$median_tree$S_star_knee),
        S_oracle = ar_codex_group_string_safe(v$median_tree$S_oracle),
        ARI_knee = v$median_tree$ARI_knee,
        oracle_ARI = v$median_tree$oracle_ARI,
        within_mean = sig_sep$within_mean,
        between_mean = sig_sep$between_mean,
        separation = sig_sep$separation,
        prob_between_gt_within = sig_sep$prob_between_gt_within,
        wcss_values = paste(signif(v$median_tree$wcss_vals, 12), collapse = " "),
        stringsAsFactors = FALSE
      )
    }

    if (sum(is.finite(sep_matrix)) > 0L) {
      ranks <- t(apply(-sep_matrix, 1, rank, ties.method = "average", na.last = "keep"))
      for (variant in settings$variants) {
        r <- ranks[, variant]
        rank_id <- rank_id + 1L
        rank_rows[[rank_id]] <- data.frame(
          scenario = obj$scenario, truth_case = obj$truth_case, sample_size = obj$sample_size,
          rep = obj$rep, method = variant,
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
          scenario = obj$scenario, truth_case = obj$truth_case, sample_size = obj$sample_size,
          rep = obj$rep, variant_A = a, variant_B = b,
          p_A_beats_B = mean(sep_matrix[, a] > sep_matrix[, b], na.rm = TRUE),
          p_B_beats_A = mean(sep_matrix[, b] > sep_matrix[, a], na.rm = TRUE),
          p_tie = mean(sep_matrix[, a] == sep_matrix[, b], na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }
    }
    rm(obj)
    if (obj_idx %% 25L == 0L) gc(verbose = FALSE)
  }

  pair_summary <- do.call(rbind, pair_rows)
  sep_summary <- do.call(rbind, sep_rows)
  beats <- do.call(rbind, beat_rows)
  ranks <- do.call(rbind, rank_rows)
  co <- do.call(rbind, co_rows)
  region <- if (length(region_rows)) do.call(rbind, region_rows) else data.frame()
  sigma <- do.call(rbind, sigma_rows)
  subsamples <- do.call(rbind, subsample_rows)
  signature <- do.call(rbind, sig_rows)
  validation <- do.call(rbind, validation_rows)

  pair_summary <- unique(pair_summary)
  sep_summary <- unique(sep_summary)
  beats <- unique(beats)
  ranks <- unique(ranks)
  co <- unique(co)
  region <- unique(region)
  sigma <- unique(sigma)
  subsamples <- unique(subsamples)
  signature <- unique(signature)
  validation <- unique(validation)

  aggregate_pair <- stats::aggregate(
    pair_summary[c("mean", "median", "trimmed_mean_10", "se", "iqr", "q05", "q95")],
    pair_summary[c("scenario", "truth_case", "truth_role", "sample_size", "method", "pair_id", "i", "j", "pair_type")],
    mean, na.rm = TRUE
  )
  aggregate_sep <- stats::aggregate(
    sep_summary[c("prob_between_gt_within_mean", "prob_between_gt_within_median",
                  "separation_mean", "separation_median", "ARI_mean", "ARI_median",
                  "median_K_knee", "median_ARI_knee", "median_oracle_ARI")],
    sep_summary[c("scenario", "truth_case", "truth_role", "sample_size", "method")],
    mean, na.rm = TRUE
  )
  aggregate_beats <- if (nrow(beats)) stats::aggregate(
    beats[c("p_A_beats_B", "p_B_beats_A", "p_tie")],
    beats[c("scenario", "truth_case", "sample_size", "variant_A", "variant_B")],
    mean, na.rm = TRUE
  ) else data.frame()
  aggregate_ranks <- if (nrow(ranks)) stats::aggregate(
    ranks[c("mean_rank", "median_rank", "rank_sd", "p_rank_1")],
    ranks[c("scenario", "truth_case", "sample_size", "method")],
    mean, na.rm = TRUE
  ) else data.frame()
  aggregate_co <- stats::aggregate(
    co["value"],
    co[c("scenario", "truth_case", "sample_size", "method", "i", "j")],
    mean, na.rm = TRUE
  )
  aggregate_region <- if (nrow(region)) stats::aggregate(
    region[c("count", "frequency")],
    region[c("scenario", "truth_case", "sample_size", "method", "region")],
    mean, na.rm = TRUE
  ) else data.frame()
  aggregate_signature <- stats::aggregate(
    signature[c("K_knee", "ARI_knee", "oracle_ARI", "within_mean", "between_mean", "separation", "prob_between_gt_within")],
    signature[c("scenario", "truth_case", "truth_role", "sample_size", "method", "K_true")],
    mean, na.rm = TRUE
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
  ar_codex_write_csv(region, file.path(dirs$results, "region_frequency_by_rep.csv"))
  ar_codex_write_csv(aggregate_region, file.path(dirs$results, "region_frequency.csv"))
  ar_codex_write_csv(sigma, file.path(dirs$results, "sigma_diagnostics.csv"))
  ar_codex_write_csv(subsamples, file.path(dirs$results, "subsample_index_manifest.csv"))
  ar_codex_write_csv(signature, file.path(dirs$results, "truth_signature_summary_by_rep.csv"))
  ar_codex_write_csv(aggregate_signature, file.path(dirs$results, "truth_signature_summary.csv"))

  ar_codex_unc_v2_plot(aggregate_pair, aggregate_co, aggregate_region, dirs)

  list(
    validation = validation,
    pair_distance_uncertainty = aggregate_pair,
    between_within_probability = aggregate_sep,
    matched_variant_beats = aggregate_beats,
    rank_stability = aggregate_ranks,
    coclustering_stability = aggregate_co,
    region_frequency = aggregate_region,
    sigma_diagnostics = sigma,
    subsample_index_manifest = subsamples,
    truth_signature_summary = aggregate_signature
  )
}

ar_codex_unc_v2_plot <- function(pair_uncertainty, coclustering, region_frequency, dirs) {
  pair_uncertainty$pair <- paste(pair_uncertainty$i, pair_uncertainty$j, sep = "-")
  pair_uncertainty$scenario_truth <- paste(pair_uncertainty$scenario, pair_uncertainty$truth_case, pair_uncertainty$sample_size, sep = " / ")
  p_unc <- ggplot2::ggplot(pair_uncertainty, ggplot2::aes(pair, method, fill = iqr)) +
    ggplot2::geom_tile() +
    ggplot2::facet_wrap(~ scenario_truth, scales = "free_x") +
    ggplot2::scale_fill_viridis_c(option = "C") +
    ggplot2::labs(x = "Pair", y = "Variant", fill = "IQR") +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5))
  ar_codex_save_plot(p_unc, file.path(dirs$plots, "pairwise_uncertainty_iqr"), width = 16, height = 9)

  coclustering$scenario_truth <- paste(coclustering$scenario, coclustering$truth_case, coclustering$sample_size, sep = " / ")
  p_co <- ggplot2::ggplot(coclustering, ggplot2::aes(factor(j), factor(i), fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::facet_grid(method ~ scenario_truth) +
    ggplot2::scale_fill_viridis_c(limits = c(0, 1), option = "B") +
    ggplot2::coord_equal() +
    ggplot2::labs(x = "Variable", y = "Variable", fill = "Pr") +
    ggplot2::theme_minimal(base_size = 7)
  ar_codex_save_plot(p_co, file.path(dirs$plots, "bootstrap_coclustering_trueK"), width = 18, height = 10)

  if (nrow(region_frequency)) {
    region_frequency$scenario_truth <- paste(region_frequency$scenario, region_frequency$truth_case, region_frequency$sample_size, sep = " / ")
    p_reg <- ggplot2::ggplot(region_frequency, ggplot2::aes(region, frequency, fill = region)) +
      ggplot2::geom_col() +
      ggplot2::facet_grid(method ~ scenario_truth) +
      ggplot2::labs(x = "Region", y = "Frequency", fill = "Region") +
      ggplot2::theme_minimal(base_size = 8)
    ar_codex_save_plot(p_reg, file.path(dirs$plots, "v07_region_frequency"), width = 14, height = 8)
  }
}
