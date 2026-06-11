# V2 Layer 1: data, AR distances, clustering state, and candidate structures.

ar_codex_normalize_grouping <- function(S) {
  if (length(S) == 0L || all(is.na(S))) return(as.integer(S))
  as.integer(factor(S, levels = unique(S)))
}

ar_codex_parse_group_string <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(integer())
  as.integer(strsplit(trimws(x), "\\s+")[[1]])
}

ar_codex_group_string_safe <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_character_)
  paste(as.integer(x), collapse = " ")
}

ar_codex_numeric_string <- function(x, digits = 12L) {
  if (length(x) == 0L || all(is.na(x))) return(NA_character_)
  paste(format(signif(as.numeric(x), digits), scientific = FALSE, trim = TRUE), collapse = " ")
}

ar_codex_experiment_name <- function(design, tier) {
  sprintf("%s_tier_%s", design, tolower(tier))
}

ar_codex_layer1_dir <- function(experiment) {
  file.path(AR_CODEX_PATHS$results_layer1, experiment)
}

ar_codex_layer1_data_path <- function(experiment, rep_id) {
  file.path(ar_codex_layer1_dir(experiment), "data", sprintf("rep_%03d.rds", rep_id))
}

ar_codex_layer1_method_path <- function(experiment, method, rep_id) {
  safe_method <- gsub("[^A-Za-z0-9_]+", "_", method)
  file.path(ar_codex_layer1_dir(experiment), "methods", safe_method, sprintf("rep_%03d.rds", rep_id))
}

ar_codex_layer1_default_methods <- function(design = c("fixed_sigma", "random_rho"),
                                            method_set = Sys.getenv("AR_CODEX_METHOD_SET", unset = "active")) {
  design <- match.arg(design)
  method_set <- tolower(method_set)
  if (design == "random_rho") return(AR_CODEX_RANDOM_RHO_METHODS)
  if (method_set == "core") return(AR_CODEX_CORE_VARIANTS)
  if (method_set == "benchmark") return(AR_CODEX_BENCHMARK_METHOD)
  if (method_set == "active") return(AR_CODEX_ACTIVE_VARIANTS)
  ar_codex_parse_csv_env("AR_CODEX_METHODS", AR_CODEX_ACTIVE_VARIANTS)
}

ar_codex_spd_correlation <- function(M, min_eigen = 1e-6) {
  M <- (M + t(M)) / 2
  eg <- eigen(M, symmetric = TRUE)
  vals <- pmax(eg$values, min_eigen)
  repaired <- eg$vectors %*% diag(vals, nrow = length(vals)) %*% t(eg$vectors)
  repaired <- (repaired + t(repaired)) / 2
  stats::cov2cor(repaired)
}

ar_codex_random_unit_ball_sigma <- function(d, latent_dim = d, seed = NULL, min_eigen = 1e-6) {
  if (!is.null(seed)) set.seed(seed)
  Z <- matrix(stats::rnorm(d * latent_dim), nrow = d, ncol = latent_dim)
  norms <- sqrt(rowSums(Z^2))
  Z <- Z / pmax(norms, .Machine$double.eps)
  radii <- stats::runif(d)^(1 / latent_dim)
  X <- Z * radii
  gram <- X %*% t(X)
  jitter <- min_eigen
  Sigma <- ar_codex_spd_correlation(gram + diag(jitter, d), min_eigen = min_eigen)
  eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  while (min(eig) <= min_eigen) {
    jitter <- jitter * 10
    Sigma <- ar_codex_spd_correlation(gram + diag(jitter, d), min_eigen = min_eigen)
    eig <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  }
  list(
    Sigma = Sigma,
    diagnostics = data.frame(
      symmetric = isTRUE(all.equal(Sigma, t(Sigma), tolerance = 1e-8)),
      unit_diagonal = isTRUE(all.equal(diag(Sigma), rep(1, d), tolerance = 1e-8)),
      min_eigen = min(eig),
      jitter = jitter,
      positive_definite = min(eig) > 0,
      stringsAsFactors = FALSE
    )
  )
}

ar_codex_generate_layer1_data <- function(rep_id, settings, design) {
  if (identical(design, "fixed_sigma")) {
    data_seed <- AR_CODEX_SEED + rep_id
    set.seed(data_seed)
    U <- sim_grouped_t_copula(settings$n, AR_CODEX_DOF_TRUE, AR_CODEX_SIGMA)
    return(list(
      U = U,
      rep = rep_id,
      data_seed = data_seed,
      sigma_seed = NA_integer_,
      Sigma = AR_CODEX_SIGMA,
      Sigma_diagnostics = data.frame(
        symmetric = isTRUE(all.equal(AR_CODEX_SIGMA, t(AR_CODEX_SIGMA), tolerance = 1e-8)),
        unit_diagonal = isTRUE(all.equal(diag(AR_CODEX_SIGMA), rep(1, AR_CODEX_DIM), tolerance = 1e-8)),
        min_eigen = min(eigen(AR_CODEX_SIGMA, symmetric = TRUE, only.values = TRUE)$values),
        jitter = 0,
        positive_definite = TRUE,
        stringsAsFactors = FALSE
      ),
      dof_true = AR_CODEX_DOF_TRUE,
      S_true = AR_CODEX_TRUE_LABELS
    ))
  }

  sigma_seed <- AR_CODEX_SEED + 10000L + rep_id
  data_seed <- AR_CODEX_SEED + 20000L + rep_id
  sigma_obj <- ar_codex_random_unit_ball_sigma(
    d = AR_CODEX_DIM,
    latent_dim = AR_CODEX_DIM,
    seed = sigma_seed
  )
  set.seed(data_seed)
  U <- sim_grouped_t_copula(settings$n, AR_CODEX_DOF_TRUE, sigma_obj$Sigma)
  list(
    U = U,
    rep = rep_id,
    data_seed = data_seed,
    sigma_seed = sigma_seed,
    Sigma = sigma_obj$Sigma,
    Sigma_diagnostics = sigma_obj$diagnostics,
    dof_true = AR_CODEX_DOF_TRUE,
    S_true = AR_CODEX_TRUE_LABELS
  )
}

ar_codex_compute_method_distance <- function(method, U, settings) {
  if (identical(method, "C02_V05_V07")) {
    return(ar_codex_bootstrap_c02_distance(
      U = U,
      settings = settings,
      q_grid = AR_CODEX_Q_GRID,
      a = AR_CODEX_PSEUDOCOUNT,
      epsilon = AR_CODEX_EPSILON
    ))
  }
  if (identical(method, "C01_combined")) {
    return(ar_codex_bootstrap_combined_distance(
      U = U,
      settings = settings,
      q_grid = AR_CODEX_Q_GRID,
      a = AR_CODEX_PSEUDOCOUNT,
      epsilon = AR_CODEX_EPSILON
    ))
  }
  ar_codex_bootstrap_variant_distance(
    U = U,
    variant_id = method,
    settings = settings,
    q_grid = AR_CODEX_Q_GRID,
    a = AR_CODEX_PSEUDOCOUNT,
    epsilon = AR_CODEX_EPSILON,
    v09b_threshold = AR_CODEX_V09B_EPSILON
  )
}

ar_codex_layer1_method_result <- function(experiment, tier, design, method, rep_id, data_obj, settings) {
  t0 <- proc.time()
  boot <- ar_codex_compute_method_distance(method, data_obj$U, settings)
  D <- boot$D
  rownames(D) <- colnames(D) <- paste0("X", seq_len(ncol(data_obj$U)))
  hc <- hclust(as.dist(D), method = settings$linkage)
  D_vec <- D[lower.tri(D)]
  wcss_vals <- numeric(length(settings$K_range))
  candidates <- vector("list", length(settings$K_range))
  names(candidates) <- as.character(settings$K_range)

  for (idx in seq_along(settings$K_range)) {
    k <- settings$K_range[idx]
    wb <- WCSS_BallHall(D_vec, k, hc)
    wcss_vals[idx] <- wb["Total_WCSS"]
    candidates[[idx]] <- ar_codex_normalize_grouping(cutree(hc, k = k))
  }

  knee_res <- find_knee(settings$K_range, wcss_vals)
  K_knee <- knee_res$K_opt
  true_K <- length(unique(data_obj$S_true))
  S_oracle <- if (as.character(true_K) %in% names(candidates)) {
    candidates[[as.character(true_K)]]
  } else {
    ar_codex_normalize_grouping(cutree(hc, k = true_K))
  }
  S_star_knee <- candidates[[as.character(K_knee)]]
  elapsed <- (proc.time() - t0)[["elapsed"]]
  sep <- ar_codex_distance_separation(D, data_obj$S_true)
  within_mean <- mean(sep$distance[sep$pair_type == "within"], na.rm = TRUE)
  between_mean <- mean(sep$distance[sep$pair_type == "between"], na.rm = TRUE)

  list(
    experiment = experiment,
    tier = tier,
    design = design,
    method = method,
    rep = rep_id,
    settings = settings,
    D = D,
    hc = hc,
    K_range = settings$K_range,
    wcss_vals = wcss_vals,
    knee_res = knee_res,
    K_knee = K_knee,
    K_bic = NA_integer_,
    S_true = as.integer(data_obj$S_true),
    S_oracle = S_oracle,
    S_star_knee = S_star_knee,
    S_star_bic = rep(NA_integer_, length(data_obj$S_true)),
    candidates = candidates,
    ARI_knee = mclust::adjustedRandIndex(S_star_knee, data_obj$S_true),
    ARI_bic = NA_real_,
    oracle_ARI = mclust::adjustedRandIndex(S_oracle, data_obj$S_true),
    runtime_sec = elapsed,
    nan_count = boot$diagnostics$nan_count,
    zero_count = boot$diagnostics$zero_count,
    failure = FALSE,
    within_mean = within_mean,
    between_mean = between_mean,
    separation = between_mean - within_mean,
    distance_long = sep,
    extra = boot[setdiff(names(boot), c("D", "diagnostics"))]
  )
}

ar_codex_layer1_failure_result <- function(experiment, tier, design, method, rep_id, data_obj, settings, message) {
  list(
    experiment = experiment,
    tier = tier,
    design = design,
    method = method,
    rep = rep_id,
    settings = settings,
    D = matrix(NA_real_, AR_CODEX_DIM, AR_CODEX_DIM),
    hc = NULL,
    K_range = settings$K_range,
    wcss_vals = rep(NA_real_, length(settings$K_range)),
    knee_res = NULL,
    K_knee = NA_integer_,
    K_bic = NA_integer_,
    S_true = as.integer(data_obj$S_true),
    S_oracle = rep(NA_integer_, length(data_obj$S_true)),
    S_star_knee = rep(NA_integer_, length(data_obj$S_true)),
    S_star_bic = rep(NA_integer_, length(data_obj$S_true)),
    candidates = setNames(
      rep(list(rep(NA_integer_, length(data_obj$S_true))), length(settings$K_range)),
      as.character(settings$K_range)
    ),
    ARI_knee = NA_real_,
    ARI_bic = NA_real_,
    oracle_ARI = NA_real_,
    runtime_sec = NA_real_,
    nan_count = NA_integer_,
    zero_count = NA_integer_,
    failure = TRUE,
    within_mean = NA_real_,
    between_mean = NA_real_,
    separation = NA_real_,
    distance_long = data.frame(pair_type = character(), distance = numeric()),
    error = message
  )
}

ar_codex_layer1_row <- function(result, data_obj) {
  data.frame(
    experiment = result$experiment,
    tier = result$tier,
    design = result$design,
    method = result$method,
    rep = result$rep,
    run_mode = result$settings$run_mode,
    n = result$settings$n,
    B = result$settings$B,
    q = result$settings$q,
    linkage = result$settings$linkage,
    K_range = paste(result$settings$K_range, collapse = " "),
    K_knee = result$K_knee,
    K_bic = result$K_bic,
    selected_K = result$K_knee,
    ARI = result$ARI_knee,
    ARI_knee = result$ARI_knee,
    ARI_bic = result$ARI_bic,
    oracle_ARI = result$oracle_ARI,
    runtime_sec = result$runtime_sec,
    failure = result$failure,
    nan_count = result$nan_count,
    zero_count = result$zero_count,
    within_mean = result$within_mean,
    between_mean = result$between_mean,
    separation = result$separation,
    data_seed = data_obj$data_seed,
    sigma_seed = data_obj$sigma_seed,
    S_true = ar_codex_group_string_safe(result$S_true),
    S_oracle = ar_codex_group_string_safe(result$S_oracle),
    S_star_knee = ar_codex_group_string_safe(result$S_star_knee),
    S_star_bic = ar_codex_group_string_safe(result$S_star_bic),
    wcss_values = paste(signif(result$wcss_vals, 12), collapse = " "),
    stringsAsFactors = FALSE
  )
}

ar_codex_layer1_candidate_rows <- function(result) {
  do.call(rbind, lapply(names(result$candidates), function(k) {
    S <- result$candidates[[k]]
    data.frame(
      experiment = result$experiment,
      tier = result$tier,
      design = result$design,
      method = result$method,
      rep = result$rep,
      K = as.integer(k),
      S_vector = ar_codex_group_string_safe(S),
      stringsAsFactors = FALSE
    )
  }))
}

ar_codex_layer1_run <- function(design = c("fixed_sigma", "random_rho"),
                                tier = Sys.getenv("AR_CODEX_TIER", unset = if (AR_CODEX_QUICK_TEST) "quick" else "B"),
                                methods = NULL,
                                overwrite = identical(Sys.getenv("AR_CODEX_OVERWRITE_LAYER1", unset = "false"), "true")) {
  design <- match.arg(design)
  settings <- ar_codex_tier_settings(tier)
  experiment <- ar_codex_experiment_name(design, settings$tier)
  if (is.null(methods)) methods <- ar_codex_layer1_default_methods(design)

  out_dir <- ar_codex_layer1_dir(experiment)
  dir.create(file.path(out_dir, "data"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out_dir, "methods"), recursive = TRUE, showWarnings = FALSE)

  rows <- list()
  candidate_rows <- list()
  sigma_rows <- list()
  counter <- 0L

  for (rep_id in seq_len(settings$reps)) {
    data_path <- ar_codex_layer1_data_path(experiment, rep_id)
    if (file.exists(data_path) && !overwrite) {
      data_obj <- readRDS(data_path)
    } else {
      data_obj <- ar_codex_generate_layer1_data(rep_id, settings, design)
      ar_codex_save_rds(data_obj, data_path)
    }
    sigma_rows[[rep_id]] <- data.frame(
      experiment = experiment,
      tier = settings$tier,
      design = design,
      rep = rep_id,
      data_seed = data_obj$data_seed,
      sigma_seed = data_obj$sigma_seed,
      data_obj$Sigma_diagnostics,
      stringsAsFactors = FALSE
    )

    for (method in methods) {
      counter <- counter + 1L
      method_path <- ar_codex_layer1_method_path(experiment, method, rep_id)
      if (file.exists(method_path) && !overwrite) {
        result <- readRDS(method_path)
      } else {
        result <- tryCatch(
          ar_codex_layer1_method_result(experiment, settings$tier, design, method, rep_id, data_obj, settings),
          error = function(e) {
            ar_codex_layer1_failure_result(
              experiment, settings$tier, design, method, rep_id, data_obj, settings,
              conditionMessage(e)
            )
          }
        )
        ar_codex_save_rds(result, method_path)
      }
      rows[[counter]] <- ar_codex_layer1_row(result, data_obj)
      candidate_rows[[counter]] <- ar_codex_layer1_candidate_rows(result)
    }
  }

  result_rows <- do.call(rbind, rows)
  candidates <- do.call(rbind, candidate_rows)
  sigma_diag <- do.call(rbind, sigma_rows)

  ar_codex_write_csv(result_rows, file.path(out_dir, "layer1_replicates.csv"))
  ar_codex_write_csv(candidates, file.path(out_dir, "candidate_structures.csv"))
  ar_codex_write_csv(sigma_diag, file.path(out_dir, "sigma_diagnostics.csv"))
  ar_codex_save_rds(
    list(
      experiment = experiment,
      tier = settings$tier,
      design = design,
      settings = settings,
      methods = methods,
      generated_at = ar_codex_timestamp()
    ),
    file.path(out_dir, "metadata.rds")
  )
  list(
    experiment = experiment,
    settings = settings,
    methods = methods,
    result_rows = result_rows,
    candidate_rows = candidates,
    sigma_diagnostics = sigma_diag
  )
}
