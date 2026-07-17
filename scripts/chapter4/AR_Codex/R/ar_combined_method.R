# Evidence-based combined AR method.

ar_codex_combined_distance_once <- function(U, q_grid, a = 0.5, epsilon = 1e-8) {
  d <- ncol(U)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho <- sin(pi * tau / 2)
  values <- weights <- list()
  count_objects <- list()

  for (qq in q_grid) {
    qq <- max(qq, 0.5)
    for (i in seq_len(d - 1L)) {
      for (j in (i + 1L):d) {
        region <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
        cnt_pair <- ar_codex_pair_counts(U[, i], U[, j], q = qq, region = region)
        key <- paste(i, j, sep = "_")
        ell <- ar_codex_safe_log_ratio(cnt_pair["A"], cnt_pair["B"], a = a)
        se <- ar_codex_safe_se(cnt_pair["A"], cnt_pair["B"], a = a)
        Z <- ell / se
        exchangeability_distance <- 1 - exp(-(Z^2))
        values[[key]] <- c(values[[key]], exchangeability_distance)
        weights[[key]] <- c(weights[[key]], 1 / (se^2 + epsilon))
      }
    }
    count_objects[[length(count_objects) + 1L]] <- ar_codex_count_matrices(U, q = qq, region = "folded")
  }

  D <- ar_codex_weighted_profile_distance(values, weights, d)
  list(D = D, diagnostics = ar_codex_counts_diagnostics(count_objects))
}

ar_codex_bootstrap_combined_distance <- function(U, settings, q_grid, a, epsilon) {
  n <- nrow(U)
  d <- ncol(U)
  D_array <- array(NA_real_, dim = c(d, d, settings$B))
  diagnostics <- list()
  for (b in seq_len(settings$B)) {
    idx <- sample(seq_len(n), n, replace = TRUE)
    one <- ar_codex_combined_distance_once(U[idx, , drop = FALSE], q_grid, a, epsilon)
    D_array[, , b] <- one$D
    diagnostics[[b]] <- one$diagnostics
  }
  D <- apply(D_array, c(1, 2), stats::median, na.rm = TRUE)
  diag(D) <- 0
  D <- ar_codex_symmetrise_distance(D)
  list(
    D = D,
    diagnostics = list(
      zero_count = sum(vapply(diagnostics, function(x) x$zero_count, numeric(1))),
      nan_count = sum(vapply(diagnostics, function(x) x$nan_count, numeric(1))) + sum(!is.finite(D))
    )
  )
}

ar_codex_run_combined_on_U <- function(U, true_labels, settings, q_grid, a, epsilon,
                                       run_bic = TRUE) {
  t0 <- proc.time()
  boot <- ar_codex_bootstrap_combined_distance(U, settings, q_grid, a, epsilon)
  D <- boot$D
  rownames(D) <- colnames(D) <- paste0("X", seq_len(ncol(U)))
  hc <- hclust(as.dist(D), method = settings$linkage)
  sel <- ar_codex_select_k(D, hc, U, settings$K_range, run_bic = run_bic)
  labels <- ar_codex_cutree_or_na(hc, sel$K_knee, ncol(U))
  labels_bic <- ar_codex_cutree_or_na(hc, sel$K_bic, ncol(U))
  true_K <- length(unique(true_labels))
  oracle_labels <- ar_codex_cutree_or_na(hc, true_K, ncol(U))
  elapsed <- (proc.time() - t0)[["elapsed"]]
  sep <- ar_codex_distance_separation(D, true_labels)
  within_mean <- mean(sep$distance[sep$pair_type == "within"], na.rm = TRUE)
  between_mean <- mean(sep$distance[sep$pair_type == "between"], na.rm = TRUE)

  list(
    method = "C01_combined",
    D = D,
    hc = hc,
    selected_K = sel$K_knee,
    K_knee = sel$K_knee,
    K_bic = sel$K_bic,
    K_aic = NA_integer_,
    labels = labels,
    labels_bic = labels_bic,
    oracle_labels = oracle_labels,
    ARI = mclust::adjustedRandIndex(labels, true_labels),
    ARI_knee = mclust::adjustedRandIndex(labels, true_labels),
    ARI_bic = if (anyNA(labels_bic)) NA_real_ else mclust::adjustedRandIndex(labels_bic, true_labels),
    oracle_ARI = mclust::adjustedRandIndex(oracle_labels, true_labels),
    wcss_vals = sel$wcss_vals,
    bic_vals = sel$bic_vals,
    aic_vals = rep(NA_real_, length(sel$K_range)),
    runtime_sec = elapsed,
    nan_count = boot$diagnostics$nan_count,
    zero_count = boot$diagnostics$zero_count,
    failure = FALSE,
    within_mean = within_mean,
    between_mean = between_mean,
    separation = between_mean - within_mean,
    S_true = as.integer(true_labels),
    S_oracle = oracle_labels,
    S_star_knee = labels,
    S_star_bic = labels_bic,
    distance_long = sep
  )
}

ar_codex_c02_v05_v07_distance_once <- function(U, q_grid, a = 0.5, epsilon = 1e-8) {
  d <- ncol(U)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho <- sin(pi * tau / 2)
  values <- weights <- list()
  count_objects <- list()

  for (qq in q_grid) {
    for (i in seq_len(d - 1L)) {
      for (j in (i + 1L):d) {
        region <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "existing"
        cnt <- ar_codex_pair_counts(U[, i], U[, j], q = qq, region = region)
        key <- paste(i, j, sep = "_")
        ell <- ar_codex_safe_log_ratio(cnt["A"], cnt["B"], a = a)
        se <- ar_codex_safe_se(cnt["A"], cnt["B"], a = a)
        values[[key]] <- c(values[[key]], abs(ell))
        weights[[key]] <- c(weights[[key]], 1 / (se^2 + epsilon))
      }
    }
    count_objects[[length(count_objects) + 1L]] <- ar_codex_count_matrices(U, q = qq, region = "existing")
  }

  list(
    D = ar_codex_weighted_profile_distance(values, weights, d),
    diagnostics = ar_codex_counts_diagnostics(count_objects),
    region_definition = AR_CODEX_C02_REGION_DEFINITION
  )
}

ar_codex_bootstrap_c02_distance <- function(U, settings, q_grid, a, epsilon) {
  n <- nrow(U)
  d <- ncol(U)
  D_array <- array(NA_real_, dim = c(d, d, settings$B))
  diagnostics <- vector("list", settings$B)
  for (b in seq_len(settings$B)) {
    idx <- sample(seq_len(n), n, replace = TRUE)
    one <- ar_codex_c02_v05_v07_distance_once(U[idx, , drop = FALSE], q_grid, a, epsilon)
    D_array[, , b] <- one$D
    diagnostics[[b]] <- one$diagnostics
  }
  D <- apply(D_array, c(1, 2), stats::median, na.rm = TRUE)
  diag(D) <- 0
  D <- ar_codex_symmetrise_distance(D)
  list(
    D = D,
    region_definition = AR_CODEX_C02_REGION_DEFINITION,
    diagnostics = list(
      zero_count = sum(vapply(diagnostics, function(x) x$zero_count, numeric(1))),
      nan_count = sum(vapply(diagnostics, function(x) x$nan_count, numeric(1))) + sum(!is.finite(D))
    )
  )
}

ar_codex_run_c02_on_U <- function(U, true_labels, settings, q_grid, a, epsilon, run_bic = TRUE) {
  t0 <- proc.time()
  boot <- ar_codex_bootstrap_c02_distance(U, settings, q_grid, a, epsilon)
  D <- boot$D
  rownames(D) <- colnames(D) <- paste0("X", seq_len(ncol(U)))
  hc <- hclust(as.dist(D), method = settings$linkage)
  sel <- ar_codex_select_k(D, hc, U, settings$K_range, run_bic = run_bic)
  labels <- ar_codex_cutree_or_na(hc, sel$K_knee, ncol(U))
  labels_bic <- ar_codex_cutree_or_na(hc, sel$K_bic, ncol(U))
  true_K <- length(unique(true_labels))
  oracle_labels <- ar_codex_cutree_or_na(hc, true_K, ncol(U))
  elapsed <- (proc.time() - t0)[["elapsed"]]
  sep <- ar_codex_distance_separation(D, true_labels)
  within_mean <- mean(sep$distance[sep$pair_type == "within"], na.rm = TRUE)
  between_mean <- mean(sep$distance[sep$pair_type == "between"], na.rm = TRUE)

  list(
    method = "C02_V05_V07",
    region_definition = AR_CODEX_C02_REGION_DEFINITION,
    D = D,
    hc = hc,
    selected_K = sel$K_knee,
    K_knee = sel$K_knee,
    K_bic = sel$K_bic,
    K_aic = NA_integer_,
    labels = labels,
    labels_bic = labels_bic,
    oracle_labels = oracle_labels,
    ARI = mclust::adjustedRandIndex(labels, true_labels),
    ARI_knee = mclust::adjustedRandIndex(labels, true_labels),
    ARI_bic = if (anyNA(labels_bic)) NA_real_ else mclust::adjustedRandIndex(labels_bic, true_labels),
    oracle_ARI = mclust::adjustedRandIndex(oracle_labels, true_labels),
    wcss_vals = sel$wcss_vals,
    bic_vals = sel$bic_vals,
    aic_vals = rep(NA_real_, length(sel$K_range)),
    runtime_sec = elapsed,
    nan_count = boot$diagnostics$nan_count,
    zero_count = boot$diagnostics$zero_count,
    failure = FALSE,
    within_mean = within_mean,
    between_mean = between_mean,
    separation = between_mean - within_mean,
    S_true = as.integer(true_labels),
    S_oracle = oracle_labels,
    S_star_knee = labels,
    S_star_bic = labels_bic,
    distance_long = sep
  )
}
