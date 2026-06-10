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
        region <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse" else "folded"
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
                                       run_aic = FALSE) {
  t0 <- proc.time()
  boot <- ar_codex_bootstrap_combined_distance(U, settings, q_grid, a, epsilon)
  D <- boot$D
  rownames(D) <- colnames(D) <- paste0("X", seq_len(ncol(U)))
  hc <- hclust(as.dist(D), method = settings$linkage)
  sel <- ar_codex_select_k(D, hc, U, settings$K_range, run_aic = run_aic)
  labels <- cutree(hc, k = sel$K_knee)
  true_K <- length(unique(true_labels))
  oracle_labels <- cutree(hc, k = true_K)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  sep <- ar_codex_distance_separation(D, true_labels)
  within_mean <- mean(sep$distance[sep$pair_type == "within"], na.rm = TRUE)
  between_mean <- mean(sep$distance[sep$pair_type == "between"], na.rm = TRUE)

  list(
    method = "C01_combined",
    D = D,
    hc = hc,
    selected_K = sel$K_knee,
    K_aic = sel$K_aic,
    labels = labels,
    oracle_labels = oracle_labels,
    ARI = mclust::adjustedRandIndex(labels, true_labels),
    oracle_ARI = mclust::adjustedRandIndex(oracle_labels, true_labels),
    wcss_vals = sel$wcss_vals,
    aic_vals = sel$aic_vals,
    runtime_sec = elapsed,
    nan_count = boot$diagnostics$nan_count,
    zero_count = boot$diagnostics$zero_count,
    failure = FALSE,
    within_mean = within_mean,
    between_mean = between_mean,
    separation = between_mean - within_mean,
    distance_long = sep
  )
}
