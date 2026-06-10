# Standalone AR variant registry and runners.

ar_codex_variant_registry <- function() {
  data.frame(
    method = sprintf("V%02d", 1:10),
    label = c(
      "Reciprocal-balanced ratio transform",
      "Simple absolute deviation transform",
      "Pseudo-count smoothed log-ratio",
      "Variance-adjusted log-ratio distance",
      "Multi-q weighted asymmetry profile",
      "Folded upper/lower tail asymmetry",
      "Correlation-aware region choice",
      "Signed asymmetry latent tail-score model",
      "Same-group exchangeability score",
      "Asymmetry surface multi-region profile"
    ),
    stringsAsFactors = FALSE
  )
}

ar_codex_run_variant_on_U <- function(variant_id, U, true_labels, settings,
                                      q_grid, a, epsilon, run_aic = FALSE) {
  t0 <- proc.time()
  boot <- ar_codex_bootstrap_variant_distance(U, variant_id, settings, q_grid, a, epsilon)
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
    method = variant_id,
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
    distance_long = sep,
    extra = boot$original[setdiff(names(boot$original), c("D", "diagnostics"))]
  )
}
