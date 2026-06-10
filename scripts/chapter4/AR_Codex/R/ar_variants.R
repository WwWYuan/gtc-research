# Standalone AR variant registry and runners.

ar_codex_variant_registry <- function() {
  data.frame(
    method = AR_CODEX_ACTIVE_VARIANTS,
    label = c(
      "Reciprocal-balanced ratio transform",
      "Absolute deviation benchmark",
      "Pseudo-count smoothed log-ratio",
      "Variance-adjusted log-ratio distance",
      "Multi-q weighted asymmetry profile",
      "Correlation-aware region choice",
      "Same-group exchangeability score, median bootstrap",
      "Same-group exchangeability score, bootstrap probability"
    ),
    active_v2 = TRUE,
    benchmark_v2 = AR_CODEX_ACTIVE_VARIANTS == AR_CODEX_BENCHMARK_METHOD,
    stringsAsFactors = FALSE
  )
}

ar_codex_run_variant_on_U <- function(variant_id, U, true_labels, settings,
                                      q_grid, a, epsilon, run_bic = TRUE,
                                      v09b_threshold = 0.1) {
  t0 <- proc.time()
  boot <- ar_codex_bootstrap_variant_distance(
    U, variant_id, settings, q_grid, a, epsilon,
    v09b_threshold = v09b_threshold
  )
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
    method = variant_id,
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
    distance_long = sep,
    S_true = as.integer(true_labels),
    S_oracle = oracle_labels,
    S_star_knee = labels,
    S_star_bic = labels_bic,
    extra = boot$original[setdiff(names(boot$original), c("D", "diagnostics"))]
  )
}
