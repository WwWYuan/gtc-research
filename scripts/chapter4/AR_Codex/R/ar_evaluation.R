# Evaluation helpers for AR_Codex methods.

ar_codex_generate_U <- function(rep_id, settings, dof_true, Sigma, seed) {
  set.seed(seed + rep_id)
  sim_grouped_t_copula(settings$n, dof_true, Sigma)
}

ar_codex_run_benchmark_on_U <- function(U, dof_true, true_labels, settings, run_aic = FALSE) {
  t0 <- proc.time()
  D_star <- compute_D_star(
    U,
    B = settings$B,
    q = settings$q,
    nm = settings$benchmark_nm,
    verbose = FALSE
  )
  rownames(D_star) <- colnames(D_star) <- paste0("X", seq_len(ncol(U)))
  hc <- hclust(as.dist(D_star), method = settings$linkage)
  sel <- ar_codex_select_k(D_star, hc, U, settings$K_range, run_aic = run_aic)
  labels <- cutree(hc, k = sel$K_knee)
  true_K <- length(unique(true_labels))
  oracle_labels <- cutree(hc, k = true_K)
  elapsed <- (proc.time() - t0)[["elapsed"]]

  sep <- ar_codex_distance_separation(D_star, true_labels)
  within_mean <- mean(sep$distance[sep$pair_type == "within"], na.rm = TRUE)
  between_mean <- mean(sep$distance[sep$pair_type == "between"], na.rm = TRUE)

  list(
    method = "M3_benchmark",
    D = D_star,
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
    nan_count = sum(!is.finite(D_star)),
    zero_count = NA_integer_,
    failure = FALSE,
    within_mean = within_mean,
    between_mean = between_mean,
    separation = between_mean - within_mean,
    distance_long = sep
  )
}

ar_codex_result_row <- function(rep_id, result, settings) {
  data.frame(
    method = result$method,
    rep = rep_id,
    run_mode = settings$run_mode,
    n = settings$n,
    B = settings$B,
    q = settings$q,
    selected_K = result$selected_K,
    K_aic = result$K_aic,
    ARI = result$ARI,
    oracle_ARI = result$oracle_ARI,
    runtime_sec = result$runtime_sec,
    failure = result$failure,
    nan_count = result$nan_count,
    zero_count = result$zero_count,
    within_mean = result$within_mean,
    between_mean = result$between_mean,
    separation = result$separation,
    stringsAsFactors = FALSE
  )
}

ar_codex_summarise_results <- function(rows) {
  stats <- aggregate(
    cbind(ARI, oracle_ARI, runtime_sec, nan_count, separation) ~ method,
    data = rows,
    FUN = function(x) c(mean = mean(x, na.rm = TRUE), sd = stats::sd(x, na.rm = TRUE))
  )
  out <- data.frame(method = stats$method)
  for (nm in names(stats)[-1]) {
    out[[paste0(nm, "_mean")]] <- stats[[nm]][, "mean"]
    out[[paste0(nm, "_sd")]] <- stats[[nm]][, "sd"]
  }
  failures <- aggregate(failure ~ method, data = rows, FUN = mean)
  names(failures)[2] <- "failure_rate"
  merge(out, failures, by = "method", all.x = TRUE)
}
