# Evaluation helpers for AR_Codex methods.

ar_codex_generate_U <- function(rep_id, settings, dof_true, Sigma, seed) {
  set.seed(seed + rep_id)
  sim_grouped_t_copula(settings$n, dof_true, Sigma)
}

ar_codex_run_benchmark_on_U <- function(U, dof_true, true_labels, settings, run_bic = TRUE) {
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
  sel <- ar_codex_select_k(D_star, hc, U, settings$K_range, run_bic = run_bic)
  labels <- ar_codex_cutree_or_na(hc, sel$K_knee, ncol(U))
  labels_bic <- ar_codex_cutree_or_na(hc, sel$K_bic, ncol(U))
  true_K <- length(unique(true_labels))
  oracle_labels <- ar_codex_cutree_or_na(hc, true_K, ncol(U))
  elapsed <- (proc.time() - t0)[["elapsed"]]

  sep <- ar_codex_distance_separation(D_star, true_labels)
  within_mean <- mean(sep$distance[sep$pair_type == "within"], na.rm = TRUE)
  between_mean <- mean(sep$distance[sep$pair_type == "between"], na.rm = TRUE)

  list(
    method = "M3_benchmark",
    D = D_star,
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
    nan_count = sum(!is.finite(D_star)),
    zero_count = 0L,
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

ar_codex_group_string <- function(x) {
  if (length(x) == 0L || all(is.na(x))) return(NA_character_)
  paste(as.integer(x), collapse = " ")
}

ar_codex_add_group_outputs <- function(result, true_labels) {
  result$S_true <- as.integer(true_labels)
  result$S_oracle <- result$oracle_labels
  result$S_star_knee <- result$labels
  if (is.null(result$S_star_bic)) result$S_star_bic <- result$labels_bic
  result
}

ar_codex_result_row <- function(rep_id, result, settings) {
  K_knee <- if (!is.null(result$K_knee)) result$K_knee else result$selected_K
  K_bic <- if (!is.null(result$K_bic)) result$K_bic else result$K_aic
  ARI_knee <- if (!is.null(result$ARI_knee)) result$ARI_knee else result$ARI
  ARI_bic <- if (!is.null(result$ARI_bic)) result$ARI_bic else NA_real_
  S_true <- if (!is.null(result$S_true)) result$S_true else integer()
  S_oracle <- if (!is.null(result$S_oracle)) result$S_oracle else result$oracle_labels
  S_star_knee <- if (!is.null(result$S_star_knee)) result$S_star_knee else result$labels
  S_star_bic <- if (!is.null(result$S_star_bic)) result$S_star_bic else rep(NA_integer_, length(S_star_knee))
  data.frame(
    method = result$method,
    rep = rep_id,
    run_mode = settings$run_mode,
    n = settings$n,
    B = settings$B,
    q = settings$q,
    selected_K = K_knee,
    K_knee = K_knee,
    K_bic = K_bic,
    K_aic = NA_integer_,
    ARI = ARI_knee,
    ARI_knee = ARI_knee,
    ARI_bic = ARI_bic,
    oracle_ARI = result$oracle_ARI,
    runtime_sec = result$runtime_sec,
    failure = result$failure,
    nan_count = result$nan_count,
    zero_count = result$zero_count,
    within_mean = result$within_mean,
    between_mean = result$between_mean,
    separation = result$separation,
    S_true = ar_codex_group_string(S_true),
    S_oracle = ar_codex_group_string(S_oracle),
    S_star_knee = ar_codex_group_string(S_star_knee),
    S_star_bic = ar_codex_group_string(S_star_bic),
    stringsAsFactors = FALSE
  )
}

ar_codex_summarise_results <- function(rows) {
  metrics <- intersect(
    c("ARI", "ARI_knee", "ARI_bic", "oracle_ARI", "runtime_sec", "nan_count", "separation"),
    names(rows)
  )
  methods <- unique(rows$method)
  out <- data.frame(method = methods, stringsAsFactors = FALSE)
  for (metric in metrics) {
    means <- numeric(length(methods))
    sds <- numeric(length(methods))
    for (idx in seq_along(methods)) {
      x <- rows[[metric]][rows$method == methods[idx]]
      means[idx] <- if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
      sds[idx] <- if (sum(!is.na(x)) <= 1L) NA_real_ else stats::sd(x, na.rm = TRUE)
    }
    out[[paste0(metric, "_mean")]] <- means
    out[[paste0(metric, "_sd")]] <- sds
  }
  failures <- aggregate(failure ~ method, data = rows, FUN = mean)
  names(failures)[2] <- "failure_rate"
  merge(out, failures, by = "method", all.x = TRUE)
}

ar_codex_failure_result <- function(method, dim, message = NA_character_) {
  list(
    method = method,
    D = matrix(NA_real_, dim, dim),
    selected_K = NA_integer_,
    K_knee = NA_integer_,
    K_bic = NA_integer_,
    K_aic = NA_integer_,
    labels = rep(NA_integer_, dim),
    labels_bic = rep(NA_integer_, dim),
    oracle_labels = rep(NA_integer_, dim),
    ARI = NA_real_,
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
    S_true = rep(NA_integer_, dim),
    S_oracle = rep(NA_integer_, dim),
    S_star_knee = rep(NA_integer_, dim),
    S_star_bic = rep(NA_integer_, dim),
    distance_long = data.frame(pair_type = character(), distance = numeric()),
    error = message
  )
}

ar_codex_plot_method_suite <- function(result_rows, raw, dist_long, plot_dir, prefix, include_failure = TRUE) {
  p_ari <- ggplot2::ggplot(result_rows, ggplot2::aes(x = method, y = ARI, fill = method)) +
    ggplot2::geom_boxplot(show.legend = FALSE) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(x = NULL, y = "ARI", title = "ARI by Method")
  ar_codex_save_plot(p_ari, file.path(plot_dir, paste0(prefix, "_ari_boxplot")), width = 10, height = 5)

  p_k <- ggplot2::ggplot(result_rows, ggplot2::aes(x = method, fill = factor(selected_K))) +
    ggplot2::geom_bar(position = "dodge") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(x = NULL, y = "Replicates", fill = "K", title = "Selected K by Method")
  ar_codex_save_plot(p_k, file.path(plot_dir, paste0(prefix, "_selected_k")), width = 10, height = 5)

  p_sep <- ggplot2::ggplot(dist_long, ggplot2::aes(x = pair_type, y = distance, fill = pair_type)) +
    ggplot2::geom_boxplot(show.legend = FALSE) +
    ggplot2::facet_wrap(~ method, scales = "free_y") +
    ggplot2::theme_bw() +
    ggplot2::labs(x = NULL, y = "Distance", title = "Within vs Between Distances")
  ar_codex_save_plot(p_sep, file.path(plot_dir, paste0(prefix, "_within_between_distance")), width = 11, height = 7)

  p_time <- ggplot2::ggplot(result_rows, ggplot2::aes(x = method, y = runtime_sec, fill = method)) +
    ggplot2::geom_boxplot(show.legend = FALSE) +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(x = NULL, y = "Seconds", title = "Runtime by Method")
  ar_codex_save_plot(p_time, file.path(plot_dir, paste0(prefix, "_runtime")), width = 10, height = 5)

  diag_df <- result_rows[, c("method", "rep", "failure", "nan_count", "zero_count")]
  diag_long <- reshape(
    diag_df,
    varying = c("failure", "nan_count", "zero_count"),
    v.names = "value",
    timevar = "metric",
    times = c("failure", "nan_count", "zero_count"),
    direction = "long"
  )
  p_diag <- ggplot2::ggplot(diag_long, ggplot2::aes(x = method, y = as.numeric(value), fill = metric)) +
    ggplot2::geom_col(position = "dodge") +
    ggplot2::theme_bw() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
    ggplot2::labs(x = NULL, y = "Count/rate", fill = "Metric", title = "Failure, NaN, and Zero-Count Diagnostics")
  ar_codex_save_plot(p_diag, file.path(plot_dir, paste0(prefix, "_failure_nan_zero")), width = 11, height = 5)

  mean_distance_long <- do.call(rbind, lapply(split(raw, vapply(raw, `[[`, character(1), "method")), function(items) {
    Ds <- lapply(items, `[[`, "D")
    M <- Reduce("+", Ds) / length(Ds)
    ar_codex_matrix_to_long(M, items[[1]]$method)
  }))
  p_d <- ggplot2::ggplot(mean_distance_long, ggplot2::aes(x = col, y = row, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::coord_equal() +
    ggplot2::facet_wrap(~ method) +
    ggplot2::scale_fill_viridis_c(option = "C", na.value = "grey90") +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Variable", y = "Variable", fill = "Distance", title = "Mean Pairwise Distance Heatmaps")
  ar_codex_save_plot(p_d, file.path(plot_dir, paste0(prefix, "_mean_distance_heatmaps")), width = 11, height = 8)

  co_long <- do.call(rbind, lapply(split(raw, vapply(raw, `[[`, character(1), "method")), function(items) {
    co <- ar_codex_coclustering_matrix(lapply(items, `[[`, "labels"))
    ar_codex_matrix_to_long(co, items[[1]]$method)
  }))
  p_co <- ggplot2::ggplot(co_long, ggplot2::aes(x = col, y = row, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::coord_equal() +
    ggplot2::facet_wrap(~ method) +
    ggplot2::scale_fill_viridis_c(option = "B", limits = c(0, 1), na.value = "grey90") +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Variable", y = "Variable", fill = "P", title = "Co-Clustering Probability Heatmaps")
  ar_codex_save_plot(p_co, file.path(plot_dir, paste0(prefix, "_coclustering_heatmaps")), width = 11, height = 8)

  invisible(list(mean_distance_long = mean_distance_long, coclustering_long = co_long))
}
