# Run the current Method 3 benchmark through an AR_Codex wrapper.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "utils.R"))
ar_codex_source_config()
ar_codex_ensure_directories()
ar_codex_require_packages(c("nvmix", "ggplot2", "mclust"))
ar_codex_source_project_functions()
source(file.path(AR_CODEX_PATHS$root, "R", "ar_clustering.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_evaluation.R"))

set.seed(AR_CODEX_SEED)
rows <- list()
raw <- vector("list", AR_CODEX_SETTINGS$reps)

for (rep_id in seq_len(AR_CODEX_SETTINGS$reps)) {
  U <- ar_codex_generate_U(rep_id, AR_CODEX_SETTINGS, AR_CODEX_DOF_TRUE, AR_CODEX_SIGMA, AR_CODEX_SEED)
  res <- tryCatch(
    ar_codex_run_benchmark_on_U(
      U = U,
      dof_true = AR_CODEX_DOF_TRUE,
      true_labels = AR_CODEX_TRUE_LABELS,
      settings = AR_CODEX_SETTINGS,
      run_aic = AR_CODEX_RUN_AIC
    ),
    error = function(e) {
      list(
        method = "M3_benchmark",
        D = matrix(NA_real_, AR_CODEX_DIM, AR_CODEX_DIM),
        selected_K = NA_integer_,
        K_aic = NA_integer_,
        labels = rep(NA_integer_, AR_CODEX_DIM),
        oracle_labels = rep(NA_integer_, AR_CODEX_DIM),
        ARI = NA_real_,
        oracle_ARI = NA_real_,
        runtime_sec = NA_real_,
        nan_count = NA_integer_,
        zero_count = NA_integer_,
        failure = TRUE,
        within_mean = NA_real_,
        between_mean = NA_real_,
        separation = NA_real_,
        distance_long = data.frame(pair_type = character(), distance = numeric()),
        error = conditionMessage(e)
      )
    }
  )
  rows[[rep_id]] <- ar_codex_result_row(rep_id, res, AR_CODEX_SETTINGS)
  raw[[rep_id]] <- res
}

result_rows <- do.call(rbind, rows)
summary_rows <- ar_codex_summarise_results(result_rows)
valid_D <- lapply(raw, `[[`, "D")
mean_D <- Reduce("+", valid_D) / length(valid_D)
co <- ar_codex_coclustering_matrix(lapply(raw, `[[`, "labels"))

ar_codex_write_csv(result_rows, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_replicates.csv"))
ar_codex_write_csv(summary_rows, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_summary.csv"))
ar_codex_write_csv(mean_D, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_mean_distance.csv"), row.names = TRUE)
if (!is.null(co)) ar_codex_write_csv(co, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_coclustering.csv"), row.names = TRUE)
ar_codex_save_rds(raw, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_raw.rds"))

dist_long <- do.call(rbind, Map(function(rep_id, res) {
  data.frame(rep = rep_id, method = res$method, res$distance_long)
}, seq_along(raw), raw))
ar_codex_write_csv(dist_long, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_distance_separation.csv"))

p_ari <- ggplot2::ggplot(result_rows, ggplot2::aes(x = method, y = ARI)) +
  ggplot2::geom_boxplot(fill = "#6aaed6") +
  ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.08), size = 2) +
  ggplot2::theme_bw() +
  ggplot2::labs(x = NULL, y = "ARI", title = "Benchmark ARI")
ar_codex_save_plot(p_ari, file.path(AR_CODEX_PATHS$plots_benchmark, "benchmark_ari_boxplot"))

p_k <- ggplot2::ggplot(result_rows, ggplot2::aes(x = factor(selected_K))) +
  ggplot2::geom_bar(fill = "#74a089") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = "Selected K", y = "Replicates", title = "Benchmark Selected K")
ar_codex_save_plot(p_k, file.path(AR_CODEX_PATHS$plots_benchmark, "benchmark_selected_k"))

p_d <- ggplot2::ggplot(ar_codex_matrix_to_long(mean_D, "M3_benchmark"), ggplot2::aes(x = col, y = row, fill = value)) +
  ggplot2::geom_tile() +
  ggplot2::coord_equal() +
  ggplot2::scale_fill_viridis_c(option = "C", na.value = "grey90") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = "Variable", y = "Variable", fill = "Distance", title = "Benchmark Mean Pairwise Distance")
ar_codex_save_plot(p_d, file.path(AR_CODEX_PATHS$plots_benchmark, "benchmark_mean_distance_heatmap"))

if (!is.null(co)) {
  p_co <- ggplot2::ggplot(ar_codex_matrix_to_long(co, "M3_benchmark"), ggplot2::aes(x = col, y = row, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::coord_equal() +
    ggplot2::scale_fill_viridis_c(option = "B", limits = c(0, 1)) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Variable", y = "Variable", fill = "P", title = "Benchmark Co-Clustering Probability")
  ar_codex_save_plot(p_co, file.path(AR_CODEX_PATHS$plots_benchmark, "benchmark_coclustering_heatmap"))
}

p_sep <- ggplot2::ggplot(dist_long, ggplot2::aes(x = pair_type, y = distance, fill = pair_type)) +
  ggplot2::geom_boxplot() +
  ggplot2::theme_bw() +
  ggplot2::labs(x = NULL, y = "Distance", title = "Benchmark Within vs Between Distances") +
  ggplot2::theme(legend.position = "none")
ar_codex_save_plot(p_sep, file.path(AR_CODEX_PATHS$plots_benchmark, "benchmark_within_between_distance"))

ar_codex_log_message("01_run_benchmark.R completed benchmark wrapper run.")
ar_codex_append_task_note(
  "Benchmark Wrapper",
  c(
    sprintf("- What changed? Ran Method 3 benchmark wrapper in `%s` mode.", AR_CODEX_SETTINGS$run_mode),
    "- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and wrapped existing `compute_D_star()` logic.",
    sprintf("- What passed? Saved benchmark CSV/RDS/plots under `%s` and `%s`.", AR_CODEX_PATHS$results_benchmark, AR_CODEX_PATHS$plots_benchmark),
    "- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.",
    "- What assumptions were made? Knee-WCSS is the main selected-K rule; min-AIC remains disabled unless configured."
  )
)
