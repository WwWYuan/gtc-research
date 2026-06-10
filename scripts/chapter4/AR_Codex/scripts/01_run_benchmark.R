# Run the V2 benchmark: V02 absolute-deviation transform.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "utils.R"))
ar_codex_source_config()
ar_codex_ensure_directories()
ar_codex_require_packages(c("nvmix", "ggplot2", "mclust"))
ar_codex_source_project_functions()
source(file.path(AR_CODEX_PATHS$root, "R", "ar_counts.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_transforms.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_distances.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_clustering.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_evaluation.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_variants.R"))

set.seed(AR_CODEX_SEED)
rows <- list()
raw <- vector("list", AR_CODEX_SETTINGS$reps)

for (rep_id in seq_len(AR_CODEX_SETTINGS$reps)) {
  U <- ar_codex_generate_U(rep_id, AR_CODEX_SETTINGS, AR_CODEX_DOF_TRUE, AR_CODEX_SIGMA, AR_CODEX_SEED)
  res <- tryCatch(
    ar_codex_run_variant_on_U(
      variant_id = AR_CODEX_BENCHMARK_METHOD,
      U = U,
      true_labels = AR_CODEX_TRUE_LABELS,
      settings = AR_CODEX_SETTINGS,
      q_grid = AR_CODEX_Q_GRID,
      a = AR_CODEX_PSEUDOCOUNT,
      epsilon = AR_CODEX_EPSILON,
      run_bic = AR_CODEX_RUN_BIC,
      v09b_threshold = AR_CODEX_V09B_EPSILON
    ),
    error = function(e) {
      out <- ar_codex_failure_result(AR_CODEX_BENCHMARK_METHOD, AR_CODEX_DIM, conditionMessage(e))
      out$S_true <- AR_CODEX_TRUE_LABELS
      out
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
co_bic <- ar_codex_coclustering_matrix(lapply(raw, `[[`, "labels_bic"))

ar_codex_write_csv(result_rows, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_replicates.csv"))
ar_codex_write_csv(summary_rows, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_summary.csv"))
ar_codex_write_csv(mean_D, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_mean_distance.csv"), row.names = TRUE)
if (!is.null(co)) ar_codex_write_csv(co, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_coclustering.csv"), row.names = TRUE)
if (!is.null(co_bic)) ar_codex_write_csv(co_bic, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_coclustering_bic.csv"), row.names = TRUE)
ar_codex_save_rds(raw, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_raw.rds"))

dist_long <- do.call(rbind, Map(function(rep_id, res) {
  data.frame(rep = rep_id, method = res$method, res$distance_long)
}, seq_along(raw), raw))
ar_codex_write_csv(dist_long, file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_distance_separation.csv"))

p_ari <- ggplot2::ggplot(result_rows, ggplot2::aes(x = method, y = ARI_knee)) +
  ggplot2::geom_boxplot(fill = "#6aaed6") +
  ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.08), size = 2) +
  ggplot2::theme_bw() +
  ggplot2::labs(x = NULL, y = "ARI (Knee-WCSS)", title = "V02 Benchmark ARI")
ar_codex_save_plot(p_ari, file.path(AR_CODEX_PATHS$plots_benchmark, "benchmark_ari_boxplot"))

p_k <- ggplot2::ggplot(result_rows, ggplot2::aes(x = factor(K_knee))) +
  ggplot2::geom_bar(fill = "#74a089") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = "Knee-WCSS K", y = "Replicates", title = "V02 Benchmark Selected K")
ar_codex_save_plot(p_k, file.path(AR_CODEX_PATHS$plots_benchmark, "benchmark_selected_k"))

p_d <- ggplot2::ggplot(ar_codex_matrix_to_long(mean_D, AR_CODEX_BENCHMARK_METHOD), ggplot2::aes(x = col, y = row, fill = value)) +
  ggplot2::geom_tile() +
  ggplot2::coord_equal() +
  ggplot2::scale_fill_viridis_c(option = "C", na.value = "grey90") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = "Variable", y = "Variable", fill = "Distance", title = "V02 Benchmark Mean Pairwise Distance")
ar_codex_save_plot(p_d, file.path(AR_CODEX_PATHS$plots_benchmark, "benchmark_mean_distance_heatmap"))

if (!is.null(co)) {
  p_co <- ggplot2::ggplot(ar_codex_matrix_to_long(co, AR_CODEX_BENCHMARK_METHOD), ggplot2::aes(x = col, y = row, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::coord_equal() +
    ggplot2::scale_fill_viridis_c(option = "B", limits = c(0, 1)) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Variable", y = "Variable", fill = "P", title = "V02 Benchmark Co-Clustering Probability")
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
  "V2 Benchmark Wrapper",
  c(
    sprintf("- What changed? Ran V2 `%s` absolute-deviation benchmark in `%s` mode.", AR_CODEX_BENCHMARK_METHOD, AR_CODEX_SETTINGS$run_mode),
    "- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.",
    sprintf("- What passed? Saved benchmark CSV/RDS/plots under `%s` and `%s`.", AR_CODEX_PATHS$results_benchmark, AR_CODEX_PATHS$plots_benchmark),
    "- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.",
    "- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds."
  )
)
