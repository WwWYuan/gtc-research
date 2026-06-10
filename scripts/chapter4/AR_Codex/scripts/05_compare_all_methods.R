# Compare benchmark, V01-V10, combined method, and Method 1/2 if available.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "utils.R"))
ar_codex_source_config()
ar_codex_ensure_directories()
ar_codex_require_packages(c("ggplot2"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_evaluation.R"))

status <- ar_codex_git_status_text()
ar_codex_append_task_note(
  "Final Comparison Stage Start",
  c(
    "- Git status before stage:",
    paste0("  ", gsub("\n", "\n  ", status)),
    "- Branch target: `ar-codex/final-comparison`.",
    "- Plan: combine benchmark, V01-V10, C01, Method 1/2 availability, plots, and final report."
  )
)

required <- c(
  file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_replicates.csv"),
  file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_summary.csv"),
  file.path(AR_CODEX_PATHS$results_individual, "individual_variant_replicates.csv"),
  file.path(AR_CODEX_PATHS$results_individual, "individual_variant_summary.csv"),
  file.path(AR_CODEX_PATHS$results_combined, "combined_replicates.csv"),
  file.path(AR_CODEX_PATHS$results_combined, "combined_summary.csv")
)
missing <- required[!file.exists(required)]
if (length(missing)) stop("Missing required comparison inputs: ", paste(missing, collapse = ", "), call. = FALSE)

bench_rep <- utils::read.csv(required[1], check.names = FALSE)
bench_sum <- utils::read.csv(required[2], check.names = FALSE)
ind_rep <- utils::read.csv(required[3], check.names = FALSE)
ind_sum <- utils::read.csv(required[4], check.names = FALSE)
comb_rep <- utils::read.csv(required[5], check.names = FALSE)
comb_sum <- utils::read.csv(required[6], check.names = FALSE)

all_reps <- rbind(bench_rep, ind_rep, comb_rep)
all_summary <- rbind(
  transform(bench_sum, label = "Method 3 benchmark"),
  ind_sum[, union(names(bench_sum), names(ind_sum))],
  transform(comb_sum, label = "C01 combined")
)
if (!"label" %in% names(all_summary)) all_summary$label <- all_summary$method
all_summary <- all_summary[order(-all_summary$ARI_mean, -all_summary$oracle_ARI_mean), ]

ar_codex_write_csv(all_reps, file.path(AR_CODEX_PATHS$results_comparison, "all_method_replicates.csv"))
ar_codex_write_csv(all_summary, file.path(AR_CODEX_PATHS$results_comparison, "all_method_summary.csv"))

dist_files <- c(
  file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_distance_separation.csv"),
  file.path(AR_CODEX_PATHS$results_individual, "individual_variant_distance_separation.csv"),
  file.path(AR_CODEX_PATHS$results_combined, "combined_distance_separation.csv")
)
dist_long <- do.call(rbind, lapply(dist_files, utils::read.csv, check.names = FALSE))
ar_codex_write_csv(dist_long, file.path(AR_CODEX_PATHS$results_comparison, "all_distance_separation.csv"))

bench_D <- utils::read.csv(file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_mean_distance.csv"), row.names = 1, check.names = FALSE)
bench_D_long <- ar_codex_matrix_to_long(as.matrix(bench_D), "M3_benchmark")
ind_D_long <- utils::read.csv(file.path(AR_CODEX_PATHS$results_individual, "individual_variant_mean_distances_long.csv"), check.names = FALSE)
comb_D_long <- utils::read.csv(file.path(AR_CODEX_PATHS$results_combined, "combined_mean_distances_long.csv"), check.names = FALSE)
all_D_long <- rbind(bench_D_long, ind_D_long, comb_D_long)
ar_codex_write_csv(all_D_long, file.path(AR_CODEX_PATHS$results_comparison, "all_mean_distances_long.csv"))

bench_co <- utils::read.csv(file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_coclustering.csv"), row.names = 1, check.names = FALSE)
bench_co_long <- ar_codex_matrix_to_long(as.matrix(bench_co), "M3_benchmark")
ind_co_long <- utils::read.csv(file.path(AR_CODEX_PATHS$results_individual, "individual_variant_coclustering_long.csv"), check.names = FALSE)
comb_co_long <- utils::read.csv(file.path(AR_CODEX_PATHS$results_combined, "combined_coclustering_long.csv"), check.names = FALSE)
all_co_long <- rbind(bench_co_long, ind_co_long, comb_co_long)
ar_codex_write_csv(all_co_long, file.path(AR_CODEX_PATHS$results_comparison, "all_coclustering_long.csv"))

method12 <- data.frame(
  method = c("Method1", "Method2_CCC", "Method2_CD"),
  availability = c("not found as clean reusable runner", "available in exploratory Rmd/script only", "available in exploratory Rmd/script only"),
  source = c(
    NA,
    "Script/chapter4/Bootstrap_2.Rmd; Script/chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.R",
    "Script/chapter4/Bootstrap_2.Rmd; Script/chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.R"
  ),
  included_in_numeric_comparison = c(FALSE, FALSE, FALSE)
)
ar_codex_write_csv(method12, file.path(AR_CODEX_PATHS$results_comparison, "method1_method2_availability.csv"))

p_ari <- ggplot2::ggplot(all_reps, ggplot2::aes(x = method, y = ARI, fill = method)) +
  ggplot2::geom_boxplot(show.legend = FALSE) +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
  ggplot2::labs(x = NULL, y = "ARI", title = "ARI by Method")
ar_codex_save_plot(p_ari, file.path(AR_CODEX_PATHS$plots_comparison, "all_ari_boxplot"), width = 12, height = 5)

p_k <- ggplot2::ggplot(all_reps, ggplot2::aes(x = method, fill = factor(selected_K))) +
  ggplot2::geom_bar(position = "dodge") +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
  ggplot2::labs(x = NULL, y = "Replicates", fill = "K", title = "Selected K by Method")
ar_codex_save_plot(p_k, file.path(AR_CODEX_PATHS$plots_comparison, "all_selected_k"), width = 12, height = 5)

p_time <- ggplot2::ggplot(all_reps, ggplot2::aes(x = method, y = runtime_sec, fill = method)) +
  ggplot2::geom_boxplot(show.legend = FALSE) +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
  ggplot2::labs(x = NULL, y = "Seconds", title = "Runtime by Method")
ar_codex_save_plot(p_time, file.path(AR_CODEX_PATHS$plots_comparison, "all_runtime"), width = 12, height = 5)

diag_df <- all_reps[, c("method", "rep", "failure", "nan_count", "zero_count")]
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
ar_codex_save_plot(p_diag, file.path(AR_CODEX_PATHS$plots_comparison, "all_failure_nan_zero"), width = 12, height = 5)

p_sep <- ggplot2::ggplot(dist_long, ggplot2::aes(x = pair_type, y = distance, fill = pair_type)) +
  ggplot2::geom_boxplot(show.legend = FALSE) +
  ggplot2::facet_wrap(~ method, scales = "free_y") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = NULL, y = "Distance", title = "Within vs Between Distances")
ar_codex_save_plot(p_sep, file.path(AR_CODEX_PATHS$plots_comparison, "all_within_between_distance"), width = 12, height = 8)

p_D <- ggplot2::ggplot(all_D_long, ggplot2::aes(x = col, y = row, fill = value)) +
  ggplot2::geom_tile() +
  ggplot2::coord_equal() +
  ggplot2::facet_wrap(~ method) +
  ggplot2::scale_fill_viridis_c(option = "C", na.value = "grey90") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = "Variable", y = "Variable", fill = "Distance", title = "Mean Pairwise Distance Heatmaps")
ar_codex_save_plot(p_D, file.path(AR_CODEX_PATHS$plots_comparison, "all_mean_distance_heatmaps"), width = 12, height = 9)

p_co <- ggplot2::ggplot(all_co_long, ggplot2::aes(x = col, y = row, fill = value)) +
  ggplot2::geom_tile() +
  ggplot2::coord_equal() +
  ggplot2::facet_wrap(~ method) +
  ggplot2::scale_fill_viridis_c(option = "B", limits = c(0, 1), na.value = "grey90") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = "Variable", y = "Variable", fill = "P", title = "Co-Clustering Probability Heatmaps")
ar_codex_save_plot(p_co, file.path(AR_CODEX_PATHS$plots_comparison, "all_coclustering_heatmaps"), width = 12, height = 9)

top <- head(all_summary, 6)
report <- c(
  "# AR_Codex Report",
  "",
  sprintf("Generated: %s", ar_codex_timestamp()),
  "",
  "## Experiment Settings",
  "",
  sprintf("- Run mode: `%s`", AR_CODEX_SETTINGS$run_mode),
  sprintf("- Sample size per replicate: `%s`", AR_CODEX_SETTINGS$n),
  sprintf("- Replicates: `%s`", AR_CODEX_SETTINGS$reps),
  sprintf("- Bootstrap distance replicates: `%s`", AR_CODEX_SETTINGS$B),
  sprintf("- q grid: `%s`", paste(AR_CODEX_Q_GRID, collapse = ", ")),
  sprintf("- Linkage: `%s`", AR_CODEX_SETTINGS$linkage),
  sprintf("- K range: `%s`", paste(AR_CODEX_SETTINGS$K_range, collapse = ", ")),
  sprintf("- True dof vector: `%s`", paste(AR_CODEX_DOF_TRUE, collapse = ", ")),
  "",
  "## Codebase Inventory Summary",
  "",
  "- Existing Method 3 is wrapped from `Script/chapter4/AR method pipline script.R` without editing upstream code.",
  "- The benchmark uses D1 log-ratio distance, median bootstrap aggregation, complete linkage, and Knee-WCSS K-selection.",
  "- Method 2 CCC/CD comparisons exist in exploratory chapter 4 files but not as clean reusable runners; Method 1 was not found as a clean runner.",
  "",
  "## Method Definitions",
  "",
  "- `M3_benchmark`: existing median-bootstrap AR Method 3 wrapper.",
  "- `V01`-`V10`: standalone variants defined in `SPEC.md` and implemented in `R/ar_distances.R`.",
  "- `C01_combined`: evidence-based combination of V07 correlation-aware regions, V09 exchangeability scoring, and V05 multi-q inverse-variance weighting.",
  "",
  "## Summary Table",
  "",
  paste(utils::capture.output(print(top[, c("method", "ARI_mean", "oracle_ARI_mean", "separation_mean", "runtime_sec_mean", "failure_rate")], row.names = FALSE)), collapse = "\n"),
  "",
  "Full CSV summary: `scripts/chapter4/AR_Codex/results/comparison/all_method_summary.csv`.",
  "",
  "## Interpretation",
  "",
  sprintf("- Best mean ARI in this run: `%s` (%.4f).", all_summary$method[1], all_summary$ARI_mean[1]),
  sprintf("- C01 mean ARI: %.4f; benchmark mean ARI: %.4f.", all_summary$ARI_mean[match("C01_combined", all_summary$method)], all_summary$ARI_mean[match("M3_benchmark", all_summary$method)]),
  "- Oracle-K ARI is reported because selected-K instability can obscure pairwise distance quality.",
  "- The combined method was not assumed to dominate; it was tested as one evidence-based combination and should be judged by the final summary table.",
  "",
  "## Plots",
  "",
  "- `plots/comparison/all_ari_boxplot.png`",
  "- `plots/comparison/all_selected_k.png`",
  "- `plots/comparison/all_mean_distance_heatmaps.png`",
  "- `plots/comparison/all_coclustering_heatmaps.png`",
  "- `plots/comparison/all_within_between_distance.png`",
  "- `plots/comparison/all_runtime.png`",
  "- `plots/comparison/all_failure_nan_zero.png`",
  "",
  "## Limitations",
  "",
  "- AIC selection is disabled by default because repeated `fitgStudentcopula()` calls are expensive and can fail in small samples.",
  "- Full production-scale thesis simulations would need larger `n`, `B`, and `reps` than this isolated staged run.",
  "- The current simulation uses positive equicorrelation, so V07's negative-correlation NW/SE branch is implemented but rarely activated.",
  "",
  "## Recommended Next Steps",
  "",
  "- Re-run with larger `AR_CODEX_SETTINGS` if compute budget allows.",
  "- Enable AIC selection for a smaller subset to compare K-selection behavior against the original Method 3 scripts.",
  "- If Method 2 needs numeric comparison, extract a clean parameterized runner from the exploratory Rmd/script first."
)
cat(paste(report, collapse = "\n"), file = file.path(AR_CODEX_PATHS$results_comparison, "AR_Codex_report.md"))

ar_codex_log_message("05_compare_all_methods.R completed final comparison and report.")
ar_codex_append_task_note(
  "Final Comparison Complete",
  c(
    sprintf("- What changed? Generated all-method comparison and final report in `%s` mode.", AR_CODEX_SETTINGS$run_mode),
    "- What was tested? Combined benchmark, V01-V10, and C01 outputs; Method 1/2 availability documented.",
    sprintf("- What passed? Report saved at `%s`.", file.path(AR_CODEX_PATHS$results_comparison, "AR_Codex_report.md")),
    "- What failed? Method 1/2 were not included numerically because clean reusable runners were not available.",
    "- What assumptions were made? Numeric final comparison is limited to methods implemented in AR_Codex plus wrapped Method 3."
  )
)
