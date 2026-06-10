# Compare V2 fixed-Sigma active methods.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "utils.R"))
ar_codex_source_config()
ar_codex_ensure_directories()
ar_codex_require_packages(c("ggplot2"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_evaluation.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_variants.R"))

status <- ar_codex_git_status_text()
ar_codex_append_task_note(
  "V2 Final Comparison Stage Start",
  c(
    "- Git status before stage:",
    paste0("  ", gsub("\n", "\n  ", status)),
    "- Branch target: `ar-codex/v2-final`.",
    "- Plan: compare V2 active fixed-Sigma methods and mark V02 as benchmark."
  )
)

required <- c(
  file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_replicates.csv"),
  file.path(AR_CODEX_PATHS$results_benchmark, "benchmark_summary.csv"),
  file.path(AR_CODEX_PATHS$results_individual, "individual_variant_replicates.csv"),
  file.path(AR_CODEX_PATHS$results_individual, "individual_variant_summary.csv")
)
missing <- required[!file.exists(required)]
if (length(missing)) stop("Missing required V2 comparison inputs: ", paste(missing, collapse = ", "), call. = FALSE)

bench_rep <- utils::read.csv(required[1], check.names = FALSE)
bench_sum <- utils::read.csv(required[2], check.names = FALSE)
all_reps <- utils::read.csv(required[3], check.names = FALSE)
all_summary <- utils::read.csv(required[4], check.names = FALSE)
registry <- ar_codex_variant_registry()

if (!"active_v2" %in% names(all_summary) || !"benchmark_v2" %in% names(all_summary)) {
  all_summary <- merge(all_summary, registry[, c("method", "active_v2", "benchmark_v2")], by = "method", all.x = TRUE)
}
all_summary$active_v2[is.na(all_summary$active_v2)] <- FALSE
all_summary$benchmark_v2[is.na(all_summary$benchmark_v2)] <- all_summary$method[is.na(all_summary$benchmark_v2)] == AR_CODEX_BENCHMARK_METHOD
all_summary <- all_summary[all_summary$method %in% AR_CODEX_ACTIVE_VARIANTS, , drop = FALSE]
all_reps <- all_reps[all_reps$method %in% AR_CODEX_ACTIVE_VARIANTS, , drop = FALSE]
all_summary <- all_summary[order(-all_summary$ARI_knee_mean, -all_summary$ARI_bic_mean, -all_summary$oracle_ARI_mean), ]

inactive_present <- intersect(AR_CODEX_INACTIVE_VARIANTS, unique(all_reps$method))
if (length(inactive_present)) {
  stop("Inactive V2 variants are present in final summaries: ", paste(inactive_present, collapse = ", "), call. = FALSE)
}

ar_codex_write_csv(bench_rep, file.path(AR_CODEX_PATHS$results_comparison, "v2_benchmark_replicates.csv"))
ar_codex_write_csv(bench_sum, file.path(AR_CODEX_PATHS$results_comparison, "v2_benchmark_summary.csv"))
ar_codex_write_csv(all_reps, file.path(AR_CODEX_PATHS$results_comparison, "v2_all_method_replicates.csv"))
ar_codex_write_csv(all_summary, file.path(AR_CODEX_PATHS$results_comparison, "v2_all_method_summary.csv"))

dist_long <- utils::read.csv(file.path(AR_CODEX_PATHS$results_individual, "individual_variant_distance_separation.csv"), check.names = FALSE)
dist_long <- dist_long[dist_long$method %in% AR_CODEX_ACTIVE_VARIANTS, , drop = FALSE]
ar_codex_write_csv(dist_long, file.path(AR_CODEX_PATHS$results_comparison, "v2_all_distance_separation.csv"))

all_D_long <- utils::read.csv(file.path(AR_CODEX_PATHS$results_individual, "individual_variant_mean_distances_long.csv"), check.names = FALSE)
all_D_long <- all_D_long[all_D_long$method %in% AR_CODEX_ACTIVE_VARIANTS, , drop = FALSE]
ar_codex_write_csv(all_D_long, file.path(AR_CODEX_PATHS$results_comparison, "v2_all_mean_distances_long.csv"))

all_co_long <- utils::read.csv(file.path(AR_CODEX_PATHS$results_individual, "individual_variant_coclustering_long.csv"), check.names = FALSE)
all_co_long <- all_co_long[all_co_long$method %in% AR_CODEX_ACTIVE_VARIANTS, , drop = FALSE]
ar_codex_write_csv(all_co_long, file.path(AR_CODEX_PATHS$results_comparison, "v2_all_coclustering_long.csv"))

p_ari <- ggplot2::ggplot(all_reps, ggplot2::aes(x = method, y = ARI_knee, fill = method)) +
  ggplot2::geom_boxplot(show.legend = FALSE) +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
  ggplot2::labs(x = NULL, y = "ARI (Knee-WCSS)", title = "V2 ARI by Method")
ar_codex_save_plot(p_ari, file.path(AR_CODEX_PATHS$plots_comparison, "v2_all_ari_knee_boxplot"), width = 12, height = 5)

p_ari_bic <- ggplot2::ggplot(all_reps, ggplot2::aes(x = method, y = ARI_bic, fill = method)) +
  ggplot2::geom_boxplot(show.legend = FALSE) +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
  ggplot2::labs(x = NULL, y = "ARI (BIC)", title = "V2 BIC-Selected ARI by Method")
ar_codex_save_plot(p_ari_bic, file.path(AR_CODEX_PATHS$plots_comparison, "v2_all_ari_bic_boxplot"), width = 12, height = 5)

k_long <- reshape(
  all_reps[, c("method", "rep", "K_knee", "K_bic")],
  varying = c("K_knee", "K_bic"),
  v.names = "K",
  timevar = "selection",
  times = c("Knee-WCSS", "BIC"),
  direction = "long"
)
p_k <- ggplot2::ggplot(k_long, ggplot2::aes(x = method, fill = factor(K))) +
  ggplot2::geom_bar(position = "dodge") +
  ggplot2::facet_wrap(~ selection) +
  ggplot2::theme_bw() +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
  ggplot2::labs(x = NULL, y = "Replicates", fill = "K", title = "V2 Selected K by Method")
ar_codex_save_plot(p_k, file.path(AR_CODEX_PATHS$plots_comparison, "v2_all_selected_k"), width = 12, height = 6)

p_sep <- ggplot2::ggplot(dist_long, ggplot2::aes(x = pair_type, y = distance, fill = pair_type)) +
  ggplot2::geom_boxplot(show.legend = FALSE) +
  ggplot2::facet_wrap(~ method, scales = "free_y") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = NULL, y = "Distance", title = "V2 Within vs Between Distances")
ar_codex_save_plot(p_sep, file.path(AR_CODEX_PATHS$plots_comparison, "v2_all_within_between_distance"), width = 12, height = 8)

p_D <- ggplot2::ggplot(all_D_long, ggplot2::aes(x = col, y = row, fill = value)) +
  ggplot2::geom_tile() +
  ggplot2::coord_equal() +
  ggplot2::facet_wrap(~ method) +
  ggplot2::scale_fill_viridis_c(option = "C", na.value = "grey90") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = "Variable", y = "Variable", fill = "Distance", title = "V2 Mean Pairwise Distance Heatmaps")
ar_codex_save_plot(p_D, file.path(AR_CODEX_PATHS$plots_comparison, "v2_all_mean_distance_heatmaps"), width = 12, height = 9)

p_co <- ggplot2::ggplot(all_co_long, ggplot2::aes(x = col, y = row, fill = value)) +
  ggplot2::geom_tile() +
  ggplot2::coord_equal() +
  ggplot2::facet_wrap(~ method) +
  ggplot2::scale_fill_viridis_c(option = "B", limits = c(0, 1), na.value = "grey90") +
  ggplot2::theme_bw() +
  ggplot2::labs(x = "Variable", y = "Variable", fill = "P", title = "V2 Co-Clustering Probability Heatmaps")
ar_codex_save_plot(p_co, file.path(AR_CODEX_PATHS$plots_comparison, "v2_all_coclustering_heatmaps"), width = 12, height = 9)

top <- head(all_summary, 8)
bic_na_count <- sum(is.na(all_reps$K_bic))
report <- c(
  "# AR_Codex V2 Fixed-Sigma Report",
  "",
  sprintf("Generated: %s", ar_codex_timestamp()),
  "",
  "## Experiment Settings",
  "",
  sprintf("- Run mode: `%s`", AR_CODEX_SETTINGS$run_mode),
  sprintf("- Sample size per replicate: `%s`", AR_CODEX_SETTINGS$n),
  sprintf("- Replicates: `%s`", AR_CODEX_SETTINGS$reps),
  sprintf("- Bootstrap distance replicates: `%s`", AR_CODEX_SETTINGS$B),
  sprintf("- Benchmark: `%s` absolute-deviation transform", AR_CODEX_BENCHMARK_METHOD),
  sprintf("- Active methods: `%s`", paste(AR_CODEX_ACTIVE_VARIANTS, collapse = ", ")),
  sprintf("- Inactive methods excluded: `%s`", paste(AR_CODEX_INACTIVE_VARIANTS, collapse = ", ")),
  sprintf("- V09b epsilon: `%s`", AR_CODEX_V09B_EPSILON),
  sprintf("- BIC timeout per fit: `%s` seconds", AR_CODEX_BIC_TIMEOUT_SEC),
  sprintf("- Rows with unavailable BIC-selected K: `%s` of `%s`", bic_na_count, nrow(all_reps)),
  "",
  "## Summary Table",
  "",
  paste(utils::capture.output(print(top[, intersect(c("method", "benchmark_v2", "ARI_knee_mean", "ARI_bic_mean", "oracle_ARI_mean", "separation_mean", "runtime_sec_mean", "failure_rate"), names(top))], row.names = FALSE)), collapse = "\n"),
  "",
  "Full CSV summary: `scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv`.",
  "",
  "## Group Structure Outputs",
  "",
  "- Replicate CSVs include `S_true`, `S_oracle`, `S_star_knee`, and `S_star_bic`.",
  "- `v2_benchmark_replicates.csv` records benchmark V02 group structures explicitly.",
  "- Raw `.rds` files preserve vector/list structures.",
  "",
  "## Notes",
  "",
  "- `ARI` remains a backward-compatible alias for `ARI_knee`.",
  "- Full-mode BIC fitting was attempted by default. Timed-out or failed grouped-t BIC fits are recorded as `NA` for `K_bic`, `S_star_bic`, and `ARI_bic`.",
  "- If `V09b` is too noisy with epsilon 0.1, the next planned adjustment is testing a larger epsilon."
)
cat(paste(report, collapse = "\n"), file = file.path(AR_CODEX_PATHS$results_comparison, "AR_Codex_V2_report.md"))

ar_codex_log_message("05_compare_all_methods.R completed V2 fixed-Sigma comparison and report.")
ar_codex_append_task_note(
  "V2 Final Comparison Complete",
  c(
    sprintf("- What changed? Generated V2 fixed-Sigma comparison and report in `%s` mode.", AR_CODEX_SETTINGS$run_mode),
    sprintf("- What was tested? Active methods `%s`; benchmark `%s`.", paste(AR_CODEX_ACTIVE_VARIANTS, collapse = ", "), AR_CODEX_BENCHMARK_METHOD),
    sprintf("- What passed? Report saved at `%s`.", file.path(AR_CODEX_PATHS$results_comparison, "AR_Codex_V2_report.md")),
    sprintf("- What failed? Inactive method leakage count: %s.", length(inactive_present)),
    "- What assumptions were made? Numeric V2 fixed-Sigma comparison uses active AR_Codex methods only."
  )
)
