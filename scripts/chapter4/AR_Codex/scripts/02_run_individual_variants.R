# Run V01-V10 standalone AR variants.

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

status <- ar_codex_git_status_text()
ar_codex_append_task_note(
  "Individual Variants Stage Start",
  c(
    "- Git status before stage:",
    paste0("  ", gsub("\n", "\n  ", status)),
    "- Branch target: `ar-codex/individual-variants`.",
    "- Plan: run V01-V10 with shared simulation settings and compare against saved benchmark summary."
  )
)

registry <- ar_codex_variant_registry()
rows <- list()
raw <- list()
dist_parts <- list()
counter <- 0L

for (rep_id in seq_len(AR_CODEX_SETTINGS$reps)) {
  U <- ar_codex_generate_U(rep_id, AR_CODEX_SETTINGS, AR_CODEX_DOF_TRUE, AR_CODEX_SIGMA, AR_CODEX_SEED)
  for (variant_id in registry$method) {
    counter <- counter + 1L
    res <- tryCatch(
      ar_codex_run_variant_on_U(
        variant_id = variant_id,
        U = U,
        true_labels = AR_CODEX_TRUE_LABELS,
        settings = AR_CODEX_SETTINGS,
        q_grid = AR_CODEX_Q_GRID,
        a = AR_CODEX_PSEUDOCOUNT,
        epsilon = AR_CODEX_EPSILON,
        run_aic = AR_CODEX_RUN_AIC
      ),
      error = function(e) ar_codex_failure_result(variant_id, AR_CODEX_DIM, conditionMessage(e))
    )
    rows[[counter]] <- ar_codex_result_row(rep_id, res, AR_CODEX_SETTINGS)
    raw[[counter]] <- res
    if (nrow(res$distance_long)) {
      dist_parts[[counter]] <- data.frame(rep = rep_id, method = res$method, res$distance_long)
    } else {
      dist_parts[[counter]] <- data.frame(
        rep = integer(),
        method = character(),
        pair_type = character(),
        distance = numeric()
      )
    }
  }
}

result_rows <- do.call(rbind, rows)
summary_rows <- merge(ar_codex_summarise_results(result_rows), registry, by = "method", all.x = TRUE)
dist_long <- do.call(rbind, dist_parts)
plot_data <- ar_codex_plot_method_suite(result_rows, raw, dist_long, AR_CODEX_PATHS$plots_individual, "individual_variants")

ar_codex_write_csv(result_rows, file.path(AR_CODEX_PATHS$results_individual, "individual_variant_replicates.csv"))
ar_codex_write_csv(summary_rows, file.path(AR_CODEX_PATHS$results_individual, "individual_variant_summary.csv"))
ar_codex_write_csv(dist_long, file.path(AR_CODEX_PATHS$results_individual, "individual_variant_distance_separation.csv"))
ar_codex_write_csv(plot_data$mean_distance_long, file.path(AR_CODEX_PATHS$results_individual, "individual_variant_mean_distances_long.csv"))
ar_codex_write_csv(plot_data$coclustering_long, file.path(AR_CODEX_PATHS$results_individual, "individual_variant_coclustering_long.csv"))
ar_codex_save_rds(raw, file.path(AR_CODEX_PATHS$results_individual, "individual_variant_raw.rds"))

ar_codex_log_message("02_run_individual_variants.R completed V01-V10 run.")
ar_codex_append_task_note(
  "Individual Variants Complete",
  c(
    sprintf("- What changed? Implemented and ran V01-V10 in `%s` mode.", AR_CODEX_SETTINGS$run_mode),
    "- What was tested? All variants used shared simulated samples, bootstrap-median distances, complete linkage, and Knee-WCSS K-selection.",
    sprintf("- What passed? Saved individual CSV/RDS outputs under `%s` and plots under `%s`.", AR_CODEX_PATHS$results_individual, AR_CODEX_PATHS$plots_individual),
    sprintf("- What failed? Failure rows: %s.", sum(result_rows$failure, na.rm = TRUE)),
    "- What assumptions were made? Positive equicorrelation means V07 usually falls back to folded upper/lower regions rather than NW/SE."
  )
)
