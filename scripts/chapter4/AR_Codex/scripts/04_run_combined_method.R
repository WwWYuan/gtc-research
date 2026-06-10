# Run the evidence-based combined AR method.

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
source(file.path(AR_CODEX_PATHS$root, "R", "ar_combined_method.R"))

status <- ar_codex_git_status_text()
evidence_path <- file.path(AR_CODEX_PATHS$results_individual, "individual_evidence_analysis.csv")
if (!file.exists(evidence_path)) stop("Missing individual evidence analysis: ", evidence_path, call. = FALSE)
evidence <- utils::read.csv(evidence_path, check.names = FALSE)

included <- c("V07 correlation-aware region choice", "V09 exchangeability score",
              "V05 multi-q reliability weighting")
excluded <- c("V08 latent score model: supported but separate clustering geometry",
              "V10 multi-region surface: slower and lower quick evidence than V07/V09",
              "V01/V02/V03/V04/V06 direct transforms: weaker quick evidence")
design_lines <- c(
  "# Combined Method Design",
  "",
  sprintf("Generated: %s", ar_codex_timestamp()),
  "",
  "Included components:",
  paste(sprintf("- %s", included), collapse = "\n"),
  "",
  "Excluded components:",
  paste(sprintf("- %s", excluded), collapse = "\n"),
  "",
  "C01 definition:",
  "- For each q in the configured grid, choose folded upper/lower counts for nonnegative Kendall-rho pairs and NW/SE counts for negative pairs.",
  "- Convert each pair/q count ratio to a standardized exchangeability score `1 - exp(-Z^2)`.",
  "- Aggregate q-level scores with inverse-variance weights and median-bootstrap the resulting distance matrix.",
  "",
  "Evidence basis:",
  paste(sprintf("- %s: delta ARI %.4f, separation %.4f",
                evidence$method, evidence$delta_ARI_vs_benchmark, evidence$separation_mean), collapse = "\n")
)
cat(paste(design_lines, collapse = "\n"), file = file.path(AR_CODEX_PATHS$results_combined, "combined_method_design.md"))

ar_codex_append_task_note(
  "Combined Method Stage Start",
  c(
    "- Git status before stage:",
    paste0("  ", gsub("\n", "\n  ", status)),
    "- Branch target: `ar-codex/combined-method`.",
    "- Included components: V07 region choice, V09 exchangeability score, V05 multi-q reliability weighting.",
    "- Excluded components: V08 latent score geometry, V10 slower profile, weaker direct transforms."
  )
)

rows <- list()
raw <- vector("list", AR_CODEX_SETTINGS$reps)
dist_parts <- list()
for (rep_id in seq_len(AR_CODEX_SETTINGS$reps)) {
  U <- ar_codex_generate_U(rep_id, AR_CODEX_SETTINGS, AR_CODEX_DOF_TRUE, AR_CODEX_SIGMA, AR_CODEX_SEED)
  res <- tryCatch(
    ar_codex_run_combined_on_U(
      U = U,
      true_labels = AR_CODEX_TRUE_LABELS,
      settings = AR_CODEX_SETTINGS,
      q_grid = AR_CODEX_Q_GRID,
      a = AR_CODEX_PSEUDOCOUNT,
      epsilon = AR_CODEX_EPSILON,
      run_bic = AR_CODEX_RUN_BIC
    ),
    error = function(e) ar_codex_failure_result("C01_combined", AR_CODEX_DIM, conditionMessage(e))
  )
  rows[[rep_id]] <- ar_codex_result_row(rep_id, res, AR_CODEX_SETTINGS)
  raw[[rep_id]] <- res
  dist_parts[[rep_id]] <- if (nrow(res$distance_long)) {
    data.frame(rep = rep_id, method = res$method, res$distance_long)
  } else {
    data.frame(rep = integer(), method = character(), pair_type = character(), distance = numeric())
  }
}

result_rows <- do.call(rbind, rows)
summary_rows <- ar_codex_summarise_results(result_rows)
dist_long <- do.call(rbind, dist_parts)
plot_data <- ar_codex_plot_method_suite(result_rows, raw, dist_long, AR_CODEX_PATHS$plots_combined, "combined")

ar_codex_write_csv(result_rows, file.path(AR_CODEX_PATHS$results_combined, "combined_replicates.csv"))
ar_codex_write_csv(summary_rows, file.path(AR_CODEX_PATHS$results_combined, "combined_summary.csv"))
ar_codex_write_csv(dist_long, file.path(AR_CODEX_PATHS$results_combined, "combined_distance_separation.csv"))
ar_codex_write_csv(plot_data$mean_distance_long, file.path(AR_CODEX_PATHS$results_combined, "combined_mean_distances_long.csv"))
ar_codex_write_csv(plot_data$coclustering_long, file.path(AR_CODEX_PATHS$results_combined, "combined_coclustering_long.csv"))
ar_codex_save_rds(raw, file.path(AR_CODEX_PATHS$results_combined, "combined_raw.rds"))

ar_codex_log_message("04_run_combined_method.R completed C01 combined run.")
ar_codex_append_task_note(
  "Combined Method Complete",
  c(
    sprintf("- What changed? Implemented and ran C01 combined method in `%s` mode.", AR_CODEX_SETTINGS$run_mode),
    "- What was tested? C01 uses correlation-aware regions, exchangeability scoring, multi-q inverse-variance weighting, and median bootstrap aggregation.",
    sprintf("- What passed? Saved combined CSV/RDS outputs under `%s` and plots under `%s`.", AR_CODEX_PATHS$results_combined, AR_CODEX_PATHS$plots_combined),
    sprintf("- What failed? Failure rows: %s.", sum(result_rows$failure, na.rm = TRUE)),
    "- What assumptions were made? V08 was not included because its latent-score geometry is a separate model rather than a pairwise-distance component."
  )
)
