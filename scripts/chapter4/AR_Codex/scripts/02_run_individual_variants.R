# Run V2 standalone AR variants.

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

ar_codex_run_variant_set <- function(methods, prefix) {
  registry <- ar_codex_variant_registry()
  registry <- registry[registry$method %in% methods, , drop = FALSE]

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
          run_bic = AR_CODEX_RUN_BIC,
          v09b_threshold = AR_CODEX_V09B_EPSILON
        ),
        error = function(e) {
          out <- ar_codex_failure_result(variant_id, AR_CODEX_DIM, conditionMessage(e))
          out$S_true <- AR_CODEX_TRUE_LABELS
          out
        }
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
  plot_data <- ar_codex_plot_method_suite(result_rows, raw, dist_long, AR_CODEX_PATHS$plots_individual, prefix)

  ar_codex_write_csv(result_rows, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_replicates.csv")))
  ar_codex_write_csv(summary_rows, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_summary.csv")))
  ar_codex_write_csv(dist_long, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_distance_separation.csv")))
  ar_codex_write_csv(plot_data$mean_distance_long, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_mean_distances_long.csv")))
  ar_codex_write_csv(plot_data$coclustering_long, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_coclustering_long.csv")))
  ar_codex_save_rds(raw, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_raw.rds")))

  list(
    registry = registry,
    result_rows = result_rows,
    summary_rows = summary_rows,
    dist_long = dist_long,
    raw = raw
  )
}

status <- ar_codex_git_status_text()
ar_codex_append_task_note(
  "V2 Individual Variants Stage Start",
  c(
    "- Git status before stage:",
    paste0("  ", gsub("\n", "\n  ", status)),
    "- Branch target: `ar-codex/v2-core-variants`.",
    sprintf("- Plan: run core methods `%s` first, then active methods `%s`.",
            paste(AR_CODEX_CORE_VARIANTS, collapse = ", "),
            paste(AR_CODEX_ACTIVE_VARIANTS, collapse = ", "))
  )
)

core <- ar_codex_run_variant_set(AR_CODEX_CORE_VARIANTS, "v2_core_variants")
active <- ar_codex_run_variant_set(AR_CODEX_ACTIVE_VARIANTS, "individual_variant")

ar_codex_log_message("02_run_individual_variants.R completed V2 core and active runs.")
ar_codex_append_task_note(
  "V2 Individual Variants Complete",
  c(
    sprintf("- What changed? Ran V2 core and active variants in `%s` mode.", AR_CODEX_SETTINGS$run_mode),
    sprintf("- What was tested? Core methods: `%s`.", paste(core$registry$method, collapse = ", ")),
    sprintf("- What was tested? Active methods: `%s`.", paste(active$registry$method, collapse = ", ")),
    sprintf("- What passed? Saved V2 CSV/RDS outputs under `%s` and plots under `%s`.", AR_CODEX_PATHS$results_individual, AR_CODEX_PATHS$plots_individual),
    sprintf("- What failed? Active failure rows: %s.", sum(active$result_rows$failure, na.rm = TRUE)),
    sprintf("- What assumptions were made? Inactive methods `%s` are excluded from V2 active summaries.", paste(AR_CODEX_INACTIVE_VARIANTS, collapse = ", "))
  )
)
