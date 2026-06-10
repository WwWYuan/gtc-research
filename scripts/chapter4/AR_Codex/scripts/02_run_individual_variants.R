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

ar_codex_write_variant_bundle <- function(bundle, prefix) {
  plot_data <- ar_codex_plot_method_suite(
    bundle$result_rows,
    bundle$raw,
    bundle$dist_long,
    AR_CODEX_PATHS$plots_individual,
    prefix
  )

  ar_codex_write_csv(bundle$result_rows, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_replicates.csv")))
  ar_codex_write_csv(bundle$summary_rows, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_summary.csv")))
  ar_codex_write_csv(bundle$dist_long, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_distance_separation.csv")))
  ar_codex_write_csv(plot_data$mean_distance_long, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_mean_distances_long.csv")))
  ar_codex_write_csv(plot_data$coclustering_long, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_coclustering_long.csv")))
  ar_codex_save_rds(bundle$raw, file.path(AR_CODEX_PATHS$results_individual, paste0(prefix, "_raw.rds")))
  invisible(bundle)
}

ar_codex_run_variant_set <- function(methods, prefix = NULL) {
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

  bundle <- list(
    registry = registry,
    result_rows = result_rows,
    summary_rows = summary_rows,
    dist_long = dist_long,
    raw = raw
  )
  if (!is.null(prefix)) ar_codex_write_variant_bundle(bundle, prefix)
  bundle
}

ar_codex_combine_variant_bundles <- function(core, active_only) {
  registry <- ar_codex_variant_registry()
  registry <- registry[registry$method %in% AR_CODEX_ACTIVE_VARIANTS, , drop = FALSE]
  result_rows <- rbind(core$result_rows, active_only$result_rows)
  result_rows$method <- factor(result_rows$method, levels = AR_CODEX_ACTIVE_VARIANTS)
  result_rows <- result_rows[order(result_rows$rep, result_rows$method), , drop = FALSE]
  result_rows$method <- as.character(result_rows$method)
  raw <- c(core$raw, active_only$raw)
  raw_methods <- vapply(raw, `[[`, character(1), "method")
  raw_reps <- unlist(lapply(raw, function(x) {
    row <- result_rows[result_rows$method == x$method, , drop = FALSE]
    row$rep[seq_len(nrow(row))][1]
  }))
  ord <- order(match(raw_methods, AR_CODEX_ACTIVE_VARIANTS), raw_reps)
  raw <- raw[ord]
  dist_long <- rbind(core$dist_long, active_only$dist_long)
  dist_long$method <- factor(dist_long$method, levels = AR_CODEX_ACTIVE_VARIANTS)
  dist_long <- dist_long[order(dist_long$rep, dist_long$method), , drop = FALSE]
  dist_long$method <- as.character(dist_long$method)
  summary_rows <- merge(ar_codex_summarise_results(result_rows), registry, by = "method", all.x = TRUE)
  summary_rows$method <- factor(summary_rows$method, levels = AR_CODEX_ACTIVE_VARIANTS)
  summary_rows <- summary_rows[order(summary_rows$method), , drop = FALSE]
  summary_rows$method <- as.character(summary_rows$method)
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
active_only_methods <- setdiff(AR_CODEX_ACTIVE_VARIANTS, AR_CODEX_CORE_VARIANTS)
active_only <- ar_codex_run_variant_set(active_only_methods, "v2_active_only_variants")
active <- ar_codex_combine_variant_bundles(core, active_only)
ar_codex_write_variant_bundle(active, "individual_variant")

ar_codex_log_message("02_run_individual_variants.R completed V2 core and active runs.")
ar_codex_append_task_note(
  "V2 Individual Variants Complete",
  c(
    sprintf("- What changed? Ran V2 core and active variants in `%s` mode.", AR_CODEX_SETTINGS$run_mode),
    sprintf("- What was tested? Core methods: `%s`.", paste(core$registry$method, collapse = ", ")),
    sprintf("- What was tested? Active-only methods after core reuse: `%s`.", paste(active_only$registry$method, collapse = ", ")),
    sprintf("- What was tested? Active methods: `%s`.", paste(active$registry$method, collapse = ", ")),
    sprintf("- What passed? Saved V2 CSV/RDS outputs under `%s` and plots under `%s`.", AR_CODEX_PATHS$results_individual, AR_CODEX_PATHS$plots_individual),
    sprintf("- What failed? Active failure rows: %s.", sum(active$result_rows$failure, na.rm = TRUE)),
    sprintf("- What assumptions were made? Inactive methods `%s` are excluded from V2 active summaries.", paste(AR_CODEX_INACTIVE_VARIANTS, collapse = ", "))
  )
)
