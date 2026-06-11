# Complementary AR_Codex bootstrap-uncertainty experiment.

source(file.path("scripts", "chapter4", "AR_Codex", "config", "experiment_config.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "utils.R"))
ar_codex_require_packages(c("nvmix", "ggplot2", "mclust"))
ar_codex_ensure_directories()
ar_codex_source_project_functions()
source(file.path(AR_CODEX_PATHS$root, "R", "ar_counts.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_transforms.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_clustering.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_v2_layer1.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "bootstrap_uncertainty.R"))

settings <- ar_codex_boot_settings()
dirs <- ar_codex_boot_uncertainty_dirs(settings$mode)
force <- identical(tolower(Sys.getenv("AR_CODEX_BOOT_FORCE", unset = "false")), "true")

ar_codex_append_task_note(
  sprintf("Bootstrap Uncertainty %s Run Start", settings$mode),
  c(
    "- What changed? Started the separate bootstrap-uncertainty runner.",
    sprintf("- What was tested? Pending run with `N = %d`, `B = %d`, `reps = %d`, variants `%s`.", settings$n, settings$B, settings$reps, paste(settings$variants, collapse = ",")),
    sprintf("- Sigma scenarios: `%s`.", paste(settings$sigma_names, collapse = "`, `")),
    sprintf("- Nu gaps: `%s`.", paste(settings$gap_names, collapse = "`, `")),
    "- What passed? Source loading and configuration completed.",
    "- What failed? Nothing yet.",
    "- What assumptions were made? BIC and nu re-estimation are intentionally not part of this complementary experiment.",
    sprintf("- What should be checked next? Raw files and summaries under `%s`.", dirs$results)
  )
)

manifest <- ar_codex_run_boot_uncertainty_compute(settings, dirs, force = force)
analysis <- ar_codex_analyze_boot_uncertainty(settings, dirs)

validation <- analysis$validation
all_pass <- all(validation$dim_ok) &&
  all(validation$finite_ok) &&
  all(validation$same_index_ok) &&
  all(validation$bootstrap_cluster_ok)

if (!all_pass) {
  stop("Bootstrap uncertainty validation failed; inspect validation_checks.csv.", call. = FALSE)
}

ar_codex_save_rds(
  list(settings = settings, manifest = manifest, analysis = analysis),
  file.path(dirs$results, "bootstrap_uncertainty_analysis.rds")
)

ar_codex_append_task_note(
  sprintf("Bootstrap Uncertainty %s Run Complete", settings$mode),
  c(
    sprintf("- What changed? Completed compute and analysis for `%s` mode.", settings$mode),
    sprintf("- What was tested? `N = %d`, `B = %d`, `reps = %d`, `%d` raw scenario/gap/rep files.", settings$n, settings$B, settings$reps, nrow(manifest)),
    "- What passed? D-array dimensions, finite distance summaries, shared bootstrap-index dimensions, and bootstrap-specific true-K clustering all passed validation.",
    "- What failed? No validation failures.",
    "- What assumptions were made? Variant beat probabilities rank methods by matched-bootstrap between-minus-within distance separation.",
    sprintf("- What should be checked next? Review CSV/RDS summaries in `%s` and plots in `%s`.", dirs$results, dirs$plots)
  )
)

ar_codex_log_message(sprintf(
  "50_bootstrap_uncertainty.R completed mode=%s N=%d B=%d reps=%d",
  settings$mode, settings$n, settings$B, settings$reps
))

message("Bootstrap uncertainty complete: ", dirs$results)
