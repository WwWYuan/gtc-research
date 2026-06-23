# Method 3 uncertainty experiment v2.

source(file.path("scripts", "chapter4", "AR_Codex", "config", "experiment_config.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "utils.R"))
ar_codex_require_packages(c("nvmix", "ggplot2", "mclust"))
ar_codex_ensure_directories()
ar_codex_source_project_functions()
source(file.path(AR_CODEX_PATHS$root, "R", "ar_counts.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_transforms.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_clustering.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_v2_layer1.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "bootstrap_uncertainty_v2.R"))

settings <- ar_codex_unc_v2_settings()
dirs <- ar_codex_unc_v2_dirs(settings$mode)
force <- identical(tolower(Sys.getenv("AR_CODEX_UNC_V2_FORCE", unset = "false")), "true")
phase <- tolower(Sys.getenv("AR_CODEX_UNC_V2_PHASE", unset = "all"))
if (!phase %in% c("all", "layer0", "compute", "analyze")) {
  stop("Unknown AR_CODEX_UNC_V2_PHASE: ", phase, call. = FALSE)
}

layer0 <- NULL
manifest <- NULL
analysis <- NULL
if (phase %in% c("all", "layer0")) {
  layer0 <- ar_codex_unc_v2_run_layer0(settings, dirs)
}
if (phase %in% c("all", "compute")) {
  manifest <- ar_codex_unc_v2_compute(settings, dirs, force = force)
} else if (file.exists(file.path(dirs$results, "manifest.csv"))) {
  manifest <- utils::read.csv(file.path(dirs$results, "manifest.csv"), stringsAsFactors = FALSE)
}
if (phase %in% c("all", "analyze")) {
  analysis <- ar_codex_unc_v2_analyze(settings, dirs)
} else {
  message("Bootstrap uncertainty v2 phase complete: ", phase, " -> ", dirs$results)
  quit(save = "no", status = 0)
}

validation <- analysis$validation
all_pass <- all(validation$dim_ok) &&
  all(validation$finite_ok) &&
  all(validation$same_index_ok) &&
  all(validation$stored_row_index_ok) &&
  all(validation$bootstrap_cluster_ok) &&
  all(validation$no_bic_or_nu)

if (!all_pass) {
  stop("Bootstrap uncertainty v2 validation failed; inspect validation_checks.csv.", call. = FALSE)
}

ar_codex_save_rds(
  list(settings = settings, layer0 = layer0, manifest = manifest, analysis = analysis),
  file.path(dirs$results, "bootstrap_uncertainty_v2_analysis.rds")
)

ar_codex_log_message(sprintf(
  "51_bootstrap_uncertainty_v2.R completed mode=%s primary_n=%d sample_sizes=%s B=%d reps=%d",
  settings$mode, settings$primary_n, paste(settings$sample_sizes, collapse = ","), settings$B, settings$reps
))

message("Bootstrap uncertainty v2 complete: ", dirs$results)
