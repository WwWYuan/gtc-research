# Shared loader for AR_Codex V2 layered scripts. Assumes execution from project root.

source(file.path("scripts", "chapter4", "AR_Codex", "R", "utils.R"))
ar_codex_source_config()
ar_codex_ensure_directories()
ar_codex_require_packages(c("nvmix", "mclust"))
ar_codex_source_project_functions()
source(file.path(AR_CODEX_PATHS$root, "R", "ar_counts.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_transforms.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_distances.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_clustering.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_evaluation.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_variants.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_combined_method.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_v2_layer1.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_bic_queue.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "ar_nu_queue.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "bootstrap_uncertainty_v2.R"))
source(file.path(AR_CODEX_PATHS$root, "R", "uncertainty_v2_confirmation_queue.R"))

ar_codex_v2_experiment_from_env <- function(design = Sys.getenv("AR_CODEX_DESIGN", unset = "fixed_sigma")) {
  explicit <- Sys.getenv("AR_CODEX_EXPERIMENT", unset = "")
  if (nzchar(explicit)) return(explicit)
  settings <- ar_codex_tier_settings()
  ar_codex_experiment_name(design, settings$tier)
}
