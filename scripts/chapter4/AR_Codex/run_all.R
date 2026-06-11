# AR_Codex V2 layered runner.
#
# Long target-size runs must use the resumable stage scripts below. By default
# this file prints the stage order and stops before launching a blocking run.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "v2_load.R"))

stage_order <- c(
  "AR_CODEX_TIER=B source('scripts/chapter4/AR_Codex/scripts/10_layer1_fixed_sigma.R')",
  "AR_CODEX_TIER=B source('scripts/chapter4/AR_Codex/scripts/20_bic_diagnostic.R')",
  "AR_CODEX_TIER=B source('scripts/chapter4/AR_Codex/scripts/21_bic_make_queue.R')",
  "AR_CODEX_TIER=B AR_CODEX_SHARD_ID=1 AR_CODEX_SHARD_COUNT=1 source('scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R')",
  "AR_CODEX_TIER=B source('scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R')",
  "AR_CODEX_TIER=B source('scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R')",
  "AR_CODEX_TIER=B source('scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R')",
  "AR_CODEX_TIER=B source('scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R')",
  "Repeat the same stages with AR_CODEX_TIER=A after Tier B completes.",
  "After fixed-Sigma Tier A completes, run random-rho with AR_CODEX_DESIGN=random_rho and scripts/11,21,22,23,30,31,32."
)

cat("AR_Codex V2 uses resumable Layer 1, BIC queue, and nu/MAE queue stages.\n")
cat(paste(sprintf("- %s", stage_order), collapse = "\n"), "\n")

if (!identical(tolower(Sys.getenv("AR_CODEX_RUN_ALL_CONFIRM", unset = "false")), "true")) {
  stop("Refusing to launch a blocking run_all.R pipeline. Run the resumable stage scripts, or set AR_CODEX_RUN_ALL_CONFIRM=true.", call. = FALSE)
}

source(file.path(AR_CODEX_PATHS$root, "scripts", "10_layer1_fixed_sigma.R"))
source(file.path(AR_CODEX_PATHS$root, "scripts", "20_bic_diagnostic.R"))
source(file.path(AR_CODEX_PATHS$root, "scripts", "21_bic_make_queue.R"))
source(file.path(AR_CODEX_PATHS$root, "scripts", "22_bic_run_queue.R"))
source(file.path(AR_CODEX_PATHS$root, "scripts", "23_bic_merge_queue.R"))
source(file.path(AR_CODEX_PATHS$root, "scripts", "30_nu_make_queue.R"))
source(file.path(AR_CODEX_PATHS$root, "scripts", "31_nu_run_queue.R"))
source(file.path(AR_CODEX_PATHS$root, "scripts", "32_nu_merge_queue.R"))
