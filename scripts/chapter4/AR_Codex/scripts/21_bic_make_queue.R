# V2 BIC queue creation from Layer 1 candidate structures.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "v2_load.R"))

design <- Sys.getenv("AR_CODEX_DESIGN", unset = "fixed_sigma")
experiment <- ar_codex_v2_experiment_from_env(design)
if (identical(experiment, "uncertainty_v2_confirm")) {
  ar_codex_prepare_uncertainty_v2_confirmation_layer1()
}
queue <- ar_codex_create_bic_queue(experiment)

ar_codex_log_message(sprintf("21_bic_make_queue.R created %s BIC jobs for %s.", nrow(queue$jobs), experiment))
ar_codex_append_task_note(
  sprintf("V2 BIC Queue Created %s", experiment),
  c(
    sprintf("- What changed? Created BIC candidate map and unique job queue under `%s`.", queue$out_dir),
    sprintf("- What was tested? Candidate rows: %s; unique `(experiment, rep, S_vector)` jobs: %s.", nrow(queue$candidate_map), nrow(queue$jobs)),
    "- What passed? Queue creation completed without screening K values.",
    "- What failed? No queue creation failure.",
    "- What assumptions were made? Duplicate structures across methods/K are cached through the shared `cache_key`."
  )
)
