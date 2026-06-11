# V2 nu/MAE queue creation from selected structures.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "v2_load.R"))

design <- Sys.getenv("AR_CODEX_DESIGN", unset = "fixed_sigma")
experiment <- ar_codex_v2_experiment_from_env(design)
strategy <- Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default")
queue <- ar_codex_create_nu_queue(experiment, strategy = strategy)

ar_codex_log_message(sprintf("30_nu_make_queue.R created %s nu jobs for %s.", nrow(queue$jobs), experiment))
ar_codex_append_task_note(
  sprintf("V2 Nu Queue Created %s", experiment),
  c(
    sprintf("- What changed? Created selected-structure nu/MAE queue under `%s`.", ar_codex_nu_experiment_dir(experiment)),
    sprintf("- What was tested? Selection-map rows: %s; unique `(experiment, rep, S_vector)` jobs: %s.", nrow(queue$selection_map), nrow(queue$jobs)),
    "- What passed? Queue creation included available `S_star_knee` and `S_star_bic` structures.",
    "- What failed? No queue creation failure.",
    "- What assumptions were made? Missing BIC selections are skipped until BIC merge provides `S_star_bic`."
  )
)
