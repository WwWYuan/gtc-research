# V2 nu/MAE queue merge.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "v2_load.R"))

design <- Sys.getenv("AR_CODEX_DESIGN", unset = "fixed_sigma")
experiment <- ar_codex_v2_experiment_from_env(design)
strategy <- Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default")
merged <- ar_codex_merge_nu_queue(experiment, strategy = strategy)

ar_codex_log_message(sprintf("32_nu_merge_queue.R merged %s nu/MAE rows for %s.", nrow(merged$results), experiment))
ar_codex_append_task_note(
  sprintf("V2 Nu Queue Merged %s", experiment),
  c(
    sprintf("- What changed? Merged selected-structure nu_hat and MAE outputs for `%s`.", experiment),
    sprintf("- What was tested? MAE rows: %s; variable-error rows: %s.", nrow(merged$results), nrow(merged$variable_errors)),
    sprintf("- What passed? Outputs saved under `%s`.", ar_codex_nu_experiment_dir(experiment)),
    sprintf("- What failed? Rows without successful nu estimates: %s.", sum(merged$results$status != "success", na.rm = TRUE)),
    "- What assumptions were made? When available, Layer 3 may reuse successful BIC cache fits for the identical stored U and S_vector; this is recorded in `fit_source`."
  )
)
