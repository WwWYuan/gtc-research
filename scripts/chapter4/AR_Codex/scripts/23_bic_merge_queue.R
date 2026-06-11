# V2 BIC queue merge and selected-structure writeback.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "v2_load.R"))

design <- Sys.getenv("AR_CODEX_DESIGN", unset = "fixed_sigma")
experiment <- ar_codex_v2_experiment_from_env(design)
strategy <- Sys.getenv("AR_CODEX_BIC_STRATEGY", unset = "warm_joint_default")
merged <- ar_codex_merge_bic_queue(experiment, strategy = strategy)

ar_codex_log_message(sprintf("23_bic_merge_queue.R merged %s BIC rows for %s.", nrow(merged$candidate_bic), experiment))
ar_codex_append_task_note(
  sprintf("V2 BIC Queue Merged %s", experiment),
  c(
    sprintf("- What changed? Merged BIC cache/shards and wrote selected BIC structures for `%s`.", experiment),
    sprintf("- What was tested? Candidate BIC rows: %s; selected rows: %s.", nrow(merged$candidate_bic), nrow(merged$selected)),
    sprintf("- What passed? Outputs saved under `%s` and Layer 1 `layer1_replicates_with_bic.csv` was updated.", ar_codex_bic_experiment_dir(experiment)),
    sprintf("- What failed? Rows without successful BIC selection: %s.", sum(merged$selected$bic_status != "success", na.rm = TRUE)),
    sprintf("- What assumptions were made? BIC production strategy is `%s` with `fitgStudentcopula(scale = NULL)`.", strategy)
  )
)
