# V2 pre-production BIC optimizer diagnostic.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "v2_load.R"))

design <- Sys.getenv("AR_CODEX_DESIGN", unset = "fixed_sigma")
experiment <- ar_codex_v2_experiment_from_env(design)
status <- ar_codex_git_status_text()
ar_codex_append_task_note(
  sprintf("V2 BIC Diagnostic Start %s", experiment),
  c(
    "- Git status before diagnostic:",
    paste0("  ", gsub("\n", "\n  ", status)),
    "- Diagnostic strategies: current joint-MLE, groupwise warm-start joint-MLE, and warm-start limited-optimizer joint-MLE.",
    sprintf("- Timeout floor: `%s` seconds.", AR_CODEX_BIC_TIMEOUT_SEC)
  )
)

diag <- ar_codex_run_bic_diagnostic(experiment)
diag_summary <- ar_codex_summarise_bic_diagnostic(experiment)

ar_codex_log_message(sprintf("20_bic_diagnostic.R completed %s with %s new rows.", experiment, diag$processed))
ar_codex_append_task_note(
  sprintf("V2 BIC Diagnostic Complete %s", experiment),
  c(
    sprintf("- What changed? Wrote optimizer diagnostic rows to `%s`.", diag$diagnostic_path),
    "- What was tested? Compared default joint-MLE, warm-start joint-MLE, and warm-start limited optimizer on full candidate K values for the configured diagnostic methods.",
    sprintf("- What passed? New diagnostic rows processed: %s.", diag$processed),
    "- What failed? Check `status` and `error` columns in the diagnostic CSV for fit-level failures.",
    sprintf("- What assumptions were made? Production BIC strategy recommendation is `%s`; limited optimizer remains diagnostic-only unless explicitly chosen later.", diag_summary$recommendation)
  )
)
