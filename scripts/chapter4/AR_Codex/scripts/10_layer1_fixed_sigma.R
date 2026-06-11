# V2 Layer 1 fixed-Sigma artifact generation.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "v2_load.R"))

settings <- ar_codex_tier_settings()
methods <- ar_codex_layer1_default_methods("fixed_sigma")
status <- ar_codex_git_status_text()
ar_codex_append_task_note(
  sprintf("V2 Layer 1 Fixed-Sigma Start Tier %s", settings$tier),
  c(
    "- Git status before stage:",
    paste0("  ", gsub("\n", "\n  ", status)),
    sprintf("- Experiment: `%s`.", ar_codex_experiment_name("fixed_sigma", settings$tier)),
    sprintf("- Settings: n = %s, B = %s, reps = %s, K_range = `%s`.", settings$n, settings$B, settings$reps, paste(settings$K_range, collapse = ",")),
    sprintf("- Methods: `%s`.", paste(methods, collapse = ", "))
  )
)

layer1 <- ar_codex_layer1_run("fixed_sigma", tier = settings$tier, methods = methods)

ar_codex_log_message(sprintf("10_layer1_fixed_sigma.R completed %s.", layer1$experiment))
ar_codex_append_task_note(
  sprintf("V2 Layer 1 Fixed-Sigma Complete Tier %s", settings$tier),
  c(
    sprintf("- What changed? Stored exact fixed-Sigma U data, AR distances, hclust state, WCSS/Knee outputs, S_oracle, S_star_knee, and full K_range candidate structures for `%s`.", layer1$experiment),
    sprintf("- What was tested? Methods `%s` with n = %s, B = %s, reps = %s.", paste(layer1$methods, collapse = ", "), layer1$settings$n, layer1$settings$B, layer1$settings$reps),
    sprintf("- What passed? Layer 1 artifacts saved under `%s`.", ar_codex_layer1_dir(layer1$experiment)),
    sprintf("- What failed? Failure rows: %s.", sum(layer1$result_rows$failure, na.rm = TRUE)),
    "- What assumptions were made? BIC remains decoupled and is not computed in Layer 1."
  )
)
