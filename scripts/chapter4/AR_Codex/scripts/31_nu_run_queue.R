# V2 nu/MAE shard worker. This script writes only shard/cache files.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "v2_load.R"))

design <- Sys.getenv("AR_CODEX_DESIGN", unset = "fixed_sigma")
experiment <- ar_codex_v2_experiment_from_env(design)
res <- ar_codex_run_nu_queue(experiment)

ar_codex_log_message(sprintf(
  "31_nu_run_queue.R processed %s jobs for %s into %s.",
  res$processed,
  experiment,
  res$shard_file
))
