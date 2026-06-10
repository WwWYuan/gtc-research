# Utility helpers for the AR_Codex experiment.

ar_codex_source_config <- function() {
  source(file.path("scripts", "chapter4", "AR_Codex", "config", "experiment_config.R"))
}

ar_codex_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
}

ar_codex_log_message <- function(message, file = file.path("scripts", "chapter4", "AR_Codex", "logs", "run.log")) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  line <- sprintf("[%s] %s", ar_codex_timestamp(), message)
  cat(line, file = file, append = TRUE, sep = "\n")
  invisible(line)
}
