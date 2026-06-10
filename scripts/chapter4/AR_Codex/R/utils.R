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

ar_codex_source_project_functions <- function() {
  source(file.path("Script", "chapter4", "AR method pipline script.R"))
  source(file.path("Script", "Functions", "Cluster_Evaluation_Metrics.R"))
  invisible(TRUE)
}

ar_codex_require_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing required R package(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

ar_codex_write_csv <- function(x, path, row.names = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = row.names)
  invisible(path)
}

ar_codex_save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(x, path)
  invisible(path)
}

ar_codex_save_plot <- function(plot, path_base, width = 8, height = 5) {
  dir.create(dirname(path_base), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(paste0(path_base, ".png"), plot = plot, width = width, height = height, dpi = 150)
  ggplot2::ggsave(paste0(path_base, ".pdf"), plot = plot, width = width, height = height)
  invisible(path_base)
}

ar_codex_git_status_text <- function() {
  paste(system2("git", c("status", "--short", "--branch"), stdout = TRUE, stderr = TRUE), collapse = "\n")
}

ar_codex_append_task_note <- function(title, lines) {
  path <- file.path("scripts", "chapter4", "AR_Codex", "task.md")
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  note <- c("", sprintf("### %s %s", stamp, title), "", lines, "")
  cat(paste(note, collapse = "\n"), file = path, append = TRUE)
  invisible(path)
}

ar_codex_matrix_to_long <- function(M, method) {
  data.frame(
    method = method,
    row = rep(seq_len(nrow(M)), times = ncol(M)),
    col = rep(seq_len(ncol(M)), each = nrow(M)),
    value = as.vector(M)
  )
}
