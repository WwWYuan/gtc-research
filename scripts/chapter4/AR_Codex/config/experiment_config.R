# Shared configuration for the AR_Codex experiment.
# Values are placeholders until the existing benchmark settings are inspected.

AR_CODEX_ROOT <- file.path("scripts", "chapter4", "AR_Codex")

AR_CODEX_PATHS <- list(
  root = AR_CODEX_ROOT,
  logs = file.path(AR_CODEX_ROOT, "logs"),
  results_benchmark = file.path(AR_CODEX_ROOT, "results", "benchmark"),
  results_individual = file.path(AR_CODEX_ROOT, "results", "individual_variants"),
  results_combined = file.path(AR_CODEX_ROOT, "results", "combined"),
  results_comparison = file.path(AR_CODEX_ROOT, "results", "comparison"),
  plots_benchmark = file.path(AR_CODEX_ROOT, "plots", "benchmark"),
  plots_individual = file.path(AR_CODEX_ROOT, "plots", "individual_variants"),
  plots_combined = file.path(AR_CODEX_ROOT, "plots", "combined"),
  plots_comparison = file.path(AR_CODEX_ROOT, "plots", "comparison")
)

AR_CODEX_SEED <- 20260610L
AR_CODEX_QUICK_TEST <- TRUE

AR_CODEX_VARIANTS <- sprintf("V%02d", 1:10)

AR_CODEX_Q_GRID <- c(0.5, 0.6, 0.7, 0.8, 0.85, 0.9)
AR_CODEX_PSEUDOCOUNT <- 0.5
AR_CODEX_EPSILON <- 1e-8

ar_codex_ensure_directories <- function(paths = AR_CODEX_PATHS) {
  invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))
}
