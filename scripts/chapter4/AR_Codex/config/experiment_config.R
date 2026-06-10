# Shared configuration for the AR_Codex experiment.
# Run mode can be overridden with AR_CODEX_RUN_MODE=quick for smoke tests.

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
AR_CODEX_RUN_MODE <- Sys.getenv("AR_CODEX_RUN_MODE", unset = "full")
AR_CODEX_QUICK_TEST <- identical(tolower(AR_CODEX_RUN_MODE), "quick")

AR_CODEX_VARIANTS <- sprintf("V%02d", 1:10)

AR_CODEX_Q_GRID <- c(0.5, 0.6, 0.7, 0.8, 0.85, 0.9)
AR_CODEX_PSEUDOCOUNT <- 0.5
AR_CODEX_EPSILON <- 1e-8
AR_CODEX_RUN_AIC <- FALSE

AR_CODEX_DOF_TRUE <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)
AR_CODEX_TRUE_LABELS <- as.integer(factor(AR_CODEX_DOF_TRUE, levels = unique(AR_CODEX_DOF_TRUE)))
AR_CODEX_DIM <- length(AR_CODEX_DOF_TRUE)
AR_CODEX_SIGMA <- matrix(0.70, nrow = AR_CODEX_DIM, ncol = AR_CODEX_DIM)
diag(AR_CODEX_SIGMA) <- 1

AR_CODEX_SETTINGS <- if (AR_CODEX_QUICK_TEST) {
  list(
    run_mode = "quick",
    n = 80L,
    reps = 2L,
    B = 4L,
    q = 0.5,
    K_range = 2:6,
    benchmark_nm = "D1",
    linkage = "complete"
  )
} else {
  list(
    run_mode = "full",
    n = 250L,
    reps = 5L,
    B = 15L,
    q = 0.5,
    K_range = 2:7,
    benchmark_nm = "D1",
    linkage = "complete"
  )
}

ar_codex_ensure_directories <- function(paths = AR_CODEX_PATHS) {
  invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))
}
