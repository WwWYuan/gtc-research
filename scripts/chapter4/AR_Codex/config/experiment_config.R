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
  results_random_rho = file.path(AR_CODEX_ROOT, "results", "random_rho"),
  results_layer1 = file.path(AR_CODEX_ROOT, "results", "layer1"),
  results_bic_queue = file.path(AR_CODEX_ROOT, "results", "bic_queue"),
  results_nu_queue = file.path(AR_CODEX_ROOT, "results", "nu_queue"),
  plots_benchmark = file.path(AR_CODEX_ROOT, "plots", "benchmark"),
  plots_individual = file.path(AR_CODEX_ROOT, "plots", "individual_variants"),
  plots_combined = file.path(AR_CODEX_ROOT, "plots", "combined"),
  plots_comparison = file.path(AR_CODEX_ROOT, "plots", "comparison"),
  plots_random_rho = file.path(AR_CODEX_ROOT, "plots", "random_rho")
)

AR_CODEX_SEED <- 20260610L
AR_CODEX_RUN_MODE <- Sys.getenv("AR_CODEX_RUN_MODE", unset = "full")
AR_CODEX_QUICK_TEST <- identical(tolower(AR_CODEX_RUN_MODE), "quick")

AR_CODEX_CORE_VARIANTS <- c("V01", "V02", "V03", "V04")
AR_CODEX_ACTIVE_VARIANTS <- c("V01", "V02", "V03", "V04", "V05", "V07", "V09a", "V09b")
AR_CODEX_INACTIVE_VARIANTS <- c("V06", "V08", "V10")
AR_CODEX_RANDOM_RHO_METHODS <- c("V05", "V07", "C02_V05_V07")
AR_CODEX_VARIANTS <- AR_CODEX_ACTIVE_VARIANTS
AR_CODEX_BENCHMARK_METHOD <- "V02"

AR_CODEX_Q_GRID <- c(0.5, 0.6, 0.7, 0.8, 0.85, 0.9)
AR_CODEX_PSEUDOCOUNT <- 0.5
AR_CODEX_EPSILON <- 1e-8
AR_CODEX_V09B_EPSILON <- 0.1
AR_CODEX_RUN_BIC_ENV <- Sys.getenv("AR_CODEX_RUN_BIC", unset = NA_character_)
AR_CODEX_RUN_BIC <- if (is.na(AR_CODEX_RUN_BIC_ENV)) {
  !AR_CODEX_QUICK_TEST
} else {
  identical(tolower(AR_CODEX_RUN_BIC_ENV), "true")
}
AR_CODEX_BIC_TIMEOUT_SEC <- as.numeric(Sys.getenv(
  "AR_CODEX_BIC_TIMEOUT_SEC",
  unset = "300"
))
if (!is.finite(AR_CODEX_BIC_TIMEOUT_SEC) || AR_CODEX_BIC_TIMEOUT_SEC <= 0) {
  AR_CODEX_BIC_TIMEOUT_SEC <- Inf
}
if (is.finite(AR_CODEX_BIC_TIMEOUT_SEC) && AR_CODEX_BIC_TIMEOUT_SEC < 300) {
  warning("AR_CODEX_BIC_TIMEOUT_SEC is below 300; using 300 seconds per SPEC.md.", call. = FALSE)
  AR_CODEX_BIC_TIMEOUT_SEC <- 300
}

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
    n = 1000L,
    reps = 20L,
    B = 100L,
    q = 0.5,
    K_range = 2:7,
    benchmark_nm = "D1",
    linkage = "complete"
  )
}

AR_CODEX_RANDOM_RHO_SETTINGS <- AR_CODEX_SETTINGS

ar_codex_tier_settings <- function(tier = Sys.getenv(
  "AR_CODEX_TIER",
  unset = if (AR_CODEX_QUICK_TEST) "quick" else "B"
)) {
  tier_key <- toupper(tier)
  if (tier_key %in% c("QUICK", "Q")) {
    return(list(
      tier = "quick",
      run_mode = "quick",
      n = 80L,
      reps = 2L,
      B = 4L,
      q = 0.5,
      K_range = 2:6,
      benchmark_nm = "D1",
      linkage = "complete"
    ))
  }
  if (tier_key %in% c("B", "TIER_B", "TIERB")) {
    return(list(
      tier = "B",
      run_mode = "tier_b",
      n = 1000L,
      reps = 5L,
      B = 100L,
      q = 0.5,
      K_range = 2:7,
      benchmark_nm = "D1",
      linkage = "complete"
    ))
  }
  if (tier_key %in% c("A", "TIER_A", "TIERA")) {
    return(list(
      tier = "A",
      run_mode = "tier_a",
      n = 1000L,
      reps = 20L,
      B = 100L,
      q = 0.5,
      K_range = 2:7,
      benchmark_nm = "D1",
      linkage = "complete"
    ))
  }
  stop("Unknown AR_CODEX_TIER: ", tier, call. = FALSE)
}

ar_codex_parse_csv_env <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) return(default)
  trimws(strsplit(value, ",", fixed = TRUE)[[1]])
}

ar_codex_ensure_directories <- function(paths = AR_CODEX_PATHS) {
  invisible(lapply(paths, dir.create, recursive = TRUE, showWarnings = FALSE))
}
