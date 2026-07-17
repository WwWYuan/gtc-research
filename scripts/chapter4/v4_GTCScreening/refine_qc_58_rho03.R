#!/usr/bin/env Rscript
# Targeted pseudo-true numerical QC refinement for O1 family 3 only:
# (nu1, nu2) = (5, 8), rho = 0.3, pseudo_seed_id = 5.
#
# This runner never reads or writes the O1 grid family/chunk outputs. Production:
#   GTC_ORACLE_QC_CORES=4 Rscript scripts/chapter4/v4_GTCScreening/refine_qc_58_rho03.R production
# Smoke (small L_KL, two workers, five profile points):
#   GTC_ORACLE_QC_CORES=2 Rscript scripts/chapter4/v4_GTCScreening/refine_qc_58_rho03.R smoke

suppressPackageStartupMessages({
  library(nvmix)
  library(Matrix)
  library(parallel)
})

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) {
    cur <- dirname(cur)
  }
  cur
}

root <- find_root(getwd())
if (!file.exists(file.path(root, "THESIS_STATE.md"))) {
  stop("Cannot locate project root containing THESIS_STATE.md", call. = FALSE)
}
setwd(root)

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[[1]] else "smoke"
if (!mode %in% c("smoke", "production")) {
  stop("Mode must be 'smoke' or 'production'.", call. = FALSE)
}

BASE <- 20260712L
pseudo_seed_id <- 5L
d <- 6L
S0 <- c(1L, 1L, 1L, 2L, 2L, 2L)
nu_true <- c(5, 8)
rho <- 0.3
strict_threshold <- 0.10
tolerances <- c(0.0005, 0.00025)
L_KL <- if (mode == "production") 50000L else 40L
n_seeds <- if (mode == "production") 6L else 2L
profile_points <- if (mode == "production") 21L else 5L
default_cores <- if (mode == "production") 4L else 2L
cores <- suppressWarnings(as.integer(Sys.getenv("GTC_ORACLE_QC_CORES", default_cores)))
if (is.na(cores) || cores < 1L) stop("GTC_ORACLE_QC_CORES must be a positive integer.", call. = FALSE)
if (mode == "production" && cores != 4L) {
  stop("Production requires exactly GTC_ORACLE_QC_CORES=4.", call. = FALSE)
}
cores <- min(cores, n_seeds)

output_root <- file.path(
  "scripts", "chapter4", "v4_GTCScreening", "results",
  "oracle_qc_refine_58_rho03"
)
run_root <- file.path(output_root, mode)
checkpoint_root <- file.path(run_root, "checkpoints")
raw_root <- file.path(run_root, "raw_profiles")
summary_root <- file.path(run_root, "summaries")
dir.create(checkpoint_root, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_root, recursive = TRUE, showWarnings = FALSE)
dir.create(summary_root, recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(run_root, "run.log")

log_msg <- function(...) {
  msg <- sprintf(...)
  line <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)
  cat(line, "\n")
  cat(line, "\n", file = log_path, append = TRUE)
}

atomic_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".csv")
  on.exit(unlink(tmp), add = TRUE)
  utils::write.csv(x, tmp, row.names = FALSE)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}

atomic_save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".rds")
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}

seed_of <- function(stream) {
  as.integer(BASE + pseudo_seed_id * 100000000L + stream * 100000L)
}

# The first two pairs reproduce the original two-seed stream definition
# (10/11 and 12/13); four additional independent pairs extend it to six seeds.
density_seed_table <- data.frame(
  seed_id = seq_len(n_seeds),
  gtc_stream = seq.int(10L, by = 2L, length.out = n_seeds),
  null_stream = seq.int(11L, by = 2L, length.out = n_seeds)
)
density_seed_table$gtc_seed <- vapply(density_seed_table$gtc_stream, seed_of, integer(1))
density_seed_table$null_seed <- vapply(density_seed_table$null_stream, seed_of, integer(1))

make_equicorr <- function(rho) {
  x <- matrix(rho, d, d)
  diag(x) <- 1
  x
}

nearest_corr <- function(x) {
  x <- (x + t(x)) / 2
  diag(x) <- 1
  as.matrix(Matrix::nearPD(x, corr = TRUE, keepDiag = TRUE)$mat)
}

tau_scale <- function(U) {
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  nearest_corr(sin(pi * tau / 2))
}

tolerance_tag <- function(x) sub("^0\\.", "tol_", format(x, scientific = FALSE, trim = TRUE))

density_control <- function(tolerance) {
  list(method = "sobol", dnvmix.reltol = tolerance, dnvmix.doAdapt = TRUE)
}

log_dens <- function(U, grouping, df, Sigma, density_seed, tolerance) {
  set.seed(density_seed)
  ans <- nvmix::dgStudentcopula(
    U,
    groupings = grouping,
    df = df,
    scale = Sigma,
    control = density_control(tolerance),
    verbose = FALSE,
    log = TRUE
  )
  if (length(ans) != nrow(U) || any(!is.finite(ans))) {
    stop("Non-finite or incomplete copula log density.", call. = FALSE)
  }
  ans
}

valid_rds_vector <- function(path, comparison, tolerance, seed_id, field) {
  if (!file.exists(path)) return(FALSE)
  x <- tryCatch(readRDS(path), error = function(e) NULL)
  is.list(x) && identical(x$comparison, comparison) &&
    isTRUE(all.equal(x$tolerance, tolerance, tolerance = 0)) &&
    identical(x$seed_id, as.integer(seed_id)) &&
    is.numeric(x[[field]]) && length(x[[field]]) == L_KL && all(is.finite(x[[field]]))
}

valid_seed_fit <- function(path, comparison, tolerance, seed_id) {
  if (!file.exists(path)) return(FALSE)
  x <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
  required <- c("comparison", "tolerance", "seed_id", "gtc_seed", "null_seed",
                "nu_hat", "min_objective", "runtime_sec")
  !is.null(x) && identical(names(x), required) && nrow(x) == 1L &&
    identical(x$comparison, comparison) &&
    isTRUE(all.equal(x$tolerance, tolerance, tolerance = 1e-15)) &&
    identical(as.integer(x$seed_id), as.integer(seed_id)) &&
    all(is.finite(unlist(x[c("nu_hat", "min_objective", "runtime_sec")], use.names = FALSE)))
}

valid_profile <- function(path, comparison, tolerance, seed_id, expected_log_nu) {
  if (!file.exists(path)) return(FALSE)
  x <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE), error = function(e) NULL)
  required <- c("comparison", "tolerance", "seed_id", "gtc_seed", "null_seed",
                "profile_index", "log_nu", "nu", "objective", "runtime_sec")
  !is.null(x) && identical(names(x), required) && nrow(x) == length(expected_log_nu) &&
    identical(x$comparison, rep(comparison, nrow(x))) &&
    all(abs(x$tolerance - tolerance) < 1e-15) &&
    all(as.integer(x$seed_id) == seed_id) &&
    isTRUE(all.equal(x$log_nu, expected_log_nu, tolerance = 1e-12)) &&
    all(is.finite(unlist(x[c("nu", "objective", "runtime_sec")], use.names = FALSE)))
}

comparison_spec <- function(label, Sigma_true, Sigma_tau) {
  if (label == "O1_fixed") {
    list(label = label, gtc_sigma = Sigma_true, null_sigma = Sigma_true)
  } else if (label == "O2_tau") {
    list(label = label, gtc_sigma = Sigma_tau, null_sigma = Sigma_tau)
  } else {
    stop("Unknown comparison: ", label, call. = FALSE)
  }
}

batch_paths <- function(comparison, tolerance, seed_id) {
  tag <- tolerance_tag(tolerance)
  base <- file.path(checkpoint_root, comparison, tag)
  list(
    gtc = file.path(base, sprintf("seed_%02d_gtc_log_density.rds", seed_id)),
    fit = file.path(base, sprintf("seed_%02d_fit.csv", seed_id)),
    ratio = file.path(base, sprintf("seed_%02d_final_log_ratio.rds", seed_id)),
    profile = file.path(raw_root, comparison, tag, sprintf("seed_%02d_profile.csv", seed_id)),
    aggregate_fit = file.path(base, "aggregate_fit.rds")
  )
}

run_gtc_batch <- function(seed_id, spec, tolerance, U) {
  path <- batch_paths(spec$label, tolerance, seed_id)$gtc
  if (valid_rds_vector(path, spec$label, tolerance, seed_id, "log_density")) {
    return(list(path = path, skipped = TRUE, runtime_sec = 0))
  }
  t0 <- proc.time()[["elapsed"]]
  value <- log_dens(
    U, S0, nu_true, spec$gtc_sigma,
    density_seed_table$gtc_seed[[seed_id]], tolerance
  )
  checkpoint <- list(
    comparison = spec$label,
    tolerance = tolerance,
    seed_id = as.integer(seed_id),
    density_seed = density_seed_table$gtc_seed[[seed_id]],
    log_density = value,
    runtime_sec = proc.time()[["elapsed"]] - t0
  )
  atomic_save_rds(checkpoint, path)
  list(path = path, skipped = FALSE, runtime_sec = checkpoint$runtime_sec)
}

load_gtc_logs <- function(spec, tolerance) {
  lapply(seq_len(n_seeds), function(seed_id) {
    path <- batch_paths(spec$label, tolerance, seed_id)$gtc
    if (!valid_rds_vector(path, spec$label, tolerance, seed_id, "log_density")) {
      stop("Invalid GTC checkpoint: ", path, call. = FALSE)
    }
    readRDS(path)$log_density
  })
}

seed_objective <- function(log_nu, seed_id, spec, tolerance, U, gtc_logs) {
  lt <- log_dens(
    U, rep(1L, d), exp(log_nu), spec$null_sigma,
    density_seed_table$null_seed[[seed_id]], tolerance
  )
  mean(gtc_logs[[seed_id]] - lt)
}

aggregate_objective <- function(log_nu, spec, tolerance, U, gtc_logs) {
  values <- parallel::mclapply(
    seq_len(n_seeds),
    function(seed_id) seed_objective(log_nu, seed_id, spec, tolerance, U, gtc_logs),
    mc.cores = cores,
    mc.preschedule = TRUE
  )
  values <- unlist(values, use.names = FALSE)
  if (length(values) != n_seeds || any(!is.finite(values))) {
    stop("Aggregate objective returned an invalid seed result.", call. = FALSE)
  }
  mean(values)
}

valid_aggregate_fit <- function(path, comparison, tolerance) {
  if (!file.exists(path)) return(FALSE)
  x <- tryCatch(readRDS(path), error = function(e) NULL)
  is.list(x) && identical(x$comparison, comparison) &&
    isTRUE(all.equal(x$tolerance, tolerance, tolerance = 0)) &&
    identical(x$n_seeds, n_seeds) &&
    all(is.finite(c(x$nu_hat, x$min_objective, x$runtime_sec)))
}

run_aggregate_fit <- function(spec, tolerance, U, gtc_logs) {
  path <- batch_paths(spec$label, tolerance, 1L)$aggregate_fit
  if (valid_aggregate_fit(path, spec$label, tolerance)) {
    out <- readRDS(path)
    out$skipped <- TRUE
    return(out)
  }
  t0 <- proc.time()[["elapsed"]]
  objective <- function(log_nu) aggregate_objective(log_nu, spec, tolerance, U, gtc_logs)
  fit <- stats::optimize(objective, log(c(1.5, 15)), tol = 0.002)
  extended <- FALSE
  if (exp(fit$minimum) >= 14.9) {
    fit <- stats::optimize(objective, log(c(1.5, 60)), tol = 0.002)
    extended <- TRUE
  }
  out <- list(
    comparison = spec$label,
    tolerance = tolerance,
    n_seeds = n_seeds,
    nu_hat = exp(fit$minimum),
    log_nu_hat = fit$minimum,
    min_objective = fit$objective,
    upper_bound_extended = extended,
    runtime_sec = proc.time()[["elapsed"]] - t0,
    skipped = FALSE
  )
  atomic_save_rds(out, path)
  out
}

run_seed_fit_batch <- function(seed_id, spec, tolerance, U, gtc_logs) {
  path <- batch_paths(spec$label, tolerance, seed_id)$fit
  if (valid_seed_fit(path, spec$label, tolerance, seed_id)) {
    return(list(path = path, skipped = TRUE, runtime_sec = 0))
  }
  t0 <- proc.time()[["elapsed"]]
  objective <- function(log_nu) seed_objective(log_nu, seed_id, spec, tolerance, U, gtc_logs)
  fit <- stats::optimize(objective, log(c(1.5, 15)), tol = 0.002)
  if (exp(fit$minimum) >= 14.9) fit <- stats::optimize(objective, log(c(1.5, 60)), tol = 0.002)
  row <- data.frame(
    comparison = spec$label,
    tolerance = tolerance,
    seed_id = seed_id,
    gtc_seed = density_seed_table$gtc_seed[[seed_id]],
    null_seed = density_seed_table$null_seed[[seed_id]],
    nu_hat = exp(fit$minimum),
    min_objective = fit$objective,
    runtime_sec = proc.time()[["elapsed"]] - t0,
    stringsAsFactors = FALSE
  )
  atomic_write_csv(row, path)
  list(path = path, skipped = FALSE, runtime_sec = row$runtime_sec)
}

run_profile_batch <- function(seed_id, spec, tolerance, U, gtc_logs, profile_log_nu) {
  path <- batch_paths(spec$label, tolerance, seed_id)$profile
  if (valid_profile(path, spec$label, tolerance, seed_id, profile_log_nu)) {
    return(list(path = path, skipped = TRUE, runtime_sec = 0))
  }
  t0 <- proc.time()[["elapsed"]]
  objective <- vapply(
    profile_log_nu,
    function(x) seed_objective(x, seed_id, spec, tolerance, U, gtc_logs),
    numeric(1)
  )
  elapsed <- proc.time()[["elapsed"]] - t0
  rows <- data.frame(
    comparison = spec$label,
    tolerance = tolerance,
    seed_id = seed_id,
    gtc_seed = density_seed_table$gtc_seed[[seed_id]],
    null_seed = density_seed_table$null_seed[[seed_id]],
    profile_index = seq_along(profile_log_nu),
    log_nu = profile_log_nu,
    nu = exp(profile_log_nu),
    objective = objective,
    runtime_sec = elapsed,
    stringsAsFactors = FALSE
  )
  atomic_write_csv(rows, path)
  list(path = path, skipped = FALSE, runtime_sec = elapsed)
}

run_ratio_batch <- function(seed_id, spec, tolerance, U, gtc_logs, aggregate_fit) {
  path <- batch_paths(spec$label, tolerance, seed_id)$ratio
  if (valid_rds_vector(path, spec$label, tolerance, seed_id, "log_ratio")) {
    return(list(path = path, skipped = TRUE, runtime_sec = 0))
  }
  t0 <- proc.time()[["elapsed"]]
  lt <- log_dens(
    U, rep(1L, d), aggregate_fit$nu_hat, spec$null_sigma,
    density_seed_table$null_seed[[seed_id]], tolerance
  )
  checkpoint <- list(
    comparison = spec$label,
    tolerance = tolerance,
    seed_id = as.integer(seed_id),
    gtc_seed = density_seed_table$gtc_seed[[seed_id]],
    null_seed = density_seed_table$null_seed[[seed_id]],
    nu_hat = aggregate_fit$nu_hat,
    log_ratio = gtc_logs[[seed_id]] - lt,
    runtime_sec = proc.time()[["elapsed"]] - t0
  )
  atomic_save_rds(checkpoint, path)
  list(path = path, skipped = FALSE, runtime_sec = checkpoint$runtime_sec)
}

run_parallel_batches <- function(label, fun) {
  started <- proc.time()[["elapsed"]]
  for (seed_id in seq_len(n_seeds)) {
    log_msg("START %s seed/profile batch %d/%d", label, seed_id, n_seeds)
  }
  results <- parallel::mclapply(
    seq_len(n_seeds), fun,
    mc.cores = cores,
    mc.preschedule = TRUE
  )
  if (any(vapply(results, inherits, logical(1), "try-error"))) {
    stop(label, " batch failed: ", paste(results[vapply(results, inherits, logical(1), "try-error")], collapse = "; "), call. = FALSE)
  }
  for (seed_id in seq_len(n_seeds)) {
    x <- results[[seed_id]]
    log_msg(
      "COMPLETE %s seed/profile batch %d/%d elapsed=%.2fs checkpoint=%s%s",
      label, seed_id, n_seeds, x$runtime_sec, x$path,
      if (isTRUE(x$skipped)) " (validated/skipped)" else ""
    )
  }
  log_msg("COMPLETE %s all=%d elapsed=%.2fs", label, n_seeds, proc.time()[["elapsed"]] - started)
  invisible(results)
}

assemble_result <- function(spec, tolerance, U, gtc_logs, aggregate_fit, profile_log_nu) {
  seed_fits <- do.call(rbind, lapply(seq_len(n_seeds), function(seed_id) {
    utils::read.csv(batch_paths(spec$label, tolerance, seed_id)$fit, stringsAsFactors = FALSE)
  }))
  profiles <- do.call(rbind, lapply(seq_len(n_seeds), function(seed_id) {
    utils::read.csv(batch_paths(spec$label, tolerance, seed_id)$profile, stringsAsFactors = FALSE)
  }))
  gtc_runtime <- vapply(seq_len(n_seeds), function(seed_id) {
    readRDS(batch_paths(spec$label, tolerance, seed_id)$gtc)$runtime_sec
  }, numeric(1))
  ratio_runtime <- vapply(seq_len(n_seeds), function(seed_id) {
    readRDS(batch_paths(spec$label, tolerance, seed_id)$ratio)$runtime_sec
  }, numeric(1))
  profile_runtime <- vapply(seq_len(n_seeds), function(seed_id) {
    unique(profiles$runtime_sec[profiles$seed_id == seed_id])[[1L]]
  }, numeric(1))
  seed_fits$gtc_precompute_runtime_sec <- gtc_runtime
  seed_fits$profile_runtime_sec <- profile_runtime
  seed_fits$final_ratio_runtime_sec <- ratio_runtime
  seed_fits$total_recorded_runtime_sec <- seed_fits$runtime_sec + gtc_runtime +
    profile_runtime + ratio_runtime
  aggregate_profile <- aggregate(objective ~ profile_index + log_nu + nu, profiles, mean)
  aggregate_profile$comparison <- spec$label
  aggregate_profile$tolerance <- tolerance
  aggregate_profile$n_seeds <- n_seeds
  aggregate_profile <- aggregate_profile[c(
    "comparison", "tolerance", "n_seeds", "profile_index", "log_nu", "nu", "objective"
  )]
  aggregate_profile_path <- file.path(raw_root, spec$label, tolerance_tag(tolerance), "aggregate_profile.csv")
  atomic_write_csv(aggregate_profile, aggregate_profile_path)

  ratio_values <- lapply(seq_len(n_seeds), function(seed_id) {
    path <- batch_paths(spec$label, tolerance, seed_id)$ratio
    if (!valid_rds_vector(path, spec$label, tolerance, seed_id, "log_ratio")) {
      stop("Invalid final log-ratio checkpoint: ", path, call. = FALSE)
    }
    readRDS(path)$log_ratio
  })
  raw_two_seed_noise <- mean(abs(ratio_values[[1L]] - ratio_values[[2L]]))
  if (n_seeds == 6L) {
    aggregate_noise <- mean(abs(
      Reduce(`+`, ratio_values[1:3]) / 3 - Reduce(`+`, ratio_values[4:6]) / 3
    ))
  } else {
    aggregate_noise <- raw_two_seed_noise
  }

  neighbour_step <- log(1.25)
  neighbour_t0 <- proc.time()[["elapsed"]]
  neighbour_values <- vapply(
    c(-neighbour_step, neighbour_step),
    function(step) aggregate_objective(
      aggregate_fit$log_nu_hat + step, spec, tolerance, U, gtc_logs
    ),
    numeric(1)
  )
  neighbour_runtime <- proc.time()[["elapsed"]] - neighbour_t0
  kl_neighbour_gap <- min(abs(neighbour_values - aggregate_fit$min_objective))
  raw_ratio <- raw_two_seed_noise / kl_neighbour_gap
  aggregate_ratio <- aggregate_noise / kl_neighbour_gap
  diagnostic_ratio_below_threshold <- is.finite(aggregate_ratio) &&
    aggregate_ratio < strict_threshold
  strict_pass <- mode == "production" && n_seeds == 6L &&
    diagnostic_ratio_below_threshold
  seed_spread <- diff(range(seed_fits$nu_hat))

  row <- data.frame(
    comparison = spec$label,
    nu1 = nu_true[[1]],
    nu2 = nu_true[[2]],
    rho = rho,
    L_KL = L_KL,
    tolerance = tolerance,
    method = "sobol",
    dnvmix_doAdapt = TRUE,
    n_density_seeds = n_seeds,
    aggregate_nu_hat = aggregate_fit$nu_hat,
    aggregate_min_objective = aggregate_fit$min_objective,
    raw_two_seed_density_noise = raw_two_seed_noise,
    aggregate_density_noise = aggregate_noise,
    kl_neighbour_log_step = neighbour_step,
    kl_neighbour_gap = kl_neighbour_gap,
    raw_noise_gap_ratio = raw_ratio,
    aggregate_noise_gap_ratio = aggregate_ratio,
    nu_hat_across_seed_spread = seed_spread,
    nu_hat_across_seed_sd = stats::sd(seed_fits$nu_hat),
    strict_threshold = strict_threshold,
    diagnostic_ratio_below_threshold = diagnostic_ratio_below_threshold,
    strict_pass = strict_pass,
    aggregate_fit_runtime_sec = aggregate_fit$runtime_sec,
    total_seed_fit_runtime_sec = sum(seed_fits$runtime_sec),
    total_gtc_precompute_runtime_sec = sum(gtc_runtime),
    total_profile_runtime_sec = sum(profile_runtime),
    total_final_ratio_runtime_sec = sum(ratio_runtime),
    neighbour_eval_runtime_sec = neighbour_runtime,
    total_recorded_runtime_sec = aggregate_fit$runtime_sec + sum(seed_fits$total_recorded_runtime_sec) +
      neighbour_runtime,
    R_version = paste0("R-", getRversion()),
    nvmix_version = as.character(utils::packageVersion("nvmix")),
    completed_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    stringsAsFactors = FALSE
  )
  summary_path <- file.path(summary_root, sprintf("%s_%s.csv", spec$label, tolerance_tag(tolerance)))
  atomic_write_csv(row, summary_path)
  list(summary = row, seed_fits = seed_fits, aggregate_profile_path = aggregate_profile_path,
       summary_path = summary_path)
}

manifest_path <- file.path(run_root, "manifest.rds")
Sigma_true <- make_equicorr(rho)
set.seed(seed_of(1L))
U_KL <- nvmix::rgStudentcopula(
  L_KL, groupings = S0, df = nu_true, scale = Sigma_true
)
Sigma_tau <- tau_scale(U_KL)
manifest <- list(
  mode = mode,
  BASE = BASE,
  pseudo_seed_id = pseudo_seed_id,
  U_KL_seed = seed_of(1L),
  L_KL = L_KL,
  d = d,
  S0 = S0,
  nu_true = nu_true,
  rho = rho,
  Sigma_true = Sigma_true,
  Sigma_tau = Sigma_tau,
  tolerances = tolerances,
  density_seed_table = density_seed_table,
  profile_points = profile_points,
  neighbour_step = log(1.25),
  strict_threshold = strict_threshold,
  cores = cores,
  R_version = paste0("R-", getRversion()),
  nvmix_version = as.character(utils::packageVersion("nvmix"))
)
if (file.exists(manifest_path)) {
  old <- readRDS(manifest_path)
  if (!identical(old, manifest)) {
    stop("Existing run manifest differs; use a clean mode directory or restore the original configuration.", call. = FALSE)
  }
  log_msg("Validated existing manifest: %s", manifest_path)
} else {
  atomic_save_rds(manifest, manifest_path)
  log_msg("Wrote manifest: %s", manifest_path)
}

log_msg(
  "START targeted QC mode=%s family_id=3 pseudo_seed_id=5 L_KL=%d cores=%d seeds=%d output=%s",
  mode, L_KL, cores, n_seeds, run_root
)

all_summaries <- list()
all_seed_fits <- list()
total_combinations <- 2L * length(tolerances)
combination_id <- 0L
for (comparison in c("O1_fixed", "O2_tau")) {
  spec <- comparison_spec(comparison, Sigma_true, Sigma_tau)
  for (tolerance in tolerances) {
    combination_id <- combination_id + 1L
    combination_t0 <- proc.time()[["elapsed"]]
    log_msg(
      "START comparison/tolerance %d/%d comparison=%s tolerance=%g",
      combination_id, total_combinations, comparison, tolerance
    )

    run_parallel_batches(
      sprintf("%s tolerance=%g GTC-precompute", comparison, tolerance),
      function(seed_id) run_gtc_batch(seed_id, spec, tolerance, U_KL)
    )
    gtc_logs <- load_gtc_logs(spec, tolerance)

    aggregate_path <- batch_paths(comparison, tolerance, 1L)$aggregate_fit
    aggregate_t0 <- proc.time()[["elapsed"]]
    log_msg("START aggregate optimization comparison=%s tolerance=%g workers=%d checkpoint=%s",
            comparison, tolerance, cores, aggregate_path)
    aggregate_fit <- run_aggregate_fit(spec, tolerance, U_KL, gtc_logs)
    log_msg("COMPLETE aggregate optimization comparison=%s tolerance=%g elapsed=%.2fs nu_hat=%.8f checkpoint=%s",
            comparison, tolerance, proc.time()[["elapsed"]] - aggregate_t0,
            aggregate_fit$nu_hat, aggregate_path)
    if (isTRUE(aggregate_fit$skipped)) {
      log_msg("VALIDATED/SKIPPED aggregate optimization checkpoint=%s", aggregate_path)
    }

    run_parallel_batches(
      sprintf("%s tolerance=%g seed-fit", comparison, tolerance),
      function(seed_id) run_seed_fit_batch(seed_id, spec, tolerance, U_KL, gtc_logs)
    )

    profile_log_nu <- aggregate_fit$log_nu_hat + seq(
      -log(1.5), log(1.5), length.out = profile_points
    )
    run_parallel_batches(
      sprintf("%s tolerance=%g profile", comparison, tolerance),
      function(seed_id) run_profile_batch(
        seed_id, spec, tolerance, U_KL, gtc_logs, profile_log_nu
      )
    )

    run_parallel_batches(
      sprintf("%s tolerance=%g final-density-ratio", comparison, tolerance),
      function(seed_id) run_ratio_batch(
        seed_id, spec, tolerance, U_KL, gtc_logs, aggregate_fit
      )
    )

    assembled <- assemble_result(
      spec, tolerance, U_KL, gtc_logs, aggregate_fit, profile_log_nu
    )
    all_summaries[[length(all_summaries) + 1L]] <- assembled$summary
    all_seed_fits[[length(all_seed_fits) + 1L]] <- assembled$seed_fits
    log_msg(
      paste0("COMPLETE comparison/tolerance %d/%d comparison=%s tolerance=%g ",
             "elapsed=%.2fs aggregate_noise/gap=%.6g strict_pass=%s checkpoint=%s"),
      combination_id, total_combinations, comparison, tolerance,
      proc.time()[["elapsed"]] - combination_t0,
      assembled$summary$aggregate_noise_gap_ratio,
      assembled$summary$strict_pass,
      assembled$summary_path
    )
  }
}

summary_table <- do.call(rbind, all_summaries)
seed_fit_table <- do.call(rbind, all_seed_fits)
atomic_write_csv(summary_table, file.path(summary_root, "numerical_qc_summary.csv"))
atomic_write_csv(seed_fit_table, file.path(summary_root, "per_seed_fits.csv"))
tolerance_comparison <- reshape(
  summary_table[c("comparison", "tolerance", "aggregate_nu_hat", "aggregate_min_objective",
                  "aggregate_noise_gap_ratio", "diagnostic_ratio_below_threshold", "strict_pass")],
  idvar = "comparison", timevar = "tolerance", direction = "wide"
)
atomic_write_csv(tolerance_comparison, file.path(summary_root, "tolerance_comparison.csv"))
overall <- data.frame(
  mode = mode,
  strict_pass_all_comparisons_and_tolerances = all(summary_table$strict_pass),
  strict_threshold = strict_threshold,
  rows_passing = sum(summary_table$strict_pass),
  rows_total = nrow(summary_table),
  note = if (mode != "production") {
    "smoke-only: two-seed diagnostic ratios are not a scientific strict-pass decision"
  } else if (all(summary_table$strict_pass)) {
    "strict pass: every aggregate six-seed noise/gap ratio is below 0.10"
  } else {
    "sensitivity/failed: at least one aggregate noise/gap ratio is not below 0.10"
  },
  stringsAsFactors = FALSE
)
atomic_write_csv(overall, file.path(summary_root, "strict_gate_status.csv"))
log_msg(
  "DONE targeted QC mode=%s strict_pass_all=%s summaries=%s",
  mode, overall$strict_pass_all_comparisons_and_tolerances,
  file.path(summary_root, "numerical_qc_summary.csv")
)
