#!/usr/bin/env Rscript

user_lib <- "C:/Users/zengq/AppData/Local/R/win-library/4.6"
if (dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))

suppressPackageStartupMessages({
  library(copula)
  library(nvmix)
})

options(stringsAsFactors = FALSE)

parse_args <- function(x) {
  out <- list(mode = "stage_a", run_id = format(Sys.time(), "%Y%m%dT%H%M%S"),
              workers = 1L, overwrite = FALSE, output_root = NA_character_,
              total_memory_gb = NA_real_, available_memory_gb = NA_real_,
              compute_wall_time_sec = NA_real_, peak_worker_memory_mb = NA_real_,
              estimated_serial_sec = NA_real_, estimated_parallel_sec = NA_real_)
  for (arg in x) {
    bits <- strsplit(sub("^--", "", arg), "=", fixed = TRUE)[[1L]]
    key <- gsub("-", "_", bits[1L], fixed = TRUE)
    value <- paste(bits[-1L], collapse = "=")
    if (!nzchar(value)) stop("Argument must be --key=value: ", arg)
    out[[key]] <- value
  }
  out$workers <- as.integer(out$workers)
  out$overwrite <- tolower(as.character(out$overwrite)) %in% c("1", "true", "yes")
  out$total_memory_gb <- as.numeric(out$total_memory_gb)
  out$available_memory_gb <- as.numeric(out$available_memory_gb)
  out$compute_wall_time_sec <- as.numeric(out$compute_wall_time_sec)
  out$peak_worker_memory_mb <- as.numeric(out$peak_worker_memory_mb)
  out$estimated_serial_sec <- as.numeric(out$estimated_serial_sec)
  out$estimated_parallel_sec <- as.numeric(out$estimated_parallel_sec)
  out
}

script_path <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]),
                             winslash = "/", mustWork = TRUE)
repo_root <- normalizePath(file.path(dirname(script_path), "..", "..", ".."), winslash = "/", mustWork = TRUE)
args <- parse_args(commandArgs(TRUE))
if (is.na(args$output_root)) {
  args$output_root <- file.path(repo_root, "results", "chapter4", "v4_GTCScreening", "exchEVTest_CFG")
}
run_root <- normalizePath(file.path(args$output_root, args$run_id), winslash = "/", mustWork = FALSE)
checkpoint_root <- file.path(run_root, "checkpoints", args$mode)
dir.create(checkpoint_root, recursive = TRUE, showWarnings = FALSE)

versions <- list(
  r_version = R.version.string,
  copula_version = as.character(packageVersion("copula")),
  nvmix_version = as.character(packageVersion("nvmix"))
)

mode_config <- switch(args$mode,
  stage_a = list(sample_n = 20L, N_mult = 19L, cfg_m = 10L, reps = 1L,
                 scenarios = "gtc_2_8", parallel_method = "serial"),
  stage_b = list(sample_n = 100L, N_mult = 19L, cfg_m = 10L, reps = 1L,
                 scenarios = c("null_t5", "gtc_2_8"), parallel_method = "serial"),
  failure_probe = list(sample_n = 20L, N_mult = 19L, cfg_m = 10L, reps = 1L,
                       scenarios = "intentional_failure", parallel_method = "serial"),
  benchmark = list(sample_n = 500L, N_mult = 99L, cfg_m = 50L, reps = 1L,
                   scenarios = c("null_t5", "gtc_2_8"), parallel_method = "serial"),
  smoke = list(sample_n = 500L, N_mult = 99L, cfg_m = 50L, reps = 12L,
               scenarios = c("null_t5", "gtc_2_8"),
               parallel_method = if (args$workers > 1L) "base_R_PSOCK" else "serial"),
  stop("Unknown mode: ", args$mode)
)

base_config <- list(rho = 0.7, alpha = 0.05, estimator = "CFG", derivatives = "Cn",
                    seed_base = 20260717L)
config <- c(mode_config, base_config)

scenario_table <- data.frame(
  scenario = c("null_t5", "gtc_2_8", "intentional_failure"),
  dgp = c("exchangeable ordinary Student-t copula", "grouped Student-t copula",
          "isolated durability failure probe"),
  df_label = c("5", "2,8", "NA"),
  groupings_label = c("1,1", "1,2", "NA"),
  stringsAsFactors = FALSE
)

units <- do.call(rbind, lapply(config$scenarios, function(s) {
  data.frame(scenario = s, rep = seq_len(config$reps), stringsAsFactors = FALSE)
}))
units$unit_id <- seq_len(nrow(units))
units$seed <- config$seed_base + units$unit_id
units <- merge(units, scenario_table, by = "scenario", sort = FALSE)
units <- units[order(units$unit_id), ]
row.names(units) <- NULL
total_units <- nrow(units)

checkpoint_path <- function(unit_id) {
  file.path(checkpoint_root, sprintf("unit_%03d.rds", as.integer(unit_id)))
}

config_signature <- function() {
  paste(args$run_id, args$mode, config$sample_n, config$rho, config$N_mult,
        config$cfg_m, config$derivatives, config$estimator, sep = "|")
}

validate_checkpoint <- function(obj, unit) {
  required <- c("run_id", "mode", "unit_id", "scenario", "rep", "seed", "config_signature", "status")
  if (!is.list(obj) || !all(required %in% names(obj))) return("missing required fields")
  expected <- list(run_id = args$run_id, mode = args$mode, unit_id = unit$unit_id,
                   scenario = unit$scenario, rep = unit$rep, seed = unit$seed,
                   config_signature = config_signature())
  for (nm in names(expected)) {
    if (!identical(as.character(obj[[nm]]), as.character(expected[[nm]]))) {
      return(paste("incompatible", nm))
    }
  }
  if (!obj$status %in% c("success", "error")) return("invalid status")
  NULL
}

atomic_save_rds <- function(obj, final_path) {
  tmp <- paste0(final_path, ".tmp-", Sys.getpid())
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  saveRDS(obj, tmp)
  if (!file.rename(tmp, final_path)) stop("Atomic checkpoint rename failed: ", final_path)
}

make_sample <- function(scenario, sample_n, rho) {
  Sigma <- matrix(c(1, rho, rho, 1), nrow = 2L, byrow = TRUE)
  if (scenario == "null_t5") {
    U <- nvmix::rgStudentcopula(n = sample_n, groupings = c(1, 1), df = 5, scale = Sigma)
  } else if (scenario == "gtc_2_8") {
    U <- nvmix::rgStudentcopula(n = sample_n, groupings = c(1, 2), df = c(2, 8), scale = Sigma)
  } else if (scenario == "intentional_failure") {
    stop("Intentional isolated failure-path validation")
  } else stop("Unknown scenario: ", scenario)
  if (!is.matrix(U) || !identical(dim(U), c(as.integer(sample_n), 2L))) stop("Invalid sample dimensions")
  if (any(!is.finite(U))) stop("Sample contains non-finite values")
  if (any(U < 0 | U > 1)) stop("Sample lies outside [0,1]")
  U
}

run_unit <- function(unit) {
  path <- checkpoint_path(unit$unit_id)
  if (file.exists(path) && !args$overwrite) {
    existing <- tryCatch(readRDS(path), error = function(e) e)
    if (inherits(existing, "error")) stop("Corrupt checkpoint: ", path, ": ", conditionMessage(existing))
    problem <- validate_checkpoint(existing, unit)
    if (!is.null(problem)) stop("Incompatible checkpoint: ", path, ": ", problem)
    cat(sprintf("[SKIP ] unit=%d/%d scenario=%s rep=%d validated_checkpoint=%s\n",
                unit$unit_id, total_units, unit$scenario, unit$rep, path))
    existing$was_skipped <- TRUE
    return(existing)
  }
  if (file.exists(path) && args$overwrite) unlink(path)
  cat(sprintf("[START] unit=%d/%d scenario=%s rep=%d sample_n=%d rho=%.1f seed=%d\n",
              unit$unit_id, total_units, unit$scenario, unit$rep, config$sample_n, config$rho, unit$seed))
  started <- proc.time()[["elapsed"]]
  result <- tryCatch({
    set.seed(unit$seed)
    U <- make_sample(unit$scenario, config$sample_n, config$rho)
    test <- copula::exchEVTest(x = U, N = config$N_mult, estimator = config$estimator,
                              m = config$cfg_m, derivatives = config$derivatives)
    statistic <- as.numeric(test$statistic)[1L]
    p_value <- as.numeric(test$p.value)[1L]
    if (!is.finite(statistic)) stop("Non-finite statistic")
    if (!is.finite(p_value) || p_value < 0 || p_value > 1) stop("Invalid p-value")
    list(statistic = statistic, p_value = p_value, reject_05 = p_value <= config$alpha,
         status = "success", error_message = NA_character_)
  }, error = function(e) {
    list(statistic = NA_real_, p_value = NA_real_, reject_05 = NA,
         status = "error", error_message = conditionMessage(e))
  })
  elapsed <- proc.time()[["elapsed"]] - started
  row <- c(list(
    run_id = args$run_id, mode = args$mode, unit_id = unit$unit_id, scenario = unit$scenario,
    dgp = unit$dgp, sample_n = config$sample_n, rho = config$rho, df_label = unit$df_label,
    groupings_label = unit$groupings_label, rep = unit$rep, seed = unit$seed,
    estimator = config$estimator, N_mult = config$N_mult, cfg_m = config$cfg_m,
    derivatives = config$derivatives, elapsed_sec = as.numeric(elapsed),
    checkpoint_path = normalizePath(path, winslash = "/", mustWork = FALSE),
    r_version = versions$r_version, copula_version = versions$copula_version,
    nvmix_version = versions$nvmix_version, parallel_method = config$parallel_method,
    worker_count = args$workers, config_signature = config_signature(), was_skipped = FALSE
  ), result)
  atomic_save_rds(row, path)
  if (row$status == "success") {
    cat(sprintf("[DONE ] unit=%d/%d scenario=%s rep=%d elapsed_sec=%.3f p_value=%.6f checkpoint=%s\n",
                unit$unit_id, total_units, unit$scenario, unit$rep, elapsed, row$p_value, path))
  } else {
    cat(sprintf("[ERROR] unit=%d/%d scenario=%s rep=%d elapsed_sec=%.3f message=%s checkpoint=%s\n",
                unit$unit_id, total_units, unit$scenario, unit$rep, elapsed, row$error_message, path))
  }
  row
}

atomic_write_csv <- function(x, path) {
  tmp <- paste0(path, ".tmp-", Sys.getpid())
  on.exit(if (file.exists(tmp)) unlink(tmp), add = TRUE)
  write.csv(x, tmp, row.names = FALSE, na = "")
  if (!file.rename(tmp, path)) stop("Atomic CSV rename failed: ", path)
}

cat("=== exchEVTest CFG run start ===\n")
cat("repository_root=", repo_root, "\n", sep = "")
cat("script_path=", script_path, "\n", sep = "")
cat("run_root=", run_root, "\n", sep = "")
cat("checkpoint_root=", checkpoint_root, "\n", sep = "")
cat("run_id=", args$run_id, " mode=", args$mode, "\n", sep = "")
cat("R=", versions$r_version, " copula=", versions$copula_version,
    " nvmix=", versions$nvmix_version, "\n", sep = "")
cat("logical_cpu=", parallel::detectCores(logical = TRUE),
    " physical_cpu=", parallel::detectCores(logical = FALSE), "\n", sep = "")
cat("total_memory_gb=", args$total_memory_gb,
    " available_memory_gb=", args$available_memory_gb, "\n", sep = "")
cat("workers=", args$workers, " parallel_method=", config$parallel_method, "\n", sep = "")
config_text <- paste(names(config), vapply(config, function(x) paste(x, collapse = ","), character(1L)),
                     sep = "=", collapse = ";")
cat("configuration=", config_text, "\n", sep = "")
cat("total_units=", total_units, "\n", sep = "")

run_started <- proc.time()[["elapsed"]]
cluster <- NULL
on.exit(if (!is.null(cluster)) try(parallel::stopCluster(cluster), silent = TRUE), add = TRUE)

unit_rows <- split(units, seq_len(nrow(units)))
if (args$workers > 1L && total_units > 1L) {
  cluster <- parallel::makePSOCKcluster(args$workers, outfile = "")
  exports <- c("args", "config", "versions", "total_units", "checkpoint_root", "checkpoint_path",
               "config_signature", "validate_checkpoint", "atomic_save_rds", "make_sample", "run_unit")
  parallel::clusterExport(cluster, exports, envir = environment())
  parallel::clusterEvalQ(cluster, {
    .libPaths(c("C:/Users/zengq/AppData/Local/R/win-library/4.6", .libPaths()))
    suppressPackageStartupMessages(library(copula)); suppressPackageStartupMessages(library(nvmix)); NULL
  })
  results <- parallel::parLapplyLB(cluster, unit_rows, function(x) run_unit(x[1L, ]))
  parallel::stopCluster(cluster)
  cluster <- NULL
} else {
  results <- lapply(unit_rows, function(x) run_unit(x[1L, ]))
}

# Re-read and validate every checkpoint; memory results are not trusted for merge.
validated <- vector("list", total_units)
for (i in seq_len(total_units)) {
  path <- checkpoint_path(units$unit_id[i])
  if (!file.exists(path)) stop("Missing terminal checkpoint: ", path)
  obj <- tryCatch(readRDS(path), error = function(e) stop("Unreadable checkpoint: ", path, ": ", conditionMessage(e)))
  problem <- validate_checkpoint(obj, units[i, ])
  if (!is.null(problem)) stop("Checkpoint validation failed: ", path, ": ", problem)
  validated[[i]] <- obj
}

raw <- do.call(rbind, lapply(validated, function(x) as.data.frame(x, stringsAsFactors = FALSE)))
if (anyDuplicated(raw$unit_id)) stop("Duplicate unit IDs during merge")
if (nrow(raw) != total_units) stop("Merged result count does not match unit manifest")
successful <- raw$status == "success"
if (any(successful & (!is.finite(raw$statistic) | !is.finite(raw$p_value) |
                      raw$p_value < 0 | raw$p_value > 1))) stop("Invalid successful scalar result")

summary_rows <- lapply(config$scenarios, function(s) {
  z <- raw[raw$scenario == s, , drop = FALSE]
  ok <- z$status == "success"
  stats <- z$statistic[ok]
  p <- z$p_value[ok]
  data.frame(
    scenario = s, requested = nrow(z), completed = sum(ok), failed = sum(!ok),
    rejection_frequency_05 = if (any(ok)) mean(z$reject_05[ok]) else NA_real_,
    mean_statistic = if (length(stats)) mean(stats) else NA_real_,
    median_statistic = if (length(stats)) median(stats) else NA_real_,
    p_value_q1 = if (length(p)) unname(quantile(p, 0.25)) else NA_real_,
    median_p_value = if (length(p)) median(p) else NA_real_,
    p_value_q3 = if (length(p)) unname(quantile(p, 0.75)) else NA_real_,
    median_unit_runtime_sec = if (nrow(z)) median(z$elapsed_sec) else NA_real_,
    total_unit_runtime_sec = sum(z$elapsed_sec), error_count = sum(!ok),
    stringsAsFactors = FALSE
  )
})
summary_df <- do.call(rbind, summary_rows)

raw_path <- file.path(run_root, paste0("raw_results_", args$mode, ".csv"))
summary_path <- file.path(run_root, paste0("summary_", args$mode, ".csv"))
manifest_path <- file.path(run_root, paste0("manifest_", args$mode, ".rds"))
readme_path <- file.path(run_root, paste0("README_", args$mode, ".txt"))
atomic_write_csv(raw, raw_path)
atomic_write_csv(summary_df, summary_path)
manifest <- list(run_id = args$run_id, mode = args$mode, repository_root = repo_root,
                 script_path = script_path, run_root = run_root, checkpoint_root = checkpoint_root,
                 configuration = config, units = units, versions = versions,
                 logical_cpu = parallel::detectCores(TRUE), physical_cpu = parallel::detectCores(FALSE),
                 total_memory_gb = args$total_memory_gb,
                 available_memory_gb_at_start = args$available_memory_gb,
                 peak_observed_worker_memory_mb = args$peak_worker_memory_mb,
                 estimated_serial_sec = args$estimated_serial_sec,
                 estimated_parallel_sec = args$estimated_parallel_sec,
                 parallel_method = config$parallel_method, worker_count = args$workers,
                 created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
warning_text <- paste(
  "With only 12 repetitions per scenario, rejection frequencies are smoke diagnostics",
  "and do not provide sufficiently precise size or power estimates."
)
writeLines(c("exchEVTest(CFG) structural-projection benchmark", warning_text,
             "This is not a theoretically validated grouped-t test and is not final thesis evidence."), readme_path)

total_elapsed <- proc.time()[["elapsed"]] - run_started
skipped_count <- sum(vapply(results, function(x) isTRUE(x$was_skipped), logical(1)))
manifest$total_elapsed_sec <- as.numeric(total_elapsed)
manifest$compute_wall_time_sec <- args$compute_wall_time_sec
manifest$resume_validation_wall_time_sec <- if (skipped_count == total_units) as.numeric(total_elapsed) else NA_real_
manifest$completed_count <- sum(successful)
manifest$skipped_count <- skipped_count
manifest$failed_count <- sum(!successful)
atomic_save_rds(manifest, manifest_path)
cat("=== exchEVTest CFG run complete ===\n")
cat(sprintf("completed=%d skipped=%d failed=%d total_elapsed_sec=%.3f workers=%d\n",
            sum(successful), skipped_count, sum(!successful), total_elapsed, args$workers))
cat("checkpoint_root=", normalizePath(checkpoint_root, winslash = "/"), "\n", sep = "")
cat("raw_results=", normalizePath(raw_path, winslash = "/"), "\n", sep = "")
cat("summary=", normalizePath(summary_path, winslash = "/"), "\n", sep = "")
cat("manifest=", normalizePath(manifest_path, winslash = "/"), "\n", sep = "")
print(summary_df, row.names = FALSE)
