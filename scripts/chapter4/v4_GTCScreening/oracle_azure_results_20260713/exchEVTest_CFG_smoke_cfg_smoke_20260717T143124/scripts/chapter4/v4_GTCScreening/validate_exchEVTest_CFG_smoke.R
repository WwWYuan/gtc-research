#!/usr/bin/env Rscript

argv <- commandArgs(TRUE)
if (length(argv) != 1L) stop("Usage: validate_exchEVTest_CFG_smoke.R RUN_ROOT")
root <- normalizePath(argv[1L], winslash = "/", mustWork = TRUE)

raw <- read.csv(file.path(root, "raw_results_smoke.csv"), check.names = FALSE)
summary_df <- read.csv(file.path(root, "summary_smoke.csv"))
manifest <- readRDS(file.path(root, "manifest_smoke.rds"))
checkpoint_paths <- list.files(file.path(root, "checkpoints", "smoke"),
                               pattern = "[.]rds$", full.names = TRUE)
checkpoints <- lapply(checkpoint_paths, readRDS)

required <- c(
  "run_id", "unit_id", "scenario", "dgp", "sample_n", "rho", "df_label",
  "groupings_label", "rep", "seed", "estimator", "N_mult", "cfg_m",
  "derivatives", "statistic", "p_value", "reject_05", "elapsed_sec", "status",
  "error_message", "checkpoint_path", "r_version", "copula_version",
  "nvmix_version", "parallel_method", "worker_count"
)

stopifnot(
  nrow(raw) == 24L,
  length(checkpoint_paths) == 24L,
  all(vapply(checkpoints, function(x) x$status == "success", logical(1L))),
  !anyDuplicated(raw$unit_id),
  !anyDuplicated(raw$seed),
  setequal(raw$seed, 20260717L + seq_len(24L)),
  all(required %in% names(raw)),
  all(is.finite(raw$statistic)),
  all(raw$p_value >= 0 & raw$p_value <= 1),
  setequal(raw$scenario, c("null_t5", "gtc_2_8")),
  all(table(raw$scenario) == 12L),
  manifest$worker_count == 6L,
  manifest$parallel_method == "base_R_PSOCK",
  manifest$completed_count == 24L,
  manifest$failed_count == 0L,
  manifest$skipped_count == 24L,
  manifest$compute_wall_time_sec == 9.0
)

cat("FINAL_VALIDATION=PASS\n")
cat(sprintf("CHECKPOINTS=%d UNIQUE_UNITS=%d UNIQUE_SEEDS=%d\n",
            length(checkpoint_paths), length(unique(raw$unit_id)), length(unique(raw$seed))))
print(summary_df, row.names = FALSE)
cat(sprintf(paste0("MANIFEST compute_wall=%.3f resume_wall=%.3f workers=%d method=%s ",
                   "peak_worker_mb=%.1f\n"),
            manifest$compute_wall_time_sec, manifest$resume_validation_wall_time_sec,
            manifest$worker_count, manifest$parallel_method,
            manifest$peak_observed_worker_memory_mb))

