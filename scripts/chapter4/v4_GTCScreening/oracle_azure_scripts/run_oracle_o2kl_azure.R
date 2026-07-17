#!/usr/bin/env Rscript
# Resumable Azure/Linux O2-KL anchor stage. Run after run_oracle_o1_parallel.R.
# The production anchor grid intentionally omits the costly (nu1, nu2)=(5,8) families.
suppressPackageStartupMessages({ library(nvmix); library(parallel) })

find_root <- function(start) {
  root <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(root, "THESIS_STATE.md")) && dirname(root) != root) root <- dirname(root)
  root
}
root <- find_root(getwd())
if (!file.exists(file.path(root, "THESIS_STATE.md"))) stop("Cannot locate project root containing THESIS_STATE.md", call. = FALSE)
setwd(root)

mode <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "smoke"
stopifnot(mode %in% c("smoke", "full"))
smoke <- mode == "smoke"
d <- 6L
S0 <- c(1L, 1L, 1L, 2L, 2L, 2L)
BASE <- 20260712L
qc_default_threshold <- .10
qc_relaxed_threshold <- .20
L_KL <- if (smoke) 80L else 50000L
M0 <- if (smoke) 4L else 3000L
R0 <- if (smoke) 4L else 1000L
R1 <- if (smoke) 4L else 1000L
available_cores <- parallel::detectCores(logical = TRUE)
if (is.na(available_cores)) available_cores <- 1L
cores <- as.integer(Sys.getenv("GTC_ORACLE_CORES", unset = "12"))
if (is.na(cores) || cores < 1L) cores <- 1L
cores <- max(1L, min(cores, available_cores - 4L))
chunk_n <- if (smoke) 2L else 25L
ctl <- list(method = "sobol", dnvmix.reltol = .001, dnvmix.doAdapt = TRUE)

out <- file.path("scripts", "chapter4", "v4_GTCScreening", "results", "oracle_o2kl_azure", mode)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(out, "run.log")
say <- function(...) {
  z <- sprintf(...)
  cat(z, "\n")
  cat(z, "\n", file = log_path, append = TRUE)
  flush.console()
}
atom <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path))
  saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}
atomcsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".csv")
  utils::write.csv(x, tmp, row.names = FALSE)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}

state_columns <- c("stage", "scope", "family_id", "cell_id", "hypothesis", "chunk_id",
                   "status", "message", "qc_threshold", "noise_gap_ratio", "path", "updated_at")
state_path <- function(scope, id) file.path(out, "states", scope, paste0(id, ".csv"))
write_state <- function(scope, id, status, message = "", family_id = NA_integer_, cell_id = NA_integer_,
                        hypothesis = NA_character_, chunk_id = NA_integer_, qc_threshold = NA_real_,
                        noise_gap_ratio = NA_real_, path = NA_character_) {
  row <- data.frame(stage = "O2_KL", scope = scope, family_id = family_id, cell_id = cell_id,
    hypothesis = hypothesis, chunk_id = chunk_id, status = status, message = message,
    qc_threshold = qc_threshold, noise_gap_ratio = noise_gap_ratio, path = path,
    updated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), stringsAsFactors = FALSE)
  atomcsv(row[, state_columns], state_path(scope, id))
}
collect_states <- function() {
  paths <- list.files(file.path(out, "states"), recursive = TRUE, full.names = TRUE, pattern = "\\.csv$")
  if (!length(paths)) return(data.frame(matrix(ncol = length(state_columns), nrow = 0L, dimnames = list(NULL, state_columns))))
  do.call(rbind, lapply(paths, utils::read.csv, stringsAsFactors = FALSE))[, state_columns]
}

seed <- function(i, stream, rep = 0L) as.integer(BASE + i * 100000000L + stream * 100000L + rep)
eq <- function(rho) { x <- matrix(rho, d, d); diag(x) <- 1; x }
gtc <- function(n, scale, nu1, nu2) nvmix::rgStudentcopula(n, groupings = S0, df = c(nu1, nu2), scale = scale)
tt <- function(n, scale, nu) nvmix::rgStudentcopula(n, groupings = rep(1L, d), df = nu, scale = scale)
ld <- function(U, grouping, df, scale, density_seed) {
  set.seed(density_seed)
  x <- nvmix::dgStudentcopula(U, groupings = grouping, df = df, scale = scale,
                              control = ctl, verbose = FALSE, log = TRUE)
  if (any(!is.finite(x))) stop("Non-finite density", call. = FALSE)
  x
}

anchors <- if (smoke) {
  list(list(id = 1L, fid = 1L, pseudo_id = 1L, nu1 = 2, nu2 = 8, rho = .7, N = 40L))
} else {
  z <- list()
  # Intentional reduced grid: (5,8) is excluded because O2-KL is only an expensive robustness anchor.
  for (spec in list(
    list(fid = 1L, id = 1:2, ab = c(2, 8), r = .3),
    list(fid = 2L, id = 3:4, ab = c(2, 8), r = .7),
    list(fid = 3L, id = 9:10, ab = c(8, 15), r = .3),
    list(fid = 4L, id = 11:12, ab = c(8, 15), r = .7))) {
    for (k in 1:2) z[[length(z) + 1L]] <- list(id = as.integer(spec$id[k]), fid = spec$fid,
      pseudo_id = as.integer(spec$id[1]), nu1 = spec$ab[1], nu2 = spec$ab[2], rho = spec$r, N = c(500L, 1000L)[k])
  }
  z
}

family_file <- function(fid) file.path(out, "families", sprintf("family_%02d.rds", fid))
qc_ratio <- function(noise, gap) if (is.finite(noise) && is.finite(gap) && gap > 0) noise / gap else Inf
classify_qc <- function(ratio) {
  if (ratio < qc_default_threshold) "completed_qc_01" else if (ratio < qc_relaxed_threshold) "completed_qc_02" else "failed_qc"
}
prep <- function(cell) {
  path <- family_file(cell$fid)
  if (file.exists(path)) {
    ans <- readRDS(path)
    if (is.null(ans$status)) {
      ans$noise_gap_ratio <- qc_ratio(ans$density_noise, ans$kl_neighbour_gap)
      ans$status <- classify_qc(ans$noise_gap_ratio)
      ans$qc_threshold_used <- if (ans$status == "completed_qc_01") qc_default_threshold else if (ans$status == "completed_qc_02") qc_relaxed_threshold else NA_real_
    }
    write_state("families", sprintf("family_%02d", cell$fid), ans$status, "Validated existing family checkpoint",
      family_id = cell$fid, qc_threshold = ans$qc_threshold_used, noise_gap_ratio = ans$noise_gap_ratio, path = path)
    return(ans)
  }
  t0 <- Sys.time()
  say("family %d: O2-KL pseudo-true search", cell$fid)
  scale <- eq(cell$rho)
  set.seed(seed(cell$pseudo_id, 1L))
  U <- gtc(L_KL, scale, cell$nu1, cell$nu2)
  a <- ld(U, S0, c(cell$nu1, cell$nu2), scale, seed(cell$pseudo_id, 20L))
  objective <- function(x) mean(a - ld(U, rep(1L, d), exp(x[2]), eq(x[1]), seed(cell$pseudo_id, 21L)))
  fit <- stats::optim(c(.5, log(6)), objective, method = "L-BFGS-B", lower = c(-.19, log(1.5)),
                      upper = c(.99, log(60)), control = list(factr = 1e7))
  if (fit$convergence || !is.finite(fit$value)) stop("O2-KL optimisation failed", call. = FALSE)
  nu <- exp(fit$par[2])
  step <- log(1.25)
  gap <- min(abs(c(objective(c(fit$par[1], log(nu) - step)), objective(c(fit$par[1], log(nu) + step))) - fit$value))
  a2 <- ld(U, S0, c(cell$nu1, cell$nu2), scale, seed(cell$pseudo_id, 22L))
  b1 <- ld(U, rep(1L, d), nu, eq(fit$par[1]), seed(cell$pseudo_id, 21L))
  b2 <- ld(U, rep(1L, d), nu, eq(fit$par[1]), seed(cell$pseudo_id, 23L))
  noise <- mean(abs((a - b1) - (a2 - b2)))
  ratio <- qc_ratio(noise, gap)
  status <- classify_qc(ratio)
  ans <- list(status = status, qc_threshold_used = if (status == "completed_qc_01") qc_default_threshold else if (status == "completed_qc_02") qc_relaxed_threshold else NA_real_,
    noise_gap_ratio = ratio, S = scale, rho = fit$par[1], nu = nu, kl = fit$value,
    density_noise = noise, kl_neighbour_gap = gap, runtime_sec = as.numeric(Sys.time() - t0, units = "secs"))
  atom(ans, path)
  if (status == "completed_qc_02") say("family %d QC RELAXED: ratio %.6g missed strict %.2f but passed fallback %.2f", cell$fid, ratio, qc_default_threshold, qc_relaxed_threshold)
  if (status == "failed_qc") say("family %d FAILED_QC: ratio %.6g is not below fallback %.2f", cell$fid, ratio, qc_relaxed_threshold)
  write_state("families", sprintf("family_%02d", cell$fid), status,
    if (status == "completed_qc_01") "Strict QC threshold passed" else if (status == "completed_qc_02") "Relaxed QC threshold used; review required" else "Relaxed QC threshold failed",
    family_id = cell$fid, qc_threshold = if (status == "failed_qc") qc_relaxed_threshold else ans$qc_threshold_used,
    noise_gap_ratio = ratio, path = path)
  ans
}

cols <- c("nu1", "nu2", "rho", "N", "hypothesis", "replicate", "seed", "statistic", "q", "score",
          "sparse_bin_rate", "threshold_version", "reject", "runtime_sec", "software", "nvmix_version")
one <- function(cell, hypothesis, replicate, family) {
  data_seed <- seed(cell$id, if (hypothesis == "H1") 60L else if (hypothesis == "H0_calibration") 90L else 91L, replicate)
  set.seed(data_seed)
  U <- if (hypothesis == "H1") gtc(cell$N, family$S, cell$nu1, cell$nu2) else tt(cell$N, eq(family$rho), family$nu)
  t0 <- Sys.time()
  value <- sum(ld(U, S0, c(cell$nu1, cell$nu2), family$S, seed(cell$id, 34L)) -
               ld(U, rep(1L, d), family$nu, eq(family$rho), seed(cell$id, 35L)))
  data.frame(nu1 = cell$nu1, nu2 = cell$nu2, rho = cell$rho, N = cell$N,
    hypothesis = if (hypothesis == "H1") "H1" else paste0("H0_O2_KL_", sub("H0_", "", hypothesis)),
    replicate = replicate, seed = data_seed, statistic = "O2_KL", q = NA_real_, score = value,
    sparse_bin_rate = NA_real_, threshold_version = "independent_null_q95_M0", reject = NA,
    runtime_sec = as.numeric(Sys.time() - t0, units = "secs"), software = paste0("R-", getRversion()),
    nvmix_version = as.character(utils::packageVersion("nvmix")))[, cols]
}

chunkfile <- function(cell, hypothesis, chunk_id) file.path(out, "chunks", sprintf("cell_%02d", cell$id), sprintf("%s_%04d.csv", hypothesis, chunk_id))
jobs <- function(cell) {
  z <- list()
  for (hypothesis in c("H0_calibration", "H0_validation", "H1")) {
    reps <- if (hypothesis == "H0_calibration") M0 else if (hypothesis == "H0_validation") R0 else R1
    for (group in split(seq_len(reps), ceiling(seq_len(reps) / chunk_n))) {
      z[[length(z) + 1L]] <- list(h = hypothesis, reps = group, k = length(z) + 1L)
    }
  }
  z
}
chunk_ok <- function(path, expected_rows, quarantine = TRUE) {
  if (!file.exists(path)) return(FALSE)
  x <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE), error = identity)
  valid <- !inherits(x, "error") && identical(names(x), cols) && nrow(x) == expected_rows && all(is.finite(x$score))
  if (!valid) {
    if (quarantine) {
      bad <- paste0(path, ".invalid-", format(Sys.time(), "%Y%m%dT%H%M%S"))
      if (!file.rename(path, bad)) unlink(path)
      say("INVALID chunk checkpoint quarantined: %s", bad)
    }
    return(FALSE)
  }
  TRUE
}
runjob <- function(job, cell, family) {
  path <- chunkfile(cell, job$h, job$k)
  if (chunk_ok(path, length(job$reps))) return(list(path = path, skip = TRUE, n = length(job$reps)))
  atomcsv(do.call(rbind, lapply(job$reps, one, cell = cell, hypothesis = job$h, family = family)), path)
  list(path = path, skip = FALSE, n = length(job$reps))
}
runjob_safe <- function(job, cell, family) tryCatch({
  ans <- runjob(job, cell, family); ans$status <- family$status; ans$job <- job; ans
}, error = function(e) list(status = "failed_operational", error = conditionMessage(e), job = job,
  path = chunkfile(cell, job$h, job$k), n = length(job$reps)))

ci <- function(k, n) unname(stats::binom.test(k, n)$conf.int)
auc <- function(a, b) { r <- rank(c(a, b)); (sum(r[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * length(b)) }
summary_cell <- function(cell) {
  expected_jobs <- jobs(cell)
  paths <- vapply(expected_jobs, function(job) chunkfile(cell, job$h, job$k), character(1))
  valid <- mapply(chunk_ok, paths, vapply(expected_jobs, function(job) length(job$reps), integer(1)), MoreArgs = list(quarantine = TRUE))
  if (!all(valid)) return(NULL)
  x <- do.call(rbind, lapply(paths, utils::read.csv, stringsAsFactors = FALSE))
  cal <- x$score[x$hypothesis == "H0_O2_KL_calibration"]
  val <- x$score[x$hypothesis == "H0_O2_KL_validation"]
  alt <- x$score[x$hypothesis == "H1"]
  if (length(cal) != M0 || length(val) != R0 || length(alt) != R1) return(NULL)
  do.call(rbind, lapply(c(.05, .10), function(alpha) {
    threshold <- stats::quantile(cal, 1 - alpha, type = 8, names = FALSE)
    si <- ci(sum(val > threshold), length(val)); pi <- ci(sum(alt > threshold), length(alt))
    data.frame(statistic = "O2_KL", q = NA_real_, o3_role = NA_character_, sparse_bin_rate = NA_real_,
      threshold_stable = TRUE, nu1 = cell$nu1, nu2 = cell$nu2, rho = cell$rho, N = cell$N,
      alpha = alpha, threshold = threshold, size = mean(val > threshold), size_lwr = si[1], size_upr = si[2],
      power = mean(alt > threshold), power_lwr = pi[1], power_upr = pi[2], auc = auc(alt, cal), runtime_sec = sum(x$runtime_sec))
  }))
}

say("=== O2-KL mode=%s anchors=%d cores=%d chunk=%d ===", mode, length(anchors), cores, chunk_n)
for (i in seq_along(anchors)) {
  cell <- anchors[[i]]
  family <- tryCatch(prep(cell), error = function(e) {
    write_state("families", sprintf("family_%02d", cell$fid), "failed_operational", conditionMessage(e), family_id = cell$fid)
    say("family %d FAILED_OPERATIONAL: %s", cell$fid, conditionMessage(e))
    list(status = "failed_operational", error = conditionMessage(e))
  })
  if (family$status %in% c("failed_qc", "failed_operational")) {
    write_state("cells", sprintf("cell_%02d", cell$id), "skipped_dependency",
      sprintf("family %d status is %s", cell$fid, family$status), family_id = cell$fid, cell_id = cell$id)
    for (job in jobs(cell)) write_state("chunks", sprintf("cell_%02d_%s_%04d", cell$id, job$h, job$k), "skipped_dependency",
      sprintf("family %d status is %s", cell$fid, family$status), family_id = cell$fid, cell_id = cell$id,
      hypothesis = job$h, chunk_id = job$k, path = chunkfile(cell, job$h, job$k))
    say("anchor %d/%d cell=%d SKIPPED_DEPENDENCY: family status=%s", i, length(anchors), cell$id, family$status)
    next
  }
  cell_jobs <- jobs(cell)
  durable <- vapply(cell_jobs, function(job) chunk_ok(chunkfile(cell, job$h, job$k), length(job$reps)), logical(1))
  for (job in cell_jobs[durable]) write_state("chunks", sprintf("cell_%02d_%s_%04d", cell$id, job$h, job$k), family$status,
    "Validated existing checkpoint", family_id = cell$fid, cell_id = cell$id, hypothesis = job$h, chunk_id = job$k,
    qc_threshold = family$qc_threshold_used, noise_gap_ratio = family$noise_gap_ratio, path = chunkfile(cell, job$h, job$k))
  pending <- cell_jobs[!durable]
  say("anchor %d/%d cell=%d N=%d: %d/%d chunks durable", i, length(anchors), cell$id, cell$N, sum(durable), length(cell_jobs))
  if (length(pending)) for (wave in split(pending, ceiling(seq_along(pending) / cores))) {
    results <- parallel::mclapply(wave, runjob_safe, cell = cell, family = family,
                                  mc.cores = min(cores, length(wave)), mc.preschedule = FALSE)
    for (result_index in seq_along(results)) {
      result <- results[[result_index]]
      if (inherits(result, "try-error") || !is.list(result)) {
        job <- wave[[result_index]]
        result <- list(status = "failed_operational", error = as.character(result), job = job,
          path = chunkfile(cell, job$h, job$k), n = length(job$reps))
      }
      job <- result$job
      state_id <- sprintf("cell_%02d_%s_%04d", cell$id, job$h, job$k)
      if (result$status == "failed_operational") {
        write_state("chunks", state_id, "failed_operational", result$error, family_id = cell$fid, cell_id = cell$id,
          hypothesis = job$h, chunk_id = job$k, path = result$path)
        say("  chunk FAILED_OPERATIONAL: %s: %s", result$path, result$error)
      } else {
        write_state("chunks", state_id, family$status, if (result$skip) "Validated existing checkpoint" else "Checkpoint written",
          family_id = cell$fid, cell_id = cell$id, hypothesis = job$h, chunk_id = job$k,
          qc_threshold = family$qc_threshold_used, noise_gap_ratio = family$noise_gap_ratio, path = result$path)
        say("  checkpoint %s (%d reps%s)", result$path, result$n, if (result$skip) " reused" else " written")
      }
    }
  }
  summary <- tryCatch(summary_cell(cell), error = function(e) { say("cell %d summary FAILED_OPERATIONAL: %s", cell$id, conditionMessage(e)); NULL })
  if (is.null(summary)) {
    write_state("cells", sprintf("cell_%02d", cell$id), "failed_operational", "One or more expected chunks are missing or invalid",
      family_id = cell$fid, cell_id = cell$id, qc_threshold = family$qc_threshold_used, noise_gap_ratio = family$noise_gap_ratio)
    say("anchor %d/%d cell=%d INCOMPLETE; later anchors will continue", i, length(anchors), cell$id)
  } else {
    summary_path <- file.path(out, "summaries", sprintf("cell_%02d.csv", cell$id))
    atomcsv(summary, summary_path)
    write_state("cells", sprintf("cell_%02d", cell$id), family$status,
      if (family$status == "completed_qc_02") "Completed using relaxed family QC threshold" else "Completed using strict family QC threshold",
      family_id = cell$fid, cell_id = cell$id, qc_threshold = family$qc_threshold_used,
      noise_gap_ratio = family$noise_gap_ratio, path = summary_path)
  }
}

family_ids <- anchors[!duplicated(vapply(anchors, function(x) x$fid, integer(1)))]
family_entries <- lapply(family_ids, function(cell) {
  path <- family_file(cell$fid)
  if (!file.exists(path)) return(NULL)
  value <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(value)) return(NULL)
  if (is.null(value$status)) {
    value$noise_gap_ratio <- qc_ratio(value$density_noise, value$kl_neighbour_gap)
    value$status <- classify_qc(value$noise_gap_ratio)
    value$qc_threshold_used <- if (value$status == "completed_qc_01") qc_default_threshold else if (value$status == "completed_qc_02") qc_relaxed_threshold else NA_real_
  }
  list(cell = cell, value = value)
})
family_entries <- Filter(Negate(is.null), family_entries)
completed_families <- Filter(function(x) x$value$status %in% c("completed_qc_01", "completed_qc_02"), family_entries)
summary_paths <- list.files(file.path(out, "summaries"), full.names = TRUE, pattern = "^cell_.*\\.csv$")
if (length(summary_paths)) atomcsv(do.call(rbind, lapply(summary_paths, utils::read.csv, stringsAsFactors = FALSE)), file.path(out, "oracle_o2kl_ceilings.csv"))
completed_cell_ids <- as.integer(sub("^cell_([0-9]+)\\.csv$", "\\1", basename(summary_paths)))
raw_paths <- unlist(lapply(completed_cell_ids, function(id) list.files(file.path(out, "chunks", sprintf("cell_%02d", id)),
  full.names = TRUE, pattern = "\\.csv$")))
if (length(raw_paths)) atomcsv(do.call(rbind, lapply(sort(raw_paths), utils::read.csv, stringsAsFactors = FALSE)), file.path(out, "oracle_raw_scores.csv"))
if (length(completed_families)) {
  atomcsv(do.call(rbind, lapply(completed_families, function(x) data.frame(comparison = "O2_KL", nu1 = x$cell$nu1, nu2 = x$cell$nu2,
    rho = x$cell$rho, nu_hat = x$value$nu, kl = x$value$kl, runtime_sec = x$value$runtime_sec, qc_status = x$value$status))), file.path(out, "oracle_o2kl_parameters.csv"))
  atomcsv(do.call(rbind, lapply(completed_families, function(x) data.frame(comparison = "O2_KL", nu1 = x$cell$nu1, nu2 = x$cell$nu2,
    rho = x$cell$rho, parameter = "rho_hat", i = NA_integer_, j = NA_integer_, value = x$value$rho, qc_status = x$value$status))), file.path(out, "oracle_o2kl_scale.csv"))
}
if (length(family_entries)) atomcsv(do.call(rbind, lapply(family_entries, function(x) data.frame(comparison = "O2_KL", family_id = x$cell$fid,
  nu1 = x$cell$nu1, nu2 = x$cell$nu2, rho = x$cell$rho, density_noise = x$value$density_noise,
  kl_neighbour_gap = x$value$kl_neighbour_gap, noise_gap_ratio = x$value$noise_gap_ratio, qc_status = x$value$status,
  qc_default_threshold = qc_default_threshold, qc_relaxed_threshold = qc_relaxed_threshold,
  qc_threshold_used = x$value$qc_threshold_used))), file.path(out, "oracle_o2kl_qc.csv"))
states <- collect_states()
atomcsv(states, file.path(out, "oracle_run_states.csv"))
complete <- nrow(states) > 0L && sum(states$scope == "cells") == length(anchors) &&
  all(states$status[states$scope == "cells"] %in% c("completed_qc_01", "completed_qc_02"))
atomcsv(data.frame(stage = "O2_KL", complete = complete, expected_cells = length(anchors), completed_cells = length(summary_paths),
  failed_qc_families = sum(states$scope == "families" & states$status == "failed_qc"),
  failed_operational = sum(states$status == "failed_operational")), file.path(out, "oracle_stage_status.csv"))
say("DONE: complete=%s; durable partial/complete outputs -> %s", complete, out)
