#!/usr/bin/env Rscript

# Cross-family, leave-one-rho-out directional weighting for the frozen strict-QC
# (nu1, nu2) = (2, 8) Oracle experiment.  This runner regenerates the existing
# datasets from their stored seeds, persists scalar pair counts/scores only, and
# never evaluates a copula density or refits O1/O2.

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(nvmix)
  library(parallel)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[[1L]] else "audit"
valid_modes <- c("audit", "smoke1", "smoke2", "smoke3", "pilot", "finalize", "all")
if (!mode %in% valid_modes) stop("Mode must be one of: ", paste(valid_modes, collapse = ", "), call. = FALSE)

find_root <- function(start = getwd()) {
  cur <- normalizePath(start, mustWork = TRUE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  if (!file.exists(file.path(cur, "THESIS_STATE.md"))) stop("Cannot locate project root", call. = FALSE)
  cur
}

project_root <- find_root()
setwd(project_root)
experiment_root <- file.path(
  "scripts", "chapter4", "v4_GTCScreening", "oracle_azure_results_20260713"
)
work_root <- file.path(experiment_root, "cross-fitted-directional-weighting")
checkpoint_root <- file.path(work_root, "checkpoints")
result_dir <- file.path(work_root, "results")
figure_dir <- file.path(work_root, "figures")
log_dir <- file.path(work_root, "logs")
smoke_dir <- file.path(work_root, "smoke")
for (p in c(checkpoint_root, result_dir, figure_dir, log_dir, smoke_dir)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

source(file.path("scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"))

q_values <- c(.60, .80)
q_keys <- c("q60", "q80")
q_index <- c(q60 = 1L, q80 = 3L)
alpha <- .05
d <- 6L
S0 <- c(1L, 1L, 1L, 2L, 2L, 2L)
pairs <- utils::combn(d, 2L)
between_mask <- S0[pairs[1L, ]] != S0[pairs[2L, ]]
chunk_size <- as.integer(Sys.getenv("CROSSFIT_CHUNK_SIZE", "100"))
if (!is.finite(chunk_size) || chunk_size < 1L) chunk_size <- 100L
default_cores <- max(1L, min(4L, parallel::detectCores(logical = TRUE) - 2L))
cores <- as.integer(Sys.getenv("CROSSFIT_CORES", as.character(default_cores)))
if (!is.finite(cores) || cores < 1L) cores <- default_cores
cores <- max(1L, min(cores, parallel::detectCores(logical = TRUE)))
bootstrap_B <- 10000L
bootstrap_seed <- 20260718L

run_log <- file.path(log_dir, "runner_internal.log")
say <- function(...) {
  msg <- sprintf(...)
  line <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), msg)
  cat(line, "\n")
  cat(line, "\n", file = run_log, append = TRUE)
}

atomic_save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".rds")
  saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}

atomic_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".csv")
  utils::write.csv(x, tmp, row.names = FALSE, na = "")
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}

ci_exact <- function(k, n) {
  if (!n) return(c(NA_real_, NA_real_))
  unname(stats::binom.test(k, n)$conf.int)
}

safe_cor <- function(x, y) {
  if (length(x) < 3L || stats::sd(x) == 0 || stats::sd(y) == 0) return(NA_real_)
  suppressWarnings(stats::cor(x, y))
}

cosine <- function(x, y) {
  den <- sqrt(sum(x^2) * sum(y^2))
  if (den <= 0) NA_real_ else sum(x * y) / den
}

auc_empirical <- function(h1, h0) {
  n1 <- length(h1); n0 <- length(h0)
  rr <- rank(c(h0, h1), ties.method = "average")
  (sum(rr[(n0 + 1L):(n0 + n1)]) - n1 * (n1 + 1) / 2) / (n0 * n1)
}

logit <- function(p) log(p / (1 - p))
expit <- function(x) stats::plogis(x)

input_paths <- c(
  manifest = file.path(experiment_root, "o1", "manifest.rds"),
  family_01 = file.path(experiment_root, "o1", "families", "family_01.rds"),
  family_02 = file.path(experiment_root, "o1", "families", "family_02.rds"),
  raw = file.path(experiment_root, "final", "oracle_raw_scores.csv"),
  q60_operating = file.path(experiment_root, "o3-decomposition", "o3_q60_component_operating_characteristics.csv")
)
if (any(!file.exists(input_paths))) {
  stop("Missing frozen input(s): ", paste(names(input_paths)[!file.exists(input_paths)], collapse = ", "), call. = FALSE)
}

manifest <- readRDS(input_paths[["manifest"]])
if (!identical(manifest$L_KL, 50000L)) stop("Unexpected L_KL", call. = FALSE)
cell_map <- bind_rows(lapply(manifest$cells, as.data.frame)) %>%
  filter(nu1 == 2, nu2 == 8, rho %in% c(.3, .7), N %in% c(500L, 1000L)) %>%
  select(cell_id = id, family_id, nu1, nu2, rho, N)
if (nrow(cell_map) != 4L || !identical(sort(unique(cell_map$family_id)), 1:2)) {
  stop("Strict primary cell map is not the frozen four-cell design", call. = FALSE)
}

families <- list(`1` = readRDS(input_paths[["family_01"]]), `2` = readRDS(input_paths[["family_02"]]))
validate_family <- function(x, label) {
  if (length(x$count_p0) < 3L || length(x$count_p1) < 3L) stop("Missing q count probabilities: ", label)
  for (idx in unname(q_index)) {
    if (!identical(dim(x$count_p0[[idx]]), c(15L, 3L)) ||
        !identical(dim(x$count_p1[[idx]]), c(15L, 3L)) ||
        max(abs(rowSums(x$count_p0[[idx]]) - 1)) > 1e-12 ||
        max(abs(rowSums(x$count_p1[[idx]]) - 1)) > 1e-12 ||
        any(x$count_p0[[idx]] <= 0) || any(x$count_p1[[idx]] <= 0)) {
      stop("Invalid count-probability matrix: ", label, call. = FALSE)
    }
  }
  TRUE
}
invisible(mapply(validate_family, families, names(families)))

raw_input <- read.csv(input_paths[["raw"]], stringsAsFactors = FALSE)
eligible_hypotheses <- c("H0_tau_calibration", "H0_tau_validation", "H1")
dataset_keys <- raw_input %>%
  filter(nu1 == 2, nu2 == 8, rho %in% c(.3, .7), hypothesis %in% eligible_hypotheses) %>%
  distinct(nu1, nu2, rho, N, hypothesis, replicate, seed) %>%
  left_join(cell_map, by = c("nu1", "nu2", "rho", "N")) %>%
  arrange(cell_id, factor(hypothesis, eligible_hypotheses), replicate) %>%
  mutate(
    donor_family_id = ifelse(family_id == 1L, 2L, 1L),
    donor_rho = ifelse(rho == .3, .7, .3),
    dataset_uid = sprintf("cell%02d_%s_rep%04d_seed%d", cell_id, hypothesis, replicate, seed)
  )
if (nrow(dataset_keys) != 20000L || anyNA(dataset_keys$family_id)) {
  stop("Expected exactly 20,000 mapped strict datasets", call. = FALSE)
}

saved_o3 <- raw_input %>%
  filter(
    nu1 == 2, nu2 == 8, rho %in% c(.3, .7), hypothesis %in% eligible_hypotheses,
    statistic == "O3_count_pseudo_lr", q %in% q_values
  ) %>%
  mutate(q_key = q_keys[match(q, q_values)]) %>%
  select(nu1, nu2, rho, N, hypothesis, replicate, seed, q_key, saved_score = score) %>%
  pivot_wider(names_from = q_key, values_from = saved_score, names_prefix = "saved_o3_")
saved_c02 <- raw_input %>%
  filter(
    nu1 == 2, nu2 == 8, rho %in% c(.3, .7), hypothesis %in% eligible_hypotheses,
    statistic %in% c("T_chi2_C02", "T_between_C02"), abs(q - .60) < 1e-12
  ) %>%
  select(nu1, nu2, rho, N, hypothesis, replicate, seed, statistic, score) %>%
  pivot_wider(names_from = statistic, values_from = score, names_prefix = "saved_")
join_keys <- c("nu1", "nu2", "rho", "N", "hypothesis", "replicate", "seed")
dataset_keys <- dataset_keys %>% left_join(saved_o3, by = join_keys) %>% left_join(saved_c02, by = join_keys)
if (anyNA(dataset_keys[c("saved_o3_q60", "saved_o3_q80", "saved_T_chi2_C02", "saved_T_between_C02")])) {
  stop("Stored reconstruction controls are incomplete", call. = FALSE)
}

get_family <- function(id) families[[as.character(id)]]

conditional_params <- function(prob) {
  s <- prob[, 1L] + prob[, 2L]
  list(s = s, r = prob[, 1L] / s)
}

# Deliberately no target-p1 argument: target H1 probabilities cannot enter a
# deployable candidate.  The returned scores depend on target H0 centering and
# donor p0/p1 only.
candidate_scores <- function(A, B, target_p0, donor_p0, donor_p1) {
  target0 <- conditional_params(target_p0)
  donor0 <- conditional_params(donor_p0)
  donor1 <- conditional_params(donor_p1)
  theta_donor <- logit(donor1$r) - logit(donor0$r)
  M <- A + B
  residual <- A - M * target0$r
  r_cf <- expit(logit(target0$r) + theta_donor)
  c(
    CF_LINEAR = sum(theta_donor * residual),
    CF_LR = sum(
      A * log(r_cf / target0$r) +
        B * log((1 - r_cf) / (1 - target0$r))
    )
  )
}

oracle_scores <- function(A, B, N, target_p0, target_p1) {
  target0 <- conditional_params(target_p0)
  target1 <- conditional_params(target_p1)
  C <- N - A - B
  dir <- A * log(target1$r / target0$r) + B * log((1 - target1$r) / (1 - target0$r))
  full <- rowSums(cbind(A, B, C) * log(target_p1 / target_p0))
  c(O3_dir_oracle = sum(dir), O3_full_control = sum(full))
}

c02_scores <- function(A, B) {
  ell <- log((A + .5) / (B + .5))
  se <- sqrt(1 / (A + .5) + 1 / (B + .5))
  z2 <- (ell / se)^2
  c(T_chi2_C02 = sum(z2), T_between_C02 = sum(z2[between_mask]))
}

folded_counts_two_q <- function(U) {
  ans <- setNames(vector("list", length(q_keys)), q_keys)
  for (qk in q_keys) {
    q <- q_values[match(qk, q_keys)]
    A <- B <- numeric(ncol(pairs))
    for (k in seq_len(ncol(pairs))) {
      ab <- folded_pair_counts(U[, pairs[1L, k]], U[, pairs[2L, k]], q = q)
      A[k] <- ab[["A"]]; B[k] <- ab[["B"]]
    }
    ans[[qk]] <- list(A = A, B = B)
  }
  ans
}

score_dataset <- function(row) {
  row <- as.list(row)
  target <- get_family(row$family_id)
  donor <- get_family(row$donor_family_id)
  set.seed(row$seed)
  U <- if (identical(row$hypothesis, "H1")) {
    nvmix::rgStudentcopula(row$N, groupings = S0, df = c(row$nu1, row$nu2), scale = target$Sigma_true)
  } else {
    nvmix::rgStudentcopula(row$N, groupings = rep(1L, d), df = target$o2$nu, scale = target$Sigma_tau)
  }
  counts <- folded_counts_two_q(U)
  out <- list(
    cell_id = row$cell_id, family_id = row$family_id, donor_family_id = row$donor_family_id,
    nu1 = row$nu1, nu2 = row$nu2, rho = row$rho, donor_rho = row$donor_rho, N = row$N,
    hypothesis = row$hypothesis, replicate = row$replicate, seed = row$seed,
    dataset_uid = row$dataset_uid, candidate_target_h1_used = FALSE,
    candidate_inputs = "target_count_p0+donor_count_p0+donor_count_p1"
  )
  for (qk in q_keys) {
    idx <- q_index[[qk]]
    A <- counts[[qk]]$A; B <- counts[[qk]]$B
    cand <- candidate_scores(A, B, target$count_p0[[idx]], donor$count_p0[[idx]], donor$count_p1[[idx]])
    ora <- oracle_scores(A, B, row$N, target$count_p0[[idx]], target$count_p1[[idx]])
    c02 <- c02_scores(A, B)
    for (k in seq_along(A)) {
      out[[sprintf("%s_A_%02d", qk, k)]] <- A[k]
      out[[sprintf("%s_B_%02d", qk, k)]] <- B[k]
    }
    for (nm in names(c(cand, ora, c02))) out[[paste0(qk, "_", nm)]] <- c(cand, ora, c02)[[nm]]
    out[[paste0(qk, "_o3_abs_diff")]] <- abs(ora[["O3_full_control"]] - row[[paste0("saved_o3_", qk)]])
    if (qk == "q60") {
      out[["q60_c02_abs_diff"]] <- abs(c02[["T_chi2_C02"]] - row$saved_T_chi2_C02)
      out[["q60_c02_between_abs_diff"]] <- abs(c02[["T_between_C02"]] - row$saved_T_between_C02)
    }
  }
  rm(U)
  as.data.frame(out, check.names = FALSE)
}

required_checkpoint_columns <- c(
  "cell_id", "family_id", "donor_family_id", "rho", "donor_rho", "N", "hypothesis",
  "replicate", "seed", "dataset_uid", "candidate_target_h1_used", "candidate_inputs",
  unlist(lapply(q_keys, function(qk) c(
    sprintf("%s_A_%02d", qk, 1:15), sprintf("%s_B_%02d", qk, 1:15),
    paste0(qk, "_", c("CF_LINEAR", "CF_LR", "O3_dir_oracle", "O3_full_control", "T_chi2_C02", "T_between_C02", "o3_abs_diff"))
  ))), "q60_c02_abs_diff", "q60_c02_between_abs_diff"
)

build_jobs <- function(keys = dataset_keys, root = checkpoint_root, chunk_n = chunk_size) {
  strata <- split(seq_len(nrow(keys)), interaction(keys$cell_id, keys$hypothesis, drop = TRUE, lex.order = TRUE))
  jobs <- list(); id <- 0L
  for (ii in strata) {
    chunks <- split(ii, ceiling(seq_along(ii) / chunk_n))
    for (chunk_id in seq_along(chunks)) {
      id <- id + 1L
      rows <- keys[chunks[[chunk_id]], , drop = FALSE]
      path <- file.path(
        root, sprintf("cell_%02d", rows$cell_id[[1L]]), rows$hypothesis[[1L]],
        sprintf("chunk_%04d.rds", chunk_id)
      )
      jobs[[id]] <- list(id = id, rows = rows, path = path, expected_uids = rows$dataset_uid)
    }
  }
  jobs
}

checkpoint_ok <- function(job, quarantine = FALSE) {
  if (!file.exists(job$path)) return(FALSE)
  x <- tryCatch(readRDS(job$path), error = identity)
  score_cols <- unlist(lapply(q_keys, function(qk) paste0(qk, "_", c(
    "CF_LINEAR", "CF_LR", "O3_dir_oracle", "O3_full_control", "T_chi2_C02", "T_between_C02"
  ))))
  valid <- !inherits(x, "error") && all(required_checkpoint_columns %in% names(x)) &&
    nrow(x) == length(job$expected_uids) &&
    identical(as.character(x$dataset_uid), as.character(job$expected_uids)) &&
    !any(x$candidate_target_h1_used) && all(is.finite(as.matrix(x[score_cols]))) &&
    max(x$q60_o3_abs_diff) < 1e-10 && max(x$q80_o3_abs_diff) < 1e-10 &&
    max(x$q60_c02_abs_diff) < 1e-10 && max(x$q60_c02_between_abs_diff) < 1e-10
  if (!valid && quarantine) {
    moved <- paste0(job$path, ".invalid-", format(Sys.time(), "%Y%m%dT%H%M%S"))
    if (!file.rename(job$path, moved)) stop("Cannot quarantine invalid checkpoint: ", job$path)
    say("INVALID CHECKPOINT quarantined: %s", moved)
  }
  valid
}

compute_job <- function(job) {
  if (checkpoint_ok(job)) return(list(skipped = TRUE, n = nrow(job$rows), elapsed = 0, path = job$path))
  t0 <- proc.time()[["elapsed"]]
  ans <- bind_rows(lapply(seq_len(nrow(job$rows)), function(i) score_dataset(job$rows[i, ])))
  atomic_save_rds(ans, job$path)
  list(skipped = FALSE, n = nrow(ans), elapsed = proc.time()[["elapsed"]] - t0, path = job$path)
}

run_jobs <- function(jobs, worker_count = cores) {
  good <- vapply(jobs, checkpoint_ok, logical(1))
  if (any(!good & file.exists(vapply(jobs, `[[`, character(1), "path")))) {
    invisible(lapply(jobs[!good], checkpoint_ok, quarantine = TRUE))
  }
  total <- length(jobs); completed <- sum(good); t0 <- proc.time()[["elapsed"]]
  say("RUN START: units=%d already_valid=%d cores=%d chunk_size=%d", total, completed, worker_count, chunk_size)
  pending <- jobs[!good]
  if (!length(pending)) {
    say("RUN DONE: %d/%d units valid; elapsed=%.1fs", completed, total, proc.time()[["elapsed"]] - t0)
    return(invisible(TRUE))
  }
  batches <- split(seq_along(pending), ceiling(seq_along(pending) / worker_count))
  for (bb in batches) {
    batch <- pending[bb]
    for (job in batch) say("UNIT START: %d/%d path=%s", completed + 1L, total, job$path)
    results <- if (worker_count > 1L && length(batch) > 1L) {
      parallel::mclapply(batch, compute_job, mc.cores = min(worker_count, length(batch)), mc.preschedule = FALSE)
    } else {
      lapply(batch, compute_job)
    }
    for (res in results) {
      completed <- completed + 1L
      say(
        "UNIT DONE: %d/%d datasets=%d unit_elapsed=%.1fs total_elapsed=%.1fs path=%s",
        completed, total, res$n, res$elapsed, proc.time()[["elapsed"]] - t0, res$path
      )
    }
  }
  if (!all(vapply(jobs, checkpoint_ok, logical(1)))) stop("Post-run checkpoint validation failed")
  say("RUN DONE: %d/%d units valid; elapsed=%.1fs", total, total, proc.time()[["elapsed"]] - t0)
  invisible(TRUE)
}

input_audit <- function() {
  coverage <- dataset_keys %>%
    count(cell_id, family_id, rho, N, hypothesis, name = "datasets") %>%
    mutate(
      expected = ifelse(hypothesis == "H0_tau_calibration", 3000L, 1000L),
      pass = datasets == expected
    )
  seed_check <- dataset_keys %>%
    group_by(cell_id) %>%
    summarise(
      cal_val_overlap = length(intersect(seed[hypothesis == "H0_tau_calibration"], seed[hypothesis == "H0_tau_validation"])),
      cal_h1_overlap = length(intersect(seed[hypothesis == "H0_tau_calibration"], seed[hypothesis == "H1"])),
      val_h1_overlap = length(intersect(seed[hypothesis == "H0_tau_validation"], seed[hypothesis == "H1"])),
      .groups = "drop"
    )
  manifest_out <- data.frame(
    input = names(input_paths), path = unname(input_paths),
    bytes = unname(file.info(input_paths)$size),
    modified_utc = format(file.info(input_paths)$mtime, tz = "UTC", usetz = TRUE),
    md5 = unname(tools::md5sum(input_paths)), stringsAsFactors = FALSE
  )
  atomic_write_csv(coverage, file.path(result_dir, "input_coverage.csv"))
  atomic_write_csv(seed_check, file.path(result_dir, "seed_audit.csv"))
  atomic_write_csv(manifest_out, file.path(result_dir, "source_manifest.csv"))
  if (!all(coverage$pass) || any(as.matrix(seed_check[-1L]) != 0)) stop("Input coverage/seed audit failed")
  invisible(list(coverage = coverage, seeds = seed_check))
}

run_smoke1 <- function() {
  say("SMOKE 1 START: 24 fixed reconstruction/algebra/leakage datasets")
  input_audit()
  keys <- dataset_keys %>% group_by(cell_id, hypothesis) %>% slice_head(n = 2L) %>% ungroup()
  ans <- bind_rows(lapply(seq_len(nrow(keys)), function(i) score_dataset(keys[i, ])))
  cf_lr_identity <- numeric(nrow(ans))
  for (i in seq_len(nrow(ans))) {
    target <- get_family(ans$family_id[i]); donor <- get_family(ans$donor_family_id[i])
    A <- as.numeric(ans[i, sprintf("q60_A_%02d", 1:15)])
    B <- as.numeric(ans[i, sprintf("q60_B_%02d", 1:15)])
    p0t <- target$count_p0[[q_index[["q60"]]]]
    p0d <- donor$count_p0[[q_index[["q60"]]]]; p1d <- donor$count_p1[[q_index[["q60"]]]]
    r0 <- conditional_params(p0t)$r
    theta <- logit(conditional_params(p1d)$r) - logit(conditional_params(p0d)$r)
    rcf <- expit(logit(r0) + theta)
    identity_score <- sum(A * theta - (A + B) * log((1 - r0) / (1 - rcf)))
    cf_lr_identity[i] <- abs(identity_score - ans$q60_CF_LR[i])
  }
  ans$cf_lr_algebra_abs_diff <- cf_lr_identity
  pass <- nrow(ans) == 24L && !any(ans$candidate_target_h1_used) &&
    max(ans$q60_o3_abs_diff) < 1e-10 && max(ans$q80_o3_abs_diff) < 1e-10 &&
    max(ans$q60_c02_abs_diff) < 1e-10 && max(ans$q60_c02_between_abs_diff) < 1e-10 &&
    max(ans$cf_lr_algebra_abs_diff) < 1e-10
  atomic_write_csv(ans, file.path(smoke_dir, "smoke1_reconstruction.csv"))
  atomic_write_csv(data.frame(
    gate = c("rows", "target_h1_leakage", "o3_q60", "o3_q80", "c02_q60", "cf_lr_algebra"),
    value = c(nrow(ans), sum(ans$candidate_target_h1_used), max(ans$q60_o3_abs_diff), max(ans$q80_o3_abs_diff), max(ans$q60_c02_abs_diff), max(ans$cf_lr_algebra_abs_diff)),
    pass = c(nrow(ans) == 24L, !any(ans$candidate_target_h1_used), max(ans$q60_o3_abs_diff) < 1e-10, max(ans$q80_o3_abs_diff) < 1e-10, max(ans$q60_c02_abs_diff) < 1e-10, max(ans$cf_lr_algebra_abs_diff) < 1e-10)
  ), file.path(smoke_dir, "smoke1_validation.csv"))
  if (!pass) stop("Smoke 1 failed")
  say("SMOKE 1 PASS: max O3 diff q60=%.3g q80=%.3g; max C02 diff=%.3g", max(ans$q60_o3_abs_diff), max(ans$q80_o3_abs_diff), max(ans$q60_c02_abs_diff))
  invisible(ans)
}

run_smoke2 <- function() {
  say("SMOKE 2 START: small bidirectional q=.60 CF_LINEAR calibration path")
  keys <- dataset_keys %>% filter(replicate <= 20L)
  ans <- bind_rows(lapply(seq_len(nrow(keys)), function(i) score_dataset(keys[i, ])))
  summ <- ans %>% group_by(cell_id, rho, donor_rho, N) %>% group_modify(function(.x, .y) {
    cal <- .x$q60_CF_LINEAR[.x$hypothesis == "H0_tau_calibration"]
    val <- .x$q60_CF_LINEAR[.x$hypothesis == "H0_tau_validation"]
    h1 <- .x$q60_CF_LINEAR[.x$hypothesis == "H1"]
    threshold <- unname(quantile(cal, .95, type = 8))
    data.frame(threshold = threshold, validation_reject = mean(val > threshold), h1_reject = mean(h1 > threshold), separation = (mean(h1) - mean(val)) / sd(val))
  }) %>% ungroup()
  pass <- nrow(ans) == 240L && all(is.finite(ans$q60_CF_LINEAR)) &&
    setequal(unique(paste(ans$rho, ans$donor_rho)), c("0.3 0.7", "0.7 0.3")) &&
    all(is.finite(summ$threshold))
  atomic_write_csv(summ, file.path(smoke_dir, "smoke2_bidirectional_summary.csv"))
  if (!pass) stop("Smoke 2 failed")
  say("SMOKE 2 PASS: cells=%d finite=%d separation_range=[%.3f, %.3f]", nrow(summ), sum(is.finite(ans$q60_CF_LINEAR)), min(summ$separation), max(summ$separation))
  invisible(ans)
}

paired_boot_ci <- function(delta, seed, B = bootstrap_B) {
  tab <- table(factor(delta, levels = c(-1, 0, 1)))
  set.seed(seed)
  draws <- stats::rmultinom(B, length(delta), prob = as.numeric(tab) / length(delta))
  d <- (draws[3L, ] - draws[1L, ]) / length(delta)
  unname(stats::quantile(d, c(.025, .975), type = 8))
}

run_smoke3 <- function() {
  say("SMOKE 3 START: CF_LR, q=.80, resume, schema, bootstrap determinism")
  keys <- dataset_keys %>%
    filter(
      (hypothesis == "H0_tau_calibration" & replicate <= 10L) |
        (hypothesis != "H0_tau_calibration" & replicate <= 5L)
    )
  smoke_cp <- file.path(smoke_dir, "checkpoints")
  jobs <- build_jobs(keys, smoke_cp, chunk_n = 20L)
  run_jobs(jobs, worker_count = min(2L, cores))
  before <- file.info(vapply(jobs, `[[`, character(1), "path"))$mtime
  run_jobs(jobs, worker_count = min(2L, cores))
  after <- file.info(vapply(jobs, `[[`, character(1), "path"))$mtime
  ans <- bind_rows(lapply(jobs, function(j) readRDS(j$path)))
  delta <- rep(c(-1, 0, 1, 1, 0), length.out = 1000L)
  ci1 <- paired_boot_ci(delta, bootstrap_seed + 3L)
  ci2 <- paired_boot_ci(delta, bootstrap_seed + 3L)
  fig_input <- ans %>% select(cell_id, rho, N, hypothesis, q60_CF_LINEAR, q60_CF_LR, q80_CF_LINEAR, q80_CF_LR)
  pass <- nrow(ans) == 80L && identical(before, after) && identical(ci1, ci2) &&
    all(required_checkpoint_columns %in% names(ans)) && all(is.finite(as.matrix(fig_input[5:8]))) &&
    !any(ans$candidate_target_h1_used)
  atomic_write_csv(fig_input, file.path(smoke_dir, "smoke3_figure_input.csv"))
  atomic_write_csv(data.frame(check = c("rows", "resume_mtime", "bootstrap_deterministic", "schema", "finite", "no_leakage"), pass = c(nrow(ans) == 80L, identical(before, after), identical(ci1, ci2), all(required_checkpoint_columns %in% names(ans)), all(is.finite(as.matrix(fig_input[5:8]))), !any(ans$candidate_target_h1_used))), file.path(smoke_dir, "smoke3_validation.csv"))
  if (!pass) stop("Smoke 3 failed")
  say("SMOKE 3 PASS: rows=%d checkpoints=%d resume_skip=TRUE bootstrap_CI=[%.3f, %.3f]", nrow(ans), length(jobs), ci1[1], ci1[2])
  invisible(ans)
}

build_raw_scores <- function(wide) {
  score_names <- c("CF_LINEAR", "CF_LR", "O3_dir_oracle", "O3_full_control", "T_chi2_C02", "T_between_C02")
  bind_rows(lapply(q_keys, function(qk) {
    wide %>%
      select(cell_id, family_id, donor_family_id, nu1, nu2, rho, donor_rho, N, hypothesis, replicate, seed, dataset_uid, candidate_target_h1_used, candidate_inputs, all_of(paste0(qk, "_", score_names))) %>%
      rename_with(~sub(paste0("^", qk, "_"), "", .x), starts_with(paste0(qk, "_"))) %>%
      pivot_longer(all_of(score_names), names_to = "statistic", values_to = "score") %>%
      mutate(
        q = q_values[match(qk, q_keys)],
        target_h1_used = statistic %in% c("O3_dir_oracle", "O3_full_control"),
        input_provenance = ifelse(target_h1_used, "target_count_p0+target_count_p1", ifelse(grepl("^CF_", statistic), candidate_inputs, "sample_pair_counts_only"))
      ) %>%
      select(-candidate_inputs)
  }))
}

template_geometry <- function(wide) {
  out <- list(); z <- 0L
  for (cell in split(wide, interaction(wide$cell_id, drop = TRUE))) {
    meta <- cell[1L, ]
    target <- get_family(meta$family_id); donor <- get_family(meta$donor_family_id)
    for (qk in q_keys) {
      idx <- q_index[[qk]]
      r0t <- conditional_params(target$count_p0[[idx]])$r
      r1t <- conditional_params(target$count_p1[[idx]])$r
      r0d <- conditional_params(donor$count_p0[[idx]])$r
      r1d <- conditional_params(donor$count_p1[[idx]])$r
      tt <- logit(r1t) - logit(r0t); td <- logit(r1d) - logit(r0d)
      cal <- cell[cell$hypothesis == "H0_tau_calibration", ]
      A <- as.matrix(cal[sprintf("%s_A_%02d", qk, 1:15)])
      B <- as.matrix(cal[sprintf("%s_B_%02d", qk, 1:15)])
      resid <- sweep(A + B, 2L, r0t, "*")
      resid <- A - resid
      Sigma0 <- stats::cov(resid)
      den <- sqrt(drop(t(td) %*% Sigma0 %*% td) * drop(t(tt) %*% Sigma0 %*% tt))
      cos_sigma <- if (is.finite(den) && den > 0) drop(t(td) %*% Sigma0 %*% tt) / den else NA_real_
      z <- z + 1L
      out[[z]] <- data.frame(
        cell_id = meta$cell_id, family_id = meta$family_id, donor_family_id = meta$donor_family_id,
        rho = meta$rho, donor_rho = meta$donor_rho, N = meta$N,
        q = q_values[match(qk, q_keys)], pair_index = 1:15,
        i = pairs[1L, ], j = pairs[2L, ], pair_label = paste0(pairs[1L, ], "-", pairs[2L, ]),
        pair_type = ifelse(between_mask, "between", "within"),
        theta_target = tt, theta_donor = td,
        sign_agree = sign(tt) == sign(td),
        cosine_all = cosine(td, tt), cosine_between = cosine(td[between_mask], tt[between_mask]),
        sign_agreement_all = mean(sign(td) == sign(tt)),
        sign_agreement_between = mean(sign(td[between_mask]) == sign(tt[between_mask])),
        cosine_sigma0 = cos_sigma, sigma0_source = "target H0_tau_calibration scalar pair-count residuals",
        stringsAsFactors = FALSE
      )
    }
  }
  bind_rows(out)
}

calibrate_and_summarise <- function(raw) {
  calibration <- raw %>%
    filter(hypothesis == "H0_tau_calibration") %>%
    group_by(cell_id, family_id, donor_family_id, rho, donor_rho, N, q, statistic) %>%
    summarise(
      n_calibration = n(), threshold = unname(quantile(score, 1 - alpha, type = 8)),
      quantile_type = 8L, alpha = alpha, .groups = "drop"
    )
  evaluated <- raw %>% left_join(calibration %>% select(cell_id, q, statistic, threshold), by = c("cell_id", "q", "statistic")) %>% mutate(reject = score > threshold)
  oracle_h1 <- evaluated %>% filter(hypothesis == "H1", statistic == "O3_dir_oracle") %>% select(cell_id, q, replicate, oracle_score = score)
  operating <- evaluated %>%
    filter(hypothesis %in% c("H0_tau_validation", "H1")) %>%
    group_by(cell_id, family_id, donor_family_id, rho, donor_rho, N, q, statistic, hypothesis, threshold) %>%
    summarise(n = n(), rejections = sum(reject), estimate = mean(reject), .groups = "drop") %>%
    rowwise() %>% mutate(ci = list(ci_exact(rejections, n)), ci_low = ci[[1]], ci_high = ci[[2]]) %>% ungroup() %>% select(-ci) %>%
    mutate(endpoint = ifelse(hypothesis == "H1", "power", "validation_size"))
  diagnostics <- evaluated %>%
    group_by(cell_id, family_id, donor_family_id, rho, donor_rho, N, q, statistic) %>%
    group_modify(function(.x, .y) {
      h0 <- .x$score[.x$hypothesis == "H0_tau_validation"]
      h1 <- .x$score[.x$hypothesis == "H1"]
      h1_rows <- .x %>% filter(hypothesis == "H1") %>% select(replicate, score)
      oo <- oracle_h1 %>% filter(cell_id == .y$cell_id, q == .y$q)
      data.frame(
        auc_h0val_h1 = auc_empirical(h1, h0),
        standardized_separation = (mean(h1) - mean(h0)) / sd(h0),
        correlation_with_oracle_h1 = safe_cor(h1_rows$score[match(oo$replicate, h1_rows$replicate)], oo$oracle_score)
      )
    }) %>% ungroup()
  operating <- operating %>% left_join(diagnostics, by = c("cell_id", "family_id", "donor_family_id", "rho", "donor_rho", "N", "q", "statistic"))
  list(calibration = calibration, evaluated = evaluated, operating = operating)
}

paired_results <- function(evaluated, operating) {
  powers <- operating %>% filter(endpoint == "power") %>% select(cell_id, q, statistic, power = estimate) %>% pivot_wider(names_from = statistic, values_from = power)
  candidates <- c("CF_LINEAR", "CF_LR")
  out <- list(); z <- 0L
  meta_rows <- evaluated %>% distinct(cell_id, family_id, donor_family_id, rho, donor_rho, N, q)
  meta_groups <- split(meta_rows, interaction(meta_rows$cell_id, meta_rows$q, drop = TRUE))
  for (meta in meta_groups) {
    cell <- evaluated %>% filter(cell_id == meta$cell_id, q == meta$q, hypothesis == "H1")
    base <- cell %>% filter(statistic == "T_chi2_C02") %>% arrange(replicate)
    pp <- powers %>% filter(cell_id == meta$cell_id, q == meta$q)
    for (candidate in candidates) {
      cand <- cell %>% filter(statistic == candidate) %>% arrange(replicate)
      if (!identical(cand$replicate, base$replicate)) stop("Paired replicate alignment failed")
      delta <- as.integer(cand$reject) - as.integer(base$reject)
      seed <- bootstrap_seed + meta$cell_id * 10000L + as.integer(round(meta$q * 100)) * 10L + match(candidate, candidates)
      ci <- paired_boot_ci(delta, seed)
      candidate_power <- pp[[candidate]]; base_power <- pp$T_chi2_C02; oracle_power <- pp$O3_dir_oracle
      z <- z + 1L
      out[[z]] <- data.frame(
        cell_id = meta$cell_id, family_id = meta$family_id, donor_family_id = meta$donor_family_id,
        rho = meta$rho, donor_rho = meta$donor_rho, N = meta$N, q = meta$q,
        candidate = candidate, n_pairs = length(delta), candidate_power = candidate_power,
        baseline_power = base_power, oracle_directional_power = oracle_power,
        paired_gain = mean(delta), paired_ci_low = ci[1], paired_ci_high = ci[2],
        discordant_candidate_only = sum(delta == 1L), discordant_baseline_only = sum(delta == -1L),
        oracle_headroom_recovery = if (abs(oracle_power - base_power) > 1e-12) (candidate_power - base_power) / (oracle_power - base_power) else NA_real_,
        bootstrap_B = bootstrap_B, bootstrap_seed = seed, stringsAsFactors = FALSE
      )
    }
  }
  bind_rows(out)
}

make_figures <- function(geometry, operating, paired, evaluated) {
  geometry_plot <- geometry %>% mutate(
    q_label = sprintf("q=%.2f", q),
    cell_label = paste0("target rho=", rho, ", N=", N)
  )
  p1 <- ggplot(geometry_plot, aes(theta_target, theta_donor, color = pair_type)) +
    geom_abline(slope = 1, intercept = 0, color = "grey55", linewidth = .4) +
    geom_point(size = 1.7, alpha = .85) +
    facet_grid(q_label ~ cell_label, scales = "free") +
    scale_color_manual(values = c(between = "#D55E00", within = "#0072B2")) +
    labs(x = "Target natural-parameter direction", y = "Donor direction", color = "Pair type") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggsave(file.path(figure_dir, "fig_template_geometry.png"), p1, width = 11, height = 6.5, dpi = 220)

  display <- c(T_chi2_C02 = "C02 all", CF_LINEAR = "CF linear", CF_LR = "CF LR", O3_dir_oracle = "Target dir. oracle")
  plot_op <- operating %>% filter(statistic %in% names(display)) %>% mutate(
    method = factor(display[statistic], levels = unname(display)),
    endpoint = ifelse(endpoint == "power", "H1 power", "Validation size"),
    q_label = sprintf("q=%.2f", q), N_label = paste0("N=", N)
  )
  p2 <- ggplot(plot_op, aes(rho, estimate, color = method, group = method)) +
    geom_hline(data = data.frame(endpoint = "Validation size", y = .05), aes(yintercept = y), inherit.aes = FALSE, linetype = 2, color = "grey45") +
    geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = .015, position = position_dodge(width = .035)) +
    geom_point(position = position_dodge(width = .035), size = 1.8) +
    facet_grid(endpoint + q_label ~ N_label, scales = "free_y") +
    scale_color_brewer(palette = "Dark2") + scale_x_continuous(breaks = c(.3, .7)) +
    labs(x = expression(rho), y = "Estimate with exact 95% interval", color = NULL) +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggsave(file.path(figure_dir, "fig_size_power.png"), p2, width = 10.5, height = 10, dpi = 220)

  pg <- paired %>% filter(candidate == "CF_LINEAR")
  plot_gain <- bind_rows(
    pg %>% transmute(rho, N, q, metric = "Paired power gain over C02", estimate = paired_gain, low = paired_ci_low, high = paired_ci_high),
    pg %>% transmute(rho, N, q, metric = "Oracle-headroom recovery", estimate = oracle_headroom_recovery, low = NA_real_, high = NA_real_)
  ) %>% mutate(q_label = sprintf("q=%.2f", q))
  p3 <- ggplot(plot_gain, aes(factor(N), estimate, color = factor(rho), group = factor(rho))) +
    geom_hline(yintercept = 0, color = "grey50") +
    geom_hline(data = data.frame(metric = c("Paired power gain over C02", "Oracle-headroom recovery"), y = c(.10, .50)), aes(yintercept = y), inherit.aes = FALSE, linetype = 2) +
    geom_errorbar(aes(ymin = low, ymax = high), width = .12, position = position_dodge(width = .25), na.rm = TRUE) +
    geom_point(position = position_dodge(width = .25), size = 2) +
    facet_grid(metric ~ q_label, scales = "free_y") +
    scale_color_brewer(palette = "Set1") + labs(x = "N", y = "Estimate", color = expression(rho)) +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggsave(file.path(figure_dir, "fig_paired_gain_headroom.png"), p3, width = 9.5, height = 6.5, dpi = 220)

  hard <- evaluated %>% filter(q == .60, rho == .3, hypothesis %in% c("H0_tau_validation", "H1"), statistic %in% c("T_chi2_C02", "CF_LINEAR", "O3_dir_oracle")) %>%
    group_by(N, statistic) %>% mutate(z_visual = (score - mean(score[hypothesis == "H0_tau_validation"])) / sd(score[hypothesis == "H0_tau_validation"])) %>% ungroup() %>%
    mutate(hypothesis = recode(hypothesis, H0_tau_validation = "H0 validation"), statistic = recode(statistic, T_chi2_C02 = "C02 all", CF_LINEAR = "CF linear", O3_dir_oracle = "Target dir. oracle"))
  p4 <- ggplot(hard, aes(z_visual, color = hypothesis, fill = hypothesis)) +
    geom_density(alpha = .12, linewidth = .7) +
    facet_grid(statistic ~ paste0("N=", N), scales = "free_y") +
    scale_color_manual(values = c("H0 validation" = "#0072B2", H1 = "#D55E00")) +
    scale_fill_manual(values = c("H0 validation" = "#0072B2", H1 = "#D55E00")) +
    coord_cartesian(xlim = c(-4, 8)) + labs(x = "Score standardized by H0-validation mean/SD", y = "Density", color = NULL, fill = NULL) +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggsave(file.path(figure_dir, "fig_hard_cell_separation.png"), p4, width = 9.5, height = 7.5, dpi = 220)
}

validation_and_verdict <- function(wide, raw, calibration, operating, paired, geometry, jobs) {
  seed_audit <- read.csv(file.path(result_dir, "seed_audit.csv"))
  expected_raw_rows <- nrow(wide) * length(q_values) * 6L
  primary_size <- operating %>% filter(q == .60, statistic == "CF_LINEAR", endpoint == "validation_size")
  low_gain <- paired %>% filter(q == .60, candidate == "CF_LINEAR", rho == .3)
  high_gain <- paired %>% filter(q == .60, candidate == "CF_LINEAR", rho == .7)
  primary_head <- paired %>% filter(q == .60, candidate == "CF_LINEAR")
  size_valid <- nrow(primary_size) == 4L && all(primary_size$estimate <= .08 & primary_size$ci_low <= .05 & primary_size$ci_high >= .05)
  low_gain_valid <- nrow(low_gain) == 2L && all(low_gain$paired_gain >= .10 & low_gain$paired_ci_low > 0)
  head_valid <- stats::median(primary_head$oracle_headroom_recovery, na.rm = TRUE) >= .50
  high_valid <- nrow(high_gain) == 2L && all(high_gain$candidate_power - high_gain$baseline_power >= -.05)

  checks <- data.frame(
    check = c(
      "dataset_coverage_20000", "checkpoint_units_complete", "checkpoint_dataset_coverage",
      "seed_disjointness", "target_h1_candidate_leakage", "finite_scores", "stored_o3_q60_reconstruction",
      "stored_o3_q80_reconstruction", "stored_c02_q60_reconstruction", "raw_score_schema_rows",
      "calibration_rows", "operating_rows", "paired_rows", "geometry_rows", "figure_files"
    ),
    value = c(
      nrow(wide), sum(vapply(jobs, checkpoint_ok, logical(1))), nrow(wide),
      sum(as.matrix(seed_audit[-1L])), sum(raw$target_h1_used & grepl("^CF_", raw$statistic)),
      sum(!is.finite(raw$score)), max(wide$q60_o3_abs_diff), max(wide$q80_o3_abs_diff),
      max(c(wide$q60_c02_abs_diff, wide$q60_c02_between_abs_diff)), nrow(raw), nrow(calibration),
      nrow(operating), nrow(paired), nrow(geometry),
      sum(file.exists(file.path(figure_dir, c("fig_template_geometry.png", "fig_size_power.png", "fig_paired_gain_headroom.png", "fig_hard_cell_separation.png"))))
    ),
    expected = c("20000", as.character(length(jobs)), "20000", "0", "0", "0", "<1e-10", "<1e-10", "<1e-10", as.character(expected_raw_rows), "48", "96", "16", "120", "4"),
    pass = c(
      nrow(wide) == 20000L, all(vapply(jobs, checkpoint_ok, logical(1))), nrow(wide) == 20000L,
      sum(as.matrix(seed_audit[-1L])) == 0, !any(raw$target_h1_used & grepl("^CF_", raw$statistic)),
      all(is.finite(raw$score)), max(wide$q60_o3_abs_diff) < 1e-10, max(wide$q80_o3_abs_diff) < 1e-10,
      max(c(wide$q60_c02_abs_diff, wide$q60_c02_between_abs_diff)) < 1e-10,
      nrow(raw) == expected_raw_rows, nrow(calibration) == 48L, nrow(operating) == 96L,
      nrow(paired) == 16L, nrow(geometry) == 120L,
      all(file.exists(file.path(figure_dir, c("fig_template_geometry.png", "fig_size_power.png", "fig_paired_gain_headroom.png", "fig_hard_cell_separation.png"))))
    ), stringsAsFactors = FALSE
  )
  blocked <- !all(checks$pass)
  if (blocked) verdict <- "BLOCKED" else if (size_valid && low_gain_valid && head_valid && high_valid) verdict <- "PASS" else if (size_valid && all(low_gain$paired_gain > 0)) verdict <- "PARTIAL" else verdict <- "FAIL"
  gates <- data.frame(
    gate = c("machine_validation", "q60_size", "q60_low_rho_gain", "q60_median_headroom", "q60_high_rho_noninferiority", "primary_verdict"),
    value = c(all(checks$pass), size_valid, low_gain_valid, stats::median(primary_head$oracle_headroom_recovery, na.rm = TRUE), high_valid, verdict),
    pass = c(all(checks$pass), size_valid, low_gain_valid, head_valid, high_valid, verdict == "PASS"),
    stringsAsFactors = FALSE
  )
  atomic_write_csv(checks, file.path(result_dir, "validation_summary.csv"))
  atomic_write_csv(gates, file.path(result_dir, "gate_summary.csv"))
  if (blocked) stop("Machine validation failed; verdict BLOCKED")
  list(verdict = verdict, gates = gates)
}

run_pilot <- function() {
  input_audit()
  jobs <- build_jobs()
  run_jobs(jobs, worker_count = cores)
}

run_finalize <- function() {
  say("FINALIZE START")
  input_audit()
  jobs <- build_jobs()
  if (!all(vapply(jobs, checkpoint_ok, logical(1)))) stop("Pilot checkpoints incomplete or invalid; run pilot first")
  wide <- bind_rows(lapply(jobs, function(j) readRDS(j$path))) %>% arrange(cell_id, factor(hypothesis, eligible_hypotheses), replicate)
  if (anyDuplicated(wide$dataset_uid) || !setequal(wide$dataset_uid, dataset_keys$dataset_uid)) stop("Merged dataset identity validation failed")
  raw <- build_raw_scores(wide)
  geometry <- template_geometry(wide)
  cs <- calibrate_and_summarise(raw)
  paired <- paired_results(cs$evaluated, cs$operating)
  atomic_write_csv(geometry, file.path(result_dir, "template_geometry.csv"))
  atomic_write_csv(raw, file.path(result_dir, "raw_scores.csv"))
  atomic_write_csv(cs$calibration, file.path(result_dir, "calibration.csv"))
  atomic_write_csv(cs$operating, file.path(result_dir, "operating_characteristics.csv"))
  atomic_write_csv(paired, file.path(result_dir, "paired_gain.csv"))
  make_figures(geometry, cs$operating, paired, cs$evaluated)
  gate <- validation_and_verdict(wide, raw, cs$calibration, cs$operating, paired, geometry, jobs)
  say("FINALIZE DONE: verdict=%s datasets=%d raw_rows=%d", gate$verdict, nrow(wide), nrow(raw))
  invisible(gate)
}

if (mode == "audit") input_audit()
if (mode %in% c("smoke1", "all")) run_smoke1()
if (mode %in% c("smoke2", "all")) run_smoke2()
if (mode %in% c("smoke3", "all")) run_smoke3()
if (mode %in% c("pilot", "all")) run_pilot()
if (mode %in% c("finalize", "all")) run_finalize()
