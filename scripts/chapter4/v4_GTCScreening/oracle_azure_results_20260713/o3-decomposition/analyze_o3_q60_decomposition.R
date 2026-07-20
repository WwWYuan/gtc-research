#!/usr/bin/env Rscript

# O3(q=.60) occupancy/directional decomposition of the existing Oracle run.
#
# Modes:
#   audit    population decomposition + deterministic reconstruction audit
#   run      resumable dataset reconstruction into atomic scalar checkpoints
#   finalize merge/validate checkpoints, calibrate, plot, and write summaries
#   all      audit, run, and finalize
#
# This script never overwrites the original Oracle raw scores, chunks, family
# checkpoints, or final CSVs. It never persists pseudo-observation matrices.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(nvmix)
  library(parallel)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[[1]] else "audit"
stopifnot(mode %in% c("audit", "run", "finalize", "all"))

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) {
    cur <- dirname(cur)
  }
  cur
}

project_root <- find_root(getwd())
if (!file.exists(file.path(project_root, "THESIS_STATE.md"))) {
  stop("Cannot locate project root containing THESIS_STATE.md", call. = FALSE)
}
setwd(project_root)

source(file.path(
  "scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"
))

result_root <- file.path(
  "scripts", "chapter4", "v4_GTCScreening",
  "oracle_azure_results_20260713"
)
out_dir <- file.path(result_root, "o3-decomposition")
checkpoint_root <- file.path(out_dir, "checkpoints")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(checkpoint_root, recursive = TRUE, showWarnings = FALSE)

q_value <- 0.60
q_index <- 1L
d <- 6L
S0 <- c(1L, 1L, 1L, 2L, 2L, 2L)
pairs <- utils::combn(d, 2L)
between_mask <- S0[pairs[1L, ]] != S0[pairs[2L, ]]
stopifnot(ncol(pairs) == 15L, sum(between_mask) == 9L)

chunk_size <- as.integer(Sys.getenv("O3_DECOMP_CHUNK_SIZE", unset = "100"))
if (!is.finite(chunk_size) || chunk_size < 1L) chunk_size <- 100L
default_cores <- max(1L, min(4L, parallel::detectCores(logical = TRUE) - 2L))
cores <- as.integer(Sys.getenv("O3_DECOMP_CORES", unset = as.character(default_cores)))
if (!is.finite(cores) || cores < 1L) cores <- default_cores
cores <- max(1L, min(cores, parallel::detectCores(logical = TRUE)))

log_path <- file.path(out_dir, "o3_q60_run.log")
say <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_path, append = TRUE)
}

atomic_write_csv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".csv")
  utils::write.csv(x, tmp, row.names = FALSE, na = "")
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}

atomic_save_rds <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".tmp-", dirname(path), fileext = ".rds")
  saveRDS(x, tmp)
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path, call. = FALSE)
}

ci_exact <- function(k, n) {
  if (!n) return(c(NA_real_, NA_real_))
  unname(stats::binom.test(k, n)$conf.int)
}

safe_divide <- function(x, y, eps = 1e-12) {
  ifelse(is.finite(y) & abs(y) > eps, x / y, NA_real_)
}

key_cols <- c(
  "evidence_tier", "nu1", "nu2", "rho", "N", "hypothesis",
  "replicate", "seed"
)
eligible_hypotheses <- c("H0_tau_calibration", "H0_tau_validation", "H1")

input_paths <- list(
  primary_raw = file.path(result_root, "final", "oracle_raw_scores.csv"),
  sensitivity_raw = file.path(result_root, "final", "oracle_sensitivity_raw_scores.csv"),
  primary_ceilings = file.path(result_root, "final", "oracle_ceilings.csv"),
  sensitivity_ceilings = file.path(result_root, "final", "oracle_sensitivity_ceilings.csv"),
  numerical_qc = file.path(result_root, "final", "oracle_numerical_qc.csv"),
  manifest = file.path(result_root, "o1", "manifest.rds"),
  runner = file.path(
    "scripts", "chapter4", "v4_GTCScreening", "oracle_azure_scripts",
    "run_oracle_o1_parallel.R"
  ),
  screening_lib = file.path(
    "scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"
  ),
  count_lib = file.path("scripts", "chapter4", "AR_Codex", "R", "ar_counts.R")
)
missing_inputs <- names(input_paths)[!vapply(input_paths, file.exists, logical(1))]
if (length(missing_inputs)) {
  stop("Missing input(s): ", paste(missing_inputs, collapse = ", "), call. = FALSE)
}

manifest <- readRDS(input_paths$manifest)
if (!identical(manifest$L_KL, 50000L)) stop("Unexpected L_KL in manifest", call. = FALSE)
cell_map <- bind_rows(lapply(manifest$cells, as.data.frame)) %>%
  select(cell_id = id, family_id, nu1, nu2, rho, N)

raw_primary <- read.csv(input_paths$primary_raw, stringsAsFactors = FALSE) %>%
  mutate(
    evidence_tier = "primary_strict_QC",
    qc_status = "completed_qc_01",
    source_raw = input_paths$primary_raw
  )
raw_sensitivity <- read.csv(input_paths$sensitivity_raw, stringsAsFactors = FALSE) %>%
  mutate(
    evidence_tier = "sensitivity_relaxed_QC",
    qc_status = "sensitivity_qc_02",
    source_raw = input_paths$sensitivity_raw
  )
raw_all <- bind_rows(raw_primary, raw_sensitivity)

dataset_keys <- raw_all %>%
  filter(hypothesis %in% eligible_hypotheses) %>%
  distinct(across(all_of(c(key_cols, "qc_status", "source_raw")))) %>%
  left_join(cell_map, by = c("nu1", "nu2", "rho", "N")) %>%
  arrange(evidence_tier, cell_id, factor(hypothesis, levels = eligible_hypotheses), replicate)

if (anyNA(dataset_keys$cell_id) || anyNA(dataset_keys$family_id)) {
  stop("Dataset keys could not be mapped to the original manifest", call. = FALSE)
}
if (nrow(dataset_keys) != 40000L) {
  stop("Expected 40,000 eligible datasets; found ", nrow(dataset_keys), call. = FALSE)
}

dataset_keys <- dataset_keys %>%
  mutate(
    dataset_uid = sprintf(
      "%s_cell%02d_%s_rep%04d_seed%d",
      evidence_tier, cell_id, hypothesis, replicate, seed
    ),
    source_checkpoint = file.path(
      result_root, "o1", "families", sprintf("family_%02d.rds", family_id)
    )
  )

saved_o3 <- raw_all %>%
  filter(
    hypothesis %in% eligible_hypotheses,
    statistic == "O3_count_pseudo_lr", abs(q - q_value) < 1e-12
  ) %>%
  select(all_of(key_cols), saved_o3_full_all = score) %>%
  distinct()

existing_scores <- raw_all %>%
  filter(
    hypothesis %in% eligible_hypotheses,
    statistic %in% c("O2_tau", "T_between_C02", "T_chi2_C02")
  ) %>%
  select(all_of(key_cols), statistic, score) %>%
  distinct() %>%
  pivot_wider(names_from = statistic, values_from = score)

dataset_keys <- dataset_keys %>%
  left_join(saved_o3, by = key_cols)
if (anyNA(dataset_keys$saved_o3_full_all)) {
  stop("Missing saved O3(q=.60) score for one or more datasets", call. = FALSE)
}

family_ids <- sort(unique(dataset_keys$family_id))
family_cache <- setNames(lapply(family_ids, function(id) {
  path <- file.path(result_root, "o1", "families", sprintf("family_%02d.rds", id))
  x <- readRDS(path)
  if (is.null(x$count_p1) || is.null(x$count_p0)) {
    stop("Eligible family lacks count probabilities: ", path, call. = FALSE)
  }
  if (length(x$count_p1) < q_index || length(x$count_p0) < q_index) {
    stop("Eligible family lacks q=.60 probability matrices: ", path, call. = FALSE)
  }
  if (!identical(dim(x$count_p1[[q_index]]), c(15L, 3L)) ||
      !identical(dim(x$count_p0[[q_index]]), c(15L, 3L))) {
    stop("Unexpected count-probability schema: ", path, call. = FALSE)
  }
  if (max(abs(rowSums(x$count_p1[[q_index]]) - 1)) > 1e-12 ||
      max(abs(rowSums(x$count_p0[[q_index]]) - 1)) > 1e-12) {
    stop("Count probabilities do not sum to one: ", path, call. = FALSE)
  }
  x
}), sprintf("%02d", family_ids))

get_family <- function(family_id) family_cache[[sprintf("%02d", family_id)]]

population_decomposition <- function() {
  family_design <- dataset_keys %>%
    distinct(evidence_tier, qc_status, family_id, nu1, nu2, rho, source_checkpoint) %>%
    arrange(evidence_tier, family_id)

  rows <- lapply(seq_len(nrow(family_design)), function(idx) {
    design <- family_design[idx, ]
    family <- get_family(design$family_id)
    p1 <- family$count_p1[[q_index]]
    p0 <- family$count_p0[[q_index]]
    s1 <- p1[, 1L] + p1[, 2L]
    s0 <- p0[, 1L] + p0[, 2L]
    r1 <- p1[, 1L] / s1
    r0 <- p0[, 1L] / s0
    bern_kl <- function(a, b) a * log(a / b) + (1 - a) * log((1 - a) / (1 - b))
    i_occ <- bern_kl(s1, s0)
    i_dir <- s1 * bern_kl(r1, r0)
    i_full <- rowSums(p1 * log(p1 / p0))
    if (max(abs(i_full - i_occ - i_dir)) > 1e-12) {
      stop("Population KL decomposition failed for family ", design$family_id, call. = FALSE)
    }
    nu_by_variable <- c(rep(design$nu1, 3L), rep(design$nu2, 3L))
    delta_r_se <- sqrt(
      r1 * (1 - r1) / pmax(manifest$L_KL * s1, 1) +
        r0 * (1 - r0) / pmax(manifest$L_KL * s0, 1)
    )
    info_eps <- 1e-10
    data.frame(
      evidence_tier = design$evidence_tier,
      qc_status = design$qc_status,
      family_id = design$family_id,
      nu1 = design$nu1,
      nu2 = design$nu2,
      rho = design$rho,
      q = q_value,
      pair_index = seq_len(ncol(pairs)),
      i = pairs[1L, ],
      j = pairs[2L, ],
      pair_label = paste0(pairs[1L, ], "-", pairs[2L, ]),
      pair_type = ifelse(between_mask, "between", "within"),
      nu_i = nu_by_variable[pairs[1L, ]],
      nu_j = nu_by_variable[pairs[2L, ]],
      pA1 = p1[, 1L], pB1 = p1[, 2L], pC1 = p1[, 3L],
      pA0 = p0[, 1L], pB0 = p0[, 2L], pC0 = p0[, 3L],
      s1 = s1, s0 = s0, r1 = r1, r0 = r0,
      delta_s = s1 - s0,
      delta_r = r1 - r0,
      delta_r_mc_se = delta_r_se,
      delta_r_mc_z = safe_divide(r1 - r0, delta_r_se),
      directional_near_zero_95mc = abs(r1 - r0) <= 1.96 * delta_r_se,
      I_occ = i_occ,
      I_dir = i_dir,
      I_full = i_full,
      occupancy_fraction = ifelse(i_full > info_eps, i_occ / i_full, NA_real_),
      directional_fraction = ifelse(i_full > info_eps, i_dir / i_full, NA_real_),
      information_fraction_epsilon = info_eps,
      N500_I_occ = 500 * i_occ,
      N500_I_dir = 500 * i_dir,
      N500_I_full = 500 * i_full,
      N1000_I_occ = 1000 * i_occ,
      N1000_I_dir = 1000 * i_dir,
      N1000_I_full = 1000 * i_full,
      source_checkpoint = design$source_checkpoint,
      stringsAsFactors = FALSE
    )
  })
  pair_info <- bind_rows(rows)

  by_scope <- bind_rows(
    pair_info %>% mutate(pair_scope = pair_type),
    pair_info %>% mutate(pair_scope = "all")
  ) %>%
    group_by(
      evidence_tier, qc_status, family_id, nu1, nu2, rho, pair_scope,
      source_checkpoint
    ) %>%
    summarise(
      n_pairs = n(),
      I_occ = sum(I_occ),
      I_dir = sum(I_dir),
      I_full = sum(I_full),
      occupancy_fraction = safe_divide(I_occ, I_full),
      directional_fraction = safe_divide(I_dir, I_full),
      mean_abs_delta_s = mean(abs(delta_s)),
      mean_abs_delta_r = mean(abs(delta_r)),
      directional_near_zero_pairs = sum(directional_near_zero_95mc),
      .groups = "drop"
    )
  cell_summary <- tidyr::crossing(by_scope, N = c(500L, 1000L)) %>%
    mutate(
      expected_O3_occ = N * I_occ,
      expected_O3_dir = N * I_dir,
      expected_O3_full = N * I_full
    ) %>%
    arrange(evidence_tier, family_id, N, factor(pair_scope, c("all", "between", "within")))

  atomic_write_csv(
    pair_info,
    file.path(out_dir, "o3_q60_population_pair_information.csv")
  )
  atomic_write_csv(
    cell_summary,
    file.path(out_dir, "o3_q60_population_cell_summary.csv")
  )
  list(pair = pair_info, cell = cell_summary)
}

folded_counts <- function(U) {
  counts <- matrix(0, ncol(pairs), 3L)
  for (k in seq_len(ncol(pairs))) {
    ab <- folded_pair_counts(U[, pairs[1L, k]], U[, pairs[2L, k]], q = q_value)
    counts[k, ] <- c(ab[["A"]], ab[["B"]], nrow(U) - sum(ab))
  }
  counts
}

score_dataset <- function(row) {
  t0 <- proc.time()[["elapsed"]]
  family <- get_family(row$family_id)
  set.seed(row$seed)
  U <- if (identical(row$hypothesis, "H1")) {
    nvmix::rgStudentcopula(
      row$N, groupings = S0, df = c(row$nu1, row$nu2), scale = family$Sigma_true
    )
  } else {
    nvmix::rgStudentcopula(
      row$N, groupings = rep(1L, d), df = family$o2$nu, scale = family$Sigma_tau
    )
  }

  counts <- folded_counts(U)
  p1 <- family$count_p1[[q_index]]
  p0 <- family$count_p0[[q_index]]
  log_ratio <- log(p1 / p0)
  full_pair <- rowSums(counts * log_ratio)
  score_A_pair <- counts[, 1L] * log_ratio[, 1L]
  score_B_pair <- counts[, 2L] * log_ratio[, 2L]
  score_C_pair <- counts[, 3L] * log_ratio[, 3L]

  s1 <- p1[, 1L] + p1[, 2L]
  s0 <- p0[, 1L] + p0[, 2L]
  r1 <- p1[, 1L] / s1
  r0 <- p0[, 1L] / s0
  M <- counts[, 1L] + counts[, 2L]
  C <- counts[, 3L]
  occ_pair <- M * log(s1 / s0) + C * log((1 - s1) / (1 - s0))
  dir_pair <- counts[, 1L] * log(r1 / r0) +
    counts[, 2L] * log((1 - r1) / (1 - r0))
  pair_decomp_error <- max(abs(full_pair - occ_pair - dir_pair))

  aggregate <- function(x, mask = rep(TRUE, length(x))) sum(x[mask])
  A_all <- aggregate(score_A_pair)
  B_all <- aggregate(score_B_pair)
  C_all <- aggregate(score_C_pair)
  A_between <- aggregate(score_A_pair, between_mask)
  B_between <- aggregate(score_B_pair, between_mask)
  C_between <- aggregate(score_C_pair, between_mask)
  gross_all <- abs(A_all) + abs(B_all) + abs(C_all)
  gross_between <- abs(A_between) + abs(B_between) + abs(C_between)

  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  sample_rho <- sin(pi * tau / 2)
  pair_sample_rho <- sample_rho[cbind(pairs[1L, ], pairs[2L, ])]
  nonfolded <- is.finite(pair_sample_rho) & pair_sample_rho < 0

  data.frame(
    evidence_tier = row$evidence_tier,
    qc_status = row$qc_status,
    cell_id = row$cell_id,
    family_id = row$family_id,
    nu1 = row$nu1,
    nu2 = row$nu2,
    rho = row$rho,
    N = row$N,
    hypothesis = row$hypothesis,
    replicate = row$replicate,
    seed = row$seed,
    dataset_uid = row$dataset_uid,
    O3_full_all = aggregate(full_pair),
    O3_occ_all = aggregate(occ_pair),
    O3_dir_all = aggregate(dir_pair),
    O3_full_between = aggregate(full_pair, between_mask),
    O3_occ_between = aggregate(occ_pair, between_mask),
    O3_dir_between = aggregate(dir_pair, between_mask),
    O3_A_all = A_all,
    O3_B_all = B_all,
    O3_C_all = C_all,
    O3_A_between = A_between,
    O3_B_between = B_between,
    O3_C_between = C_between,
    O3_cancellation_fraction_all = ifelse(gross_all > 0, 1 - abs(A_all + B_all + C_all) / gross_all, NA_real_),
    O3_cancellation_fraction_between = ifelse(gross_between > 0, 1 - abs(A_between + B_between + C_between) / gross_between, NA_real_),
    C02_nonfolded_pair_count = sum(nonfolded),
    C02_nonfolded_between_count = sum(nonfolded & between_mask),
    pair_decomposition_max_abs_error = pair_decomp_error,
    dataset_decomposition_abs_error_all = abs(aggregate(full_pair) - aggregate(occ_pair) - aggregate(dir_pair)),
    dataset_decomposition_abs_error_between = abs(
      aggregate(full_pair, between_mask) - aggregate(occ_pair, between_mask) -
        aggregate(dir_pair, between_mask)
    ),
    saved_o3_full_all = row$saved_o3_full_all,
    reconstruction_abs_difference = abs(aggregate(full_pair) - row$saved_o3_full_all),
    runtime_sec = proc.time()[["elapsed"]] - t0,
    U_bytes = as.numeric(object.size(U)),
    source_checkpoint = row$source_checkpoint,
    source_raw = row$source_raw,
    stringsAsFactors = FALSE
  )
}

checkpoint_columns <- names(score_dataset(dataset_keys[1L, ]))

build_jobs <- function() {
  strata <- split(
    seq_len(nrow(dataset_keys)),
    interaction(
      dataset_keys$evidence_tier, dataset_keys$cell_id,
      dataset_keys$hypothesis, drop = TRUE, lex.order = TRUE
    )
  )
  jobs <- list()
  job_id <- 0L
  for (indices in strata) {
    groups <- split(indices, ceiling(seq_along(indices) / chunk_size))
    for (chunk_id in seq_along(groups)) {
      job_id <- job_id + 1L
      rows <- dataset_keys[groups[[chunk_id]], ]
      path <- file.path(
        checkpoint_root, rows$evidence_tier[[1L]], sprintf("cell_%02d", rows$cell_id[[1L]]),
        rows$hypothesis[[1L]], sprintf("chunk_%04d.rds", chunk_id)
      )
      jobs[[job_id]] <- list(
        job_id = job_id,
        path = path,
        rows = rows,
        expected_uids = rows$dataset_uid
      )
    }
  }
  jobs
}

checkpoint_ok <- function(job, quarantine = FALSE) {
  if (!file.exists(job$path)) return(FALSE)
  x <- tryCatch(readRDS(job$path), error = identity)
  valid <- !inherits(x, "error") && identical(names(x), checkpoint_columns) &&
    nrow(x) == length(job$expected_uids) &&
    identical(as.character(x$dataset_uid), as.character(job$expected_uids)) &&
    all(is.finite(x$O3_full_all)) &&
    max(x$dataset_decomposition_abs_error_all) < 1e-10 &&
    max(x$reconstruction_abs_difference) < 1e-10
  if (!valid && quarantine) {
    moved <- paste0(job$path, ".invalid-", format(Sys.time(), "%Y%m%dT%H%M%S"))
    if (!file.rename(job$path, moved)) {
      stop("Invalid checkpoint cannot be quarantined: ", job$path, call. = FALSE)
    }
    say("INVALID checkpoint quarantined -> %s", moved)
  }
  valid
}

compute_job <- function(job) {
  if (checkpoint_ok(job)) {
    return(list(path = job$path, skipped = TRUE, n = nrow(job$rows), elapsed = 0))
  }
  t0 <- proc.time()[["elapsed"]]
  rows <- bind_rows(lapply(seq_len(nrow(job$rows)), function(i) score_dataset(job$rows[i, ])))
  atomic_save_rds(rows, job$path)
  list(
    path = job$path, skipped = FALSE, n = nrow(rows),
    elapsed = proc.time()[["elapsed"]] - t0
  )
}

run_audit <- function() {
  say("AUDIT START: population decomposition and deterministic dataset reconstruction")
  t0 <- proc.time()[["elapsed"]]
  pop <- population_decomposition()

  audit_keys <- dataset_keys %>%
    group_by(evidence_tier, cell_id, hypothesis) %>%
    slice_head(n = 1L) %>%
    ungroup() %>%
    arrange(evidence_tier, cell_id, factor(hypothesis, levels = eligible_hypotheses))
  audit_rows <- bind_rows(lapply(seq_len(nrow(audit_keys)), function(i) {
    say(
      "AUDIT dataset %d/%d START: cell=%02d hypothesis=%s seed=%d",
      i, nrow(audit_keys), audit_keys$cell_id[[i]], audit_keys$hypothesis[[i]],
      audit_keys$seed[[i]]
    )
    ans <- score_dataset(audit_keys[i, ])
    say(
      "AUDIT dataset %d/%d DONE: elapsed=%.3fs abs_diff=%.3g",
      i, nrow(audit_keys), ans$runtime_sec, ans$reconstruction_abs_difference
    )
    ans
  }))
  if (max(audit_rows$reconstruction_abs_difference) >= 1e-10) {
    atomic_write_csv(
      audit_rows,
      file.path(out_dir, "o3_q60_component_reconstruction_audit.csv")
    )
    stop("Reconstruction audit failed; production is blocked", call. = FALSE)
  }

  atomic_write_csv(
    audit_rows,
    file.path(out_dir, "o3_q60_component_reconstruction_audit.csv")
  )

  audit_runtime <- audit_rows %>%
    group_by(N, hypothesis) %>%
    summarise(mean_runtime_sec = mean(runtime_sec), .groups = "drop")
  workload <- dataset_keys %>% count(N, hypothesis, name = "datasets")
  benchmark <- workload %>%
    left_join(audit_runtime, by = c("N", "hypothesis")) %>%
    mutate(serial_cpu_sec = datasets * mean_runtime_sec)
  benchmark_total <- benchmark %>% summarise(
    N = NA_integer_, hypothesis = "TOTAL",
    mean_runtime_sec = weighted.mean(mean_runtime_sec, datasets),
    datasets = sum(datasets),
    serial_cpu_sec = sum(serial_cpu_sec)
  )
  benchmark <- bind_rows(benchmark, benchmark_total) %>%
    mutate(
      planned_cores = cores,
      plausible_parallel_wall_sec = serial_cpu_sec / planned_cores * 1.20,
      max_observed_U_bytes = max(audit_rows$U_bytes)
    )
  atomic_write_csv(benchmark, file.path(out_dir, "o3_q60_benchmark.csv"))

  smoke_path <- file.path(out_dir, "smoke", "atomic_checkpoint_smoke.rds")
  atomic_save_rds(audit_rows[seq_len(min(2L, nrow(audit_rows))), ], smoke_path)
  smoke_value <- readRDS(smoke_path)
  smoke_pass <- identical(names(smoke_value), checkpoint_columns) && nrow(smoke_value) == 2L
  smoke_gates <- data.frame(
    cycle = c(
      "1_population_algebra_schema", "2_seed_reconstruction",
      "3_benchmark_atomic_resume"
    ),
    status = c(
      ifelse(max(abs(pop$pair$I_full - pop$pair$I_occ - pop$pair$I_dir)) < 1e-12, "PASS", "FAIL"),
      ifelse(max(audit_rows$reconstruction_abs_difference) < 1e-10, "PASS", "FAIL"),
      ifelse(smoke_pass && all(is.finite(benchmark$serial_cpu_sec)), "PASS", "FAIL")
    ),
    evidence = c(
      sprintf("%d family-pair rows; max KL error %.3g", nrow(pop$pair), max(abs(pop$pair$I_full - pop$pair$I_occ - pop$pair$I_dir))),
      sprintf("%d unique datasets; max score difference %.3g", nrow(audit_rows), max(audit_rows$reconstruction_abs_difference)),
      sprintf("checkpoint validated; estimated serial %.1f sec", benchmark$serial_cpu_sec[benchmark$hypothesis == "TOTAL"])
    ),
    stringsAsFactors = FALSE
  )
  atomic_write_csv(smoke_gates, file.path(out_dir, "o3_q60_smoke_gate_summary.csv"))
  if (!all(smoke_gates$status == "PASS")) stop("One or more smoke gates failed", call. = FALSE)
  say(
    "AUDIT DONE: max reconstruction diff=%.3g estimated serial=%.1fs wall(%d cores)=%.1fs elapsed=%.1fs",
    max(audit_rows$reconstruction_abs_difference),
    benchmark$serial_cpu_sec[benchmark$hypothesis == "TOTAL"], cores,
    benchmark$plausible_parallel_wall_sec[benchmark$hypothesis == "TOTAL"],
    proc.time()[["elapsed"]] - t0
  )
}

run_production <- function() {
  smoke_path <- file.path(out_dir, "o3_q60_smoke_gate_summary.csv")
  if (!file.exists(smoke_path)) stop("Run audit before production", call. = FALSE)
  smoke <- read.csv(smoke_path, stringsAsFactors = FALSE)
  if (!nrow(smoke) || any(smoke$status != "PASS")) {
    stop("Smoke gates have not all passed", call. = FALSE)
  }

  jobs <- build_jobs()
  valid <- vapply(jobs, checkpoint_ok, logical(1))
  pending <- jobs[!valid]
  completed <- sum(valid)
  say(
    "PRODUCTION START: datasets=%d chunks=%d durable=%d pending=%d cores=%d chunk_size=%d checkpoint_root=%s",
    nrow(dataset_keys), length(jobs), completed, length(pending), cores,
    chunk_size, checkpoint_root
  )
  if (!length(pending)) {
    say("PRODUCTION DONE: all %d checkpoints already validated", length(jobs))
    return(invisible(TRUE))
  }

  waves <- split(pending, ceiling(seq_along(pending) / cores))
  run_t0 <- proc.time()[["elapsed"]]
  for (wave in waves) {
    for (job in wave) {
      say(
        "CHUNK START %d/%d: rows=%d checkpoint=%s",
        job$job_id, length(jobs), nrow(job$rows), job$path
      )
    }
    got <- parallel::mclapply(
      wave,
      function(job) tryCatch(compute_job(job), error = identity),
      mc.cores = min(cores, length(wave)), mc.preschedule = FALSE
    )
    for (i in seq_along(got)) {
      ans <- got[[i]]
      job <- wave[[i]]
      if (inherits(ans, "error")) {
        say("CHUNK FAIL %d/%d: %s", job$job_id, length(jobs), conditionMessage(ans))
        stop("Production chunk failed; checkpoints remain resumable", call. = FALSE)
      }
      if (!checkpoint_ok(job, quarantine = TRUE)) {
        say("CHUNK FAIL %d/%d: written checkpoint did not validate", job$job_id, length(jobs))
        stop("Production checkpoint validation failed", call. = FALSE)
      }
      completed <- completed + 1L
      say(
        "CHUNK DONE %d/%d completed=%d/%d rows=%d elapsed=%.2fs checkpoint=%s",
        job$job_id, length(jobs), completed, length(jobs), ans$n, ans$elapsed,
        ans$path
      )
    }
  }
  say(
    "PRODUCTION DONE: completed=%d/%d elapsed=%.1fs checkpoint_root=%s",
    completed, length(jobs), proc.time()[["elapsed"]] - run_t0, checkpoint_root
  )
}

read_all_checkpoints <- function() {
  jobs <- build_jobs()
  valid <- vapply(jobs, checkpoint_ok, logical(1))
  if (!all(valid)) {
    stop("Cannot finalize: ", sum(!valid), " checkpoint(s) missing or invalid", call. = FALSE)
  }
  bind_rows(lapply(jobs, function(job) readRDS(job$path)))
}

calibration_table <- function(component_rows) {
  component_rows %>%
    filter(calibratable, hypothesis == "H0_tau_calibration") %>%
    group_by(evidence_tier, qc_status, nu1, nu2, rho, N, statistic) %>%
    summarise(
      alpha = 0.05,
      threshold = unname(stats::quantile(score, 0.95, names = FALSE, type = 8)),
      n_calibration = n(),
      split_half_threshold_1 = unname(stats::quantile(
        score[seq_len(floor(n() / 2))], 0.95, names = FALSE, type = 8
      )),
      split_half_threshold_2 = unname(stats::quantile(
        score[(floor(n() / 2) + 1L):n()], 0.95, names = FALSE, type = 8
      )),
      threshold_quantile_type = 8L,
      rejection_rule = "score > threshold",
      .groups = "drop"
    ) %>%
    mutate(
      split_half_relative_difference = abs(split_half_threshold_1 - split_half_threshold_2) /
        pmax(1, abs((split_half_threshold_1 + split_half_threshold_2) / 2)),
      threshold_stable_15pct = split_half_relative_difference <= 0.15
    )
}

operating_characteristics <- function(component_rows) {
  component_rows %>%
    filter(calibratable) %>%
    group_by(
      evidence_tier, qc_status, nu1, nu2, rho, N, statistic, component,
      pair_scope, threshold
    ) %>%
    summarise(
      calibration_n = sum(hypothesis == "H0_tau_calibration"),
      validation_n = sum(hypothesis == "H0_tau_validation"),
      validation_rejections = sum(reject[hypothesis == "H0_tau_validation"]),
      size = validation_rejections / validation_n,
      size_lwr = ci_exact(validation_rejections, validation_n)[1L],
      size_upr = ci_exact(validation_rejections, validation_n)[2L],
      h1_n = sum(hypothesis == "H1"),
      h1_rejections = sum(reject[hypothesis == "H1"]),
      power = h1_rejections / h1_n,
      power_lwr = ci_exact(h1_rejections, h1_n)[1L],
      power_upr = ci_exact(h1_rejections, h1_n)[2L],
      .groups = "drop"
    ) %>%
    arrange(evidence_tier, nu1, nu2, rho, N, statistic)
}

paired_power_table <- function(component_rows) {
  comparisons <- data.frame(
    comparison = c(
      "O2_tau_minus_O3_full_all",
      "O3_full_all_minus_O3_occ_all",
      "O3_full_all_minus_O3_dir_all",
      "O3_dir_all_minus_O3_dir_between",
      "O3_dir_between_minus_T_between_C02",
      "T_between_C02_minus_T_chi2_C02"
    ),
    statistic_a = c(
      "O2_tau", "O3_full_all", "O3_full_all", "O3_dir_all",
      "O3_dir_between", "T_between_C02"
    ),
    statistic_b = c(
      "O3_full_all", "O3_occ_all", "O3_dir_all", "O3_dir_between",
      "T_between_C02", "T_chi2_C02"
    ),
    stringsAsFactors = FALSE
  )

  h1 <- component_rows %>%
    filter(hypothesis == "H1", calibratable) %>%
    select(all_of(key_cols), statistic, reject) %>%
    distinct()
  out <- list()
  k <- 0L
  for (idx in seq_len(nrow(comparisons))) {
    cmp <- comparisons[idx, ]
    wide <- h1 %>%
      filter(statistic %in% c(cmp$statistic_a, cmp$statistic_b)) %>%
      pivot_wider(names_from = statistic, values_from = reject)
    for (cell in split(wide, interaction(wide$evidence_tier, wide$nu1, wide$nu2, wide$rho, wide$N, drop = TRUE))) {
      a <- as.logical(cell[[cmp$statistic_a]])
      b <- as.logical(cell[[cmp$statistic_b]])
      diff <- as.numeric(a) - as.numeric(b)
      n10 <- sum(a & !b)
      n01 <- sum(!a & b)
      se <- stats::sd(diff) / sqrt(length(diff))
      k <- k + 1L
      out[[k]] <- data.frame(
        evidence_tier = cell$evidence_tier[[1L]],
        nu1 = cell$nu1[[1L]], nu2 = cell$nu2[[1L]], rho = cell$rho[[1L]],
        N = cell$N[[1L]], comparison = cmp$comparison,
        statistic_a = cmp$statistic_a, statistic_b = cmp$statistic_b,
        h1_n = length(diff), n11 = sum(a & b), n10 = n10, n01 = n01,
        n00 = sum(!a & !b),
        power_a = mean(a), power_b = mean(b),
        paired_power_difference = mean(diff),
        difference_lwr = max(-1, mean(diff) - 1.96 * se),
        difference_upr = min(1, mean(diff) + 1.96 * se),
        difference_ci_method = "paired Bernoulli normal 95% CI",
        mcnemar_exact_p = if (n10 + n01) stats::binom.test(n10, n10 + n01, p = 0.5)$p.value else 1,
        stringsAsFactors = FALSE
      )
    }
  }
  bind_rows(out) %>% arrange(evidence_tier, nu1, nu2, rho, N, comparison)
}

make_figures <- function(pair_info, population_cells, op, attribution) {
  evidence_labels <- c(
    primary_strict_QC = "Primary: strict QC",
    sensitivity_relaxed_QC = "Sensitivity: relaxed QC"
  )
  component_labels <- c(I_occ = "Occupancy", I_dir = "Directional")
  pop_plot <- population_cells %>%
    filter(pair_scope %in% c("within", "between")) %>%
    select(evidence_tier, nu1, nu2, rho, pair_scope, I_occ, I_dir) %>%
    distinct() %>%
    pivot_longer(c(I_occ, I_dir), names_to = "component", values_to = "information") %>%
    mutate(
      family = sprintf("(%g,%g), rho=%.1f", nu1, nu2, rho),
      component = factor(component, levels = c("I_occ", "I_dir"), labels = component_labels),
      evidence_tier = factor(evidence_tier, levels = names(evidence_labels), labels = evidence_labels),
      panel = paste(evidence_tier, pair_scope, sep = " | ")
    )
  p1 <- ggplot(pop_plot, aes(family, information, fill = component)) +
    geom_col(position = "stack", colour = "white", linewidth = 0.2) +
    facet_wrap(~panel, scales = "free", ncol = 2) +
    scale_fill_manual(values = c(Occupancy = "#4477AA", Directional = "#EE6677")) +
    labs(x = NULL, y = "Summed checkpoint-implied KL", fill = "O3 component") +
    theme_minimal(base_size = 11) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  ggsave(
    file.path(out_dir, "fig_o3_q60_information_decomposition.png"), p1,
    width = 12, height = 6.5, dpi = 300
  )

  directional_plot <- pair_info %>%
    mutate(
      family = sprintf("(%g,%g), rho=%.1f", nu1, nu2, rho),
      pair_order = factor(pair_label, levels = rev(unique(pair_label))),
      evidence_tier = factor(evidence_tier, levels = names(evidence_labels), labels = evidence_labels),
      panel = paste(evidence_tier, family, sep = " | ")
    )
  p2 <- ggplot(
    directional_plot,
    aes(directional_fraction, pair_order, colour = delta_r, shape = pair_type)
  ) +
    geom_vline(xintercept = 0.5, linetype = "dotted", colour = "grey60") +
    geom_point(size = 2.2) +
    facet_wrap(~panel, ncol = 2, scales = "free_y") +
    scale_colour_gradient2(low = "#2166AC", mid = "grey80", high = "#B2182B", midpoint = 0) +
    labs(
      x = "Directional fraction of pairwise O3 information", y = "Family and pair",
      colour = expression(Delta*r), shape = "Pair type"
    ) +
    theme_minimal(base_size = 10)
  ggsave(
    file.path(out_dir, "fig_o3_q60_directional_fraction.png"), p2,
    width = 15, height = 10, dpi = 300, limitsize = FALSE
  )

  display_stats <- c(
    "O3_full_all", "O3_occ_all", "O3_dir_all", "O3_dir_between",
    "T_between_C02", "T_chi2_C02"
  )
  op_plot <- op %>%
    filter(statistic %in% display_stats) %>%
    select(
      evidence_tier, nu1, nu2, rho, N, statistic,
      size, size_lwr, size_upr, power, power_lwr, power_upr
    ) %>%
    pivot_longer(
      c(size, power), names_to = "outcome", values_to = "estimate"
    ) %>%
    mutate(
      lwr = ifelse(outcome == "size", size_lwr, power_lwr),
      upr = ifelse(outcome == "size", size_upr, power_upr),
      family = sprintf("(%g,%g), rho=%.1f", nu1, nu2, rho),
      evidence_tier = factor(evidence_tier, levels = names(evidence_labels), labels = evidence_labels),
      statistic = factor(statistic, levels = display_stats),
      outcome = factor(outcome, levels = c("size", "power"), labels = c("Validation size", "H1 power"))
    )
  p3 <- ggplot(op_plot, aes(statistic, estimate, colour = factor(N))) +
    geom_hline(data = data.frame(outcome = factor("Validation size", levels = levels(op_plot$outcome))),
      aes(yintercept = 0.05), linetype = "dashed", colour = "grey45", inherit.aes = FALSE) +
    geom_hline(data = data.frame(outcome = factor("H1 power", levels = levels(op_plot$outcome))),
      aes(yintercept = 0.90), linetype = "dotted", colour = "grey55", inherit.aes = FALSE) +
    geom_errorbar(aes(ymin = lwr, ymax = upr), width = 0.12, position = position_dodge(width = 0.25)) +
    geom_point(position = position_dodge(width = 0.25), size = 1.8) +
    facet_grid(evidence_tier + family ~ outcome, scales = "free_y") +
    labs(x = NULL, y = "Probability", colour = "N") +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(
    file.path(out_dir, "fig_o3_q60_component_power.png"), p3,
    width = 13, height = 13, dpi = 300, limitsize = FALSE
  )

  ladder_stats <- c(
    "O2_tau", "O3_full_all", "O3_occ_all", "O3_dir_all",
    "O3_dir_between", "T_between_C02", "T_chi2_C02"
  )
  ladder_plot <- op %>%
    filter(statistic %in% ladder_stats) %>%
    mutate(
      x = match(statistic, ladder_stats),
      family = sprintf("%s (%g,%g), rho=%.1f, N=%d",
        ifelse(evidence_tier == "primary_strict_QC", "Primary", "Sensitivity"),
        nu1, nu2, rho, N),
      branch = ifelse(statistic == "O3_occ_all", "occupancy branch", "directional path")
    )
  segments <- bind_rows(
    data.frame(from = c(1, 2, 2, 4, 5, 6), to = c(2, 3, 4, 5, 6, 7),
      edge = c("main", "branch", "main", "main", "main", "main")))
  ladder_wide <- ladder_plot %>% select(evidence_tier, nu1, nu2, rho, N, family, statistic, power) %>%
    pivot_wider(names_from = statistic, values_from = power)
  seg_rows <- bind_rows(lapply(seq_len(nrow(ladder_wide)), function(i) {
    values <- as.numeric(unlist(ladder_wide[i, ladder_stats], use.names = FALSE))
    data.frame(
      family = ladder_wide$family[[i]],
      x = segments$from, xend = segments$to,
      y = values[segments$from], yend = values[segments$to],
      edge = segments$edge
    )
  }))
  p4 <- ggplot(ladder_plot, aes(x, power, colour = branch)) +
    geom_segment(
      data = seg_rows,
      aes(x = x, xend = xend, y = y, yend = yend, linetype = edge),
      inherit.aes = FALSE, colour = "grey55"
    ) +
    geom_point(size = 2.2) +
    facet_wrap(~family, ncol = 2) +
    scale_x_continuous(breaks = seq_along(ladder_stats), labels = c(
      "O2", "O3 full", "O3 occ", "O3 dir", "Dir between", "T-between", "C02"
    )) +
    scale_y_continuous(limits = c(0, 1)) +
    scale_colour_manual(values = c("occupancy branch" = "#4477AA", "directional path" = "#CC6677")) +
    scale_linetype_manual(values = c(main = "solid", branch = "dashed")) +
    labs(
      x = NULL, y = "Statistic-specific calibrated power",
      colour = NULL, linetype = NULL,
      caption = "Segments organize information transformations; they do not assert monotone power. Every point uses its own H0 calibration."
    ) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
  ggsave(
    file.path(out_dir, "fig_o3_q60_extended_information_ladder.png"), p4,
    width = 13, height = 15, dpi = 300, limitsize = FALSE
  )
}

write_source_manifest <- function() {
  script_path <- file.path(out_dir, "analyze_o3_q60_decomposition.R")
  family_paths <- file.path(
    result_root, "o1", "families", sprintf("family_%02d.rds", family_ids)
  )
  paths <- c(unlist(input_paths), family_paths, script_path)
  roles <- c(
    names(input_paths), paste0("eligible_family_", family_ids), "decomposition_runner"
  )
  info <- file.info(paths)
  source_manifest <- data.frame(
    role = roles,
    path = paths,
    size_bytes = info$size,
    modified_at = format(info$mtime, tz = "UTC", usetz = TRUE),
    md5 = unname(tools::md5sum(paths)),
    R_version = as.character(getRversion()),
    nvmix_version = as.character(utils::packageVersion("nvmix")),
    q = q_value,
    pair_order = "utils::combn(6,2)",
    probability_columns = "A,B,C",
    probability_list_index = q_index,
    RNG_kind = paste(RNGkind(), collapse = "/"),
    threshold_rule = "quantile(type=8, p=.95); reject score > threshold",
    stringsAsFactors = FALSE
  )
  atomic_write_csv(source_manifest, file.path(out_dir, "o3_q60_source_manifest.csv"))
}

run_finalize <- function() {
  say("FINALIZE START: merge scalar checkpoints, calibrate, validate, and plot")
  t0 <- proc.time()[["elapsed"]]
  pop <- population_decomposition()
  reconstructed <- read_all_checkpoints()
  if (nrow(reconstructed) != nrow(dataset_keys)) {
    stop("Merged checkpoint row count does not match dataset keys", call. = FALSE)
  }
  if (anyDuplicated(reconstructed$dataset_uid)) stop("Duplicate dataset checkpoint rows", call. = FALSE)

  existing_wide <- existing_scores %>%
    rename(
      existing_O2_tau = O2_tau,
      existing_T_between_C02 = T_between_C02,
      existing_T_chi2_C02 = T_chi2_C02
    )
  wide <- reconstructed %>% left_join(existing_wide, by = key_cols)
  if (anyNA(wide$existing_O2_tau) || anyNA(wide$existing_T_between_C02) ||
      anyNA(wide$existing_T_chi2_C02)) {
    stop("Missing existing comparator score after join", call. = FALSE)
  }

  stat_defs <- data.frame(
    score_column = c(
      "existing_O2_tau", "O3_full_all", "O3_occ_all", "O3_dir_all",
      "O3_full_between", "O3_occ_between", "O3_dir_between",
      "existing_T_between_C02", "existing_T_chi2_C02",
      "O3_A_all", "O3_B_all", "O3_C_all", "O3_A_between", "O3_B_between",
      "O3_C_between", "O3_cancellation_fraction_all",
      "O3_cancellation_fraction_between", "C02_nonfolded_pair_count",
      "C02_nonfolded_between_count"
    ),
    statistic = c(
      "O2_tau", "O3_full_all", "O3_occ_all", "O3_dir_all",
      "O3_full_between", "O3_occ_between", "O3_dir_between",
      "T_between_C02", "T_chi2_C02",
      "O3_A_all", "O3_B_all", "O3_C_all", "O3_A_between", "O3_B_between",
      "O3_C_between", "O3_cancellation_fraction_all",
      "O3_cancellation_fraction_between", "C02_nonfolded_pair_count",
      "C02_nonfolded_between_count"
    ),
    component = c(
      "full_data", "full", "occupancy", "directional", "full", "occupancy",
      "directional", "directional_z2", "directional_z2", "raw_A", "raw_B",
      "raw_C", "raw_A", "raw_B", "raw_C", "cancellation", "cancellation",
      "region_audit", "region_audit"
    ),
    pair_scope = c(
      "full_data", "all", "all", "all", "between", "between", "between",
      "between", "all", "all", "all", "all", "between", "between", "between",
      "all", "between", "all", "between"
    ),
    calibratable = c(rep(TRUE, 9L), rep(FALSE, 10L)),
    stringsAsFactors = FALSE
  )

  component_rows <- wide %>%
    select(
      all_of(key_cols), qc_status, cell_id, family_id, source_checkpoint,
      source_raw, all_of(stat_defs$score_column)
    ) %>%
    pivot_longer(
      all_of(stat_defs$score_column), names_to = "score_column", values_to = "score"
    ) %>%
    left_join(stat_defs, by = "score_column")

  calibration <- calibration_table(component_rows)
  component_rows <- component_rows %>%
    left_join(
      calibration %>% select(evidence_tier, nu1, nu2, rho, N, statistic, threshold),
      by = c("evidence_tier", "nu1", "nu2", "rho", "N", "statistic")
    ) %>%
    mutate(
      threshold = ifelse(calibratable, threshold, NA_real_),
      reject = ifelse(calibratable, score > threshold, NA),
      threshold_version = ifelse(
        calibratable, "independent_H0_tau_q95_type8", NA_character_
      ),
      source_provenance = ifelse(
        grepl("^O3_", statistic) | grepl("^C02_nonfolded", statistic),
        paste0("deterministic seed reconstruction; ", source_checkpoint),
        source_raw
      )
    ) %>%
    select(
      evidence_tier, qc_status, cell_id, family_id, nu1, nu2, rho, N,
      hypothesis, replicate, seed, statistic, component, score, threshold,
      reject, pair_scope, calibratable, threshold_version, source_checkpoint,
      source_provenance
    ) %>%
    arrange(
      evidence_tier, cell_id, factor(hypothesis, levels = eligible_hypotheses),
      replicate, statistic
    )

  op <- operating_characteristics(component_rows)
  paired <- paired_power_table(component_rows)

  cancellation <- wide %>%
    group_by(evidence_tier, qc_status, nu1, nu2, rho, N, hypothesis) %>%
    summarise(
      datasets = n(),
      mean_A_all = mean(O3_A_all),
      mean_B_all = mean(O3_B_all),
      mean_C_all = mean(O3_C_all),
      mean_full_all = mean(O3_full_all),
      A_C_opposite_sign_rate = mean(sign(O3_A_all) != sign(O3_C_all)),
      B_C_opposite_sign_rate = mean(sign(O3_B_all) != sign(O3_C_all)),
      median_cancellation_fraction_all = median(O3_cancellation_fraction_all, na.rm = TRUE),
      mean_cancellation_fraction_all = mean(O3_cancellation_fraction_all, na.rm = TRUE),
      mean_A_between = mean(O3_A_between),
      mean_B_between = mean(O3_B_between),
      mean_C_between = mean(O3_C_between),
      mean_full_between = mean(O3_full_between),
      median_cancellation_fraction_between = median(O3_cancellation_fraction_between, na.rm = TRUE),
      mean_cancellation_fraction_between = mean(O3_cancellation_fraction_between, na.rm = TRUE),
      .groups = "drop"
    )

  attribution <- op %>%
    select(evidence_tier, qc_status, nu1, nu2, rho, N, statistic, power) %>%
    pivot_wider(names_from = statistic, values_from = power) %>%
    mutate(
      O2_to_O3_full_loss = O2_tau - O3_full_all,
      directional_increment_over_occupancy = O3_full_all - O3_occ_all,
      occupancy_removal_loss = O3_full_all - O3_dir_all,
      between_selection_loss = O3_dir_all - O3_dir_between,
      pair_specific_LR_to_z2_loss = O3_dir_between - T_between_C02,
      within_pair_dilution = T_between_C02 - T_chi2_C02
    )

  expected_observed <- bind_rows(
    wide %>%
      filter(hypothesis == "H1") %>%
      group_by(evidence_tier, qc_status, family_id, nu1, nu2, rho, N) %>%
      summarise(
        observed_O3_occ = mean(O3_occ_all),
        observed_O3_dir = mean(O3_dir_all),
        observed_O3_full = mean(O3_full_all),
        .groups = "drop"
      ) %>% mutate(pair_scope = "all"),
    wide %>%
      filter(hypothesis == "H1") %>%
      group_by(evidence_tier, qc_status, family_id, nu1, nu2, rho, N) %>%
      summarise(
        observed_O3_occ = mean(O3_occ_between),
        observed_O3_dir = mean(O3_dir_between),
        observed_O3_full = mean(O3_full_between),
        .groups = "drop"
      ) %>% mutate(pair_scope = "between")
  ) %>%
    left_join(
      pop$cell %>% select(
        evidence_tier, family_id, nu1, nu2, rho, N, pair_scope,
        expected_O3_occ, expected_O3_dir, expected_O3_full
      ),
      by = c("evidence_tier", "family_id", "nu1", "nu2", "rho", "N", "pair_scope")
    ) %>%
    mutate(
      observed_minus_checkpoint_expected_occ = observed_O3_occ - expected_O3_occ,
      observed_minus_checkpoint_expected_dir = observed_O3_dir - expected_O3_dir,
      observed_minus_checkpoint_expected_full = observed_O3_full - expected_O3_full
    ) %>%
    arrange(evidence_tier, family_id, N, factor(pair_scope, c("all", "between")))

  atomic_write_csv(
    component_rows,
    file.path(out_dir, "o3_q60_dataset_components.csv")
  )
  atomic_write_csv(
    calibration,
    file.path(out_dir, "o3_q60_component_calibration.csv")
  )
  atomic_write_csv(
    op,
    file.path(out_dir, "o3_q60_component_operating_characteristics.csv")
  )
  atomic_write_csv(
    paired,
    file.path(out_dir, "o3_q60_component_paired_power.csv")
  )
  atomic_write_csv(
    cancellation,
    file.path(out_dir, "o3_q60_cancellation_summary.csv")
  )
  atomic_write_csv(
    attribution,
    file.path(out_dir, "o3_q60_information_loss_attribution.csv")
  )
  atomic_write_csv(
    expected_observed,
    file.path(out_dir, "o3_q60_expected_observed_score_summary.csv")
  )

  make_figures(pop$pair, pop$cell, op, attribution)
  write_source_manifest()

  cal_seeds <- dataset_keys %>% filter(hypothesis == "H0_tau_calibration") %>% pull(seed)
  val_seeds <- dataset_keys %>% filter(hypothesis == "H0_tau_validation") %>% pull(seed)
  overlap <- intersect(cal_seeds, val_seeds)
  validation <- data.frame(
    check = c(
      "eligible_dataset_count", "checkpoint_dataset_count", "population_KL_decomposition",
      "dataset_all_decomposition", "dataset_between_decomposition",
      "full_score_reconstruction", "calibration_validation_seed_disjoint",
      "all_scores_finite", "component_calibration_rows", "operating_characteristic_rows",
      "pairwise_power_rows", "C02_nonfolded_pairs"
    ),
    value = c(
      nrow(dataset_keys), nrow(wide),
      max(abs(pop$pair$I_full - pop$pair$I_occ - pop$pair$I_dir)),
      max(wide$dataset_decomposition_abs_error_all),
      max(wide$dataset_decomposition_abs_error_between),
      max(wide$reconstruction_abs_difference),
      length(overlap),
      sum(!is.finite(component_rows$score)),
      nrow(calibration), nrow(op), nrow(paired),
      sum(wide$C02_nonfolded_pair_count)
    ),
    criterion = c(
      "40000", "40000", "<1e-10", "<1e-10", "<1e-10", "<1e-10",
      "0", "0", "72", "72", "48", "descriptive audit"
    ),
    status = c(
      ifelse(nrow(dataset_keys) == 40000L, "PASS", "FAIL"),
      ifelse(nrow(wide) == 40000L, "PASS", "FAIL"),
      ifelse(max(abs(pop$pair$I_full - pop$pair$I_occ - pop$pair$I_dir)) < 1e-10, "PASS", "FAIL"),
      ifelse(max(wide$dataset_decomposition_abs_error_all) < 1e-10, "PASS", "FAIL"),
      ifelse(max(wide$dataset_decomposition_abs_error_between) < 1e-10, "PASS", "FAIL"),
      ifelse(max(wide$reconstruction_abs_difference) < 1e-10, "PASS", "FAIL"),
      ifelse(!length(overlap), "PASS", "FAIL"),
      ifelse(all(is.finite(component_rows$score)), "PASS", "FAIL"),
      ifelse(nrow(calibration) == 72L, "PASS", "FAIL"),
      ifelse(nrow(op) == 72L, "PASS", "FAIL"),
      ifelse(nrow(paired) == 48L, "PASS", "FAIL"),
      "INFO"
    ),
    stringsAsFactors = FALSE
  )
  atomic_write_csv(validation, file.path(out_dir, "o3_q60_validation_summary.csv"))
  if (any(validation$status == "FAIL")) stop("Final validation failed", call. = FALSE)

  say(
    "FINALIZE DONE: components=%d calibration=%d operating=%d paired=%d max_reconstruction_diff=%.3g elapsed=%.1fs",
    nrow(component_rows), nrow(calibration), nrow(op), nrow(paired),
    max(wide$reconstruction_abs_difference), proc.time()[["elapsed"]] - t0
  )
}

if (mode %in% c("audit", "all")) run_audit()
if (mode %in% c("run", "all")) run_production()
if (mode %in% c("finalize", "all")) run_finalize()
