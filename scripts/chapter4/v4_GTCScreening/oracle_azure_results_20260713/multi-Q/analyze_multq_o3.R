#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

required_packages <- c("dplyr", "tidyr", "ggplot2")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing required package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

find_root <- function(start = getwd()) {
  cur <- normalizePath(start, mustWork = TRUE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  if (!file.exists(file.path(cur, "THESIS_STATE.md"))) stop("Could not locate project root.", call. = FALSE)
  cur
}

project_root <- find_root()
experiment_root <- file.path(
  project_root, "scripts", "chapter4", "v4_GTCScreening",
  "oracle_azure_results_20260713"
)
input_root <- file.path(experiment_root, "final")
output_root <- file.path(experiment_root, "multi-Q")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

primary_path <- file.path(input_root, "oracle_raw_scores.csv")
sensitivity_path <- file.path(input_root, "oracle_sensitivity_raw_scores.csv")
primary_ceiling_path <- file.path(input_root, "oracle_ceilings.csv")
sensitivity_ceiling_path <- file.path(input_root, "oracle_sensitivity_ceilings.csv")
q_values <- c(.60, .75, .80)
q_names <- c("q60", "q75", "q80")
q_display <- c(q60 = "q=.60", q75 = "q=.75", q80 = "q=.80")
alpha <- .05
bootstrap_reps <- 10000L
analysis_seed <- 20260717L

log_msg <- function(fmt, ...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(fmt, ...)))
}

write_csv <- function(x, name) {
  path <- file.path(output_root, name)
  write.csv(x, path, row.names = FALSE, na = "")
  log_msg("wrote %s (%d rows)", path, nrow(x))
  path
}

ci_exact <- function(k, n, conf.level = .95) {
  ci <- stats::binom.test(k, n, conf.level = conf.level)$conf.int
  c(lwr = unname(ci[1]), upr = unname(ci[2]))
}

auc_of <- function(alt, null) {
  ranks <- rank(c(null, alt), ties.method = "average")
  n0 <- length(null)
  n1 <- length(alt)
  (sum(ranks[(n0 + 1L):(n0 + n1)]) - n1 * (n1 + 1) / 2) / (n0 * n1)
}

upper_p_new <- function(x, calibration) {
  n <- length(calibration)
  count_less <- findInterval(x, sort(calibration), left.open = TRUE)
  (1 + n - count_less) / (n + 1)
}

upper_p_loo <- function(calibration) {
  n <- length(calibration)
  min_rank <- rank(calibration, ties.method = "min")
  (1 + n - min_rank) / n
}

multiq_scores <- function(calibration, evaluation = NULL) {
  stopifnot(all(q_names %in% names(calibration)))
  if (is.null(evaluation)) {
    p <- vapply(q_names, function(nm) upper_p_loo(calibration[[nm]]), numeric(nrow(calibration)))
  } else {
    p <- vapply(q_names, function(nm) upper_p_new(evaluation[[nm]], calibration[[nm]]), numeric(nrow(evaluation)))
  }
  colnames(p) <- q_names
  list(p = p, score = -log(apply(p, 1, min)))
}

threshold_stability <- function(calibration) {
  h <- floor(nrow(calibration) / 2)
  halves <- list(calibration[seq_len(h), , drop = FALSE], calibration[(h + 1L):nrow(calibration), , drop = FALSE])
  thresholds <- vapply(halves, function(z) {
    stats::quantile(multiq_scores(z)$score, 1 - alpha, names = FALSE, type = 8)
  }, numeric(1))
  rel_diff <- abs(diff(thresholds)) / max(1, abs(mean(thresholds)))
  list(first = thresholds[1], second = thresholds[2], rel_diff = unname(rel_diff), stable = rel_diff <= .15)
}

bootstrap_delta <- function(delta, B, seed) {
  counts <- table(factor(delta, levels = c(-1, 0, 1)))
  set.seed(seed)
  boot_counts <- stats::rmultinom(B, length(delta), prob = as.numeric(counts) / length(delta))
  boot_delta <- (boot_counts[3, ] - boot_counts[1, ]) / length(delta)
  stats::quantile(boot_delta, c(.025, .975), names = FALSE, type = 8)
}

bootstrap_best_envelope <- function(reject_matrix, B, seed) {
  stopifnot(identical(colnames(reject_matrix), c("multi_q", q_names)))
  patterns <- apply(reject_matrix, 1, function(z) paste0(as.integer(z), collapse = ""))
  pattern_levels <- unique(patterns)
  pattern_matrix <- do.call(rbind, strsplit(pattern_levels, "", fixed = TRUE))
  storage.mode(pattern_matrix) <- "numeric"
  pattern_counts <- tabulate(match(patterns, pattern_levels), nbins = length(pattern_levels))
  set.seed(seed)
  boot_counts <- stats::rmultinom(B, nrow(reject_matrix), prob = pattern_counts / nrow(reject_matrix))
  method_power <- t(pattern_matrix) %*% boot_counts / nrow(reject_matrix)
  delta <- method_power[1, ] - apply(method_power[-1, , drop = FALSE], 2, max)
  stats::quantile(delta, c(.025, .975), names = FALSE, type = 8)
}

read_o3 <- function(path, evidence_tier) {
  if (!file.exists(path)) stop("Missing input: ", path, call. = FALSE)
  log_msg("reading %s", path)
  x <- read.csv(path, stringsAsFactors = FALSE)
  required <- c("nu1", "nu2", "rho", "N", "hypothesis", "replicate", "seed", "statistic", "q", "score")
  missing <- setdiff(required, names(x))
  if (length(missing)) stop(basename(path), " missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  x <- x %>%
    filter(
      statistic == "O3_count_pseudo_lr",
      q %in% q_values,
      hypothesis %in% c("H0_tau_calibration", "H0_tau_validation", "H1")
    ) %>%
    mutate(
      evidence_tier = evidence_tier,
      q_name = q_names[match(q, q_values)]
    )
  if (!nrow(x)) stop("No target O3 rows in ", path, call. = FALSE)
  x
}

primary <- read_o3(primary_path, "primary_strict_QC")
sensitivity <- read_o3(sensitivity_path, "sensitivity_relaxed_QC")
raw <- bind_rows(primary, sensitivity)

key_cols <- c("evidence_tier", "nu1", "nu2", "rho", "N", "hypothesis", "replicate", "seed", "q_name")
if (anyDuplicated(raw[key_cols])) stop("Duplicate dataset/q keys detected.", call. = FALSE)
if (any(!is.finite(raw$score))) stop("Non-finite target O3 scores detected.", call. = FALSE)

cell_vars <- c("evidence_tier", "nu1", "nu2", "rho", "N")
raw <- raw %>%
  mutate(
    cell_id = sprintf("nu%d_%d_rho%s_N%d", nu1, nu2, format(rho, trim = TRUE), N),
    cell_label = sprintf("(%d,%d), rho=%.1f, N=%d", nu1, nu2, rho, N)
  )

coverage <- raw %>%
  group_by(across(all_of(c(cell_vars, "cell_id", "cell_label", "hypothesis", "q_name")))) %>%
  summarise(
    rows = n(), unique_replicates = n_distinct(replicate), unique_seeds = n_distinct(seed),
    min_replicate = min(replicate), max_replicate = max(replicate),
    finite_scores = all(is.finite(score)), .groups = "drop"
  )

expected_n <- c(H0_tau_calibration = 3000L, H0_tau_validation = 1000L, H1 = 1000L)
coverage$expected_rows <- unname(expected_n[coverage$hypothesis])
coverage$coverage_pass <- with(coverage,
  rows == expected_rows & unique_replicates == expected_rows & unique_seeds == expected_rows &
    min_replicate == 1L & max_replicate == expected_rows & finite_scores)
if (!all(coverage$coverage_pass)) stop("Input coverage audit failed; inspect o3_multq_input_audit.csv.", call. = FALSE)

dataset_q_counts <- raw %>%
  group_by(across(all_of(c(cell_vars, "hypothesis", "replicate", "seed")))) %>%
  summarise(n_q = n_distinct(q_name), .groups = "drop")
if (any(dataset_q_counts$n_q != length(q_values))) stop("At least one dataset lacks a complete three-q profile.", call. = FALSE)

source_manifest <- data.frame(
  evidence_tier = c("primary_strict_QC", "sensitivity_relaxed_QC"),
  source_file = c(primary_path, sensitivity_path),
  file_size_bytes = unname(file.info(c(primary_path, sensitivity_path))$size),
  modified_at = format(file.info(c(primary_path, sensitivity_path))$mtime, tz = "UTC", usetz = TRUE),
  md5 = unname(tools::md5sum(c(primary_path, sensitivity_path))),
  stringsAsFactors = FALSE
)

audit_out <- coverage %>%
  left_join(source_manifest %>% select(evidence_tier, source_file, md5), by = "evidence_tier")
write_csv(audit_out, "o3_multq_input_audit.csv")
write_csv(source_manifest, "o3_multq_source_manifest.csv")

wide_scores <- function(x) {
  x %>%
    select(all_of(c(cell_vars, "cell_id", "cell_label", "hypothesis", "replicate", "seed", "q_name", "score"))) %>%
    pivot_wider(names_from = q_name, values_from = score) %>%
    arrange(replicate)
}

cell_groups <- split(raw, interaction(raw$evidence_tier, raw$nu1, raw$nu2, raw$rho, raw$N, drop = TRUE))
cell_summary_list <- list()
paired_list <- list()
best_list <- list()
correlation_list <- list()
contribution_list <- list()
overlap_list <- list()
calibration_qc_list <- list()

for (cell_index in seq_along(cell_groups)) {
  cell <- cell_groups[[cell_index]]
  cell_meta <- cell[1, c(cell_vars, "cell_id", "cell_label")]
  log_msg("cell %d/%d start: %s [%s]", cell_index, length(cell_groups), cell_meta$cell_label, cell_meta$evidence_tier)

  cal <- wide_scores(filter(cell, hypothesis == "H0_tau_calibration"))
  val <- wide_scores(filter(cell, hypothesis == "H0_tau_validation"))
  alt <- wide_scores(filter(cell, hypothesis == "H1"))
  if (!identical(nrow(cal), 3000L) || !identical(nrow(val), 1000L) || !identical(nrow(alt), 1000L)) {
    stop("Unexpected sample counts in ", cell_meta$cell_label, call. = FALSE)
  }
  if (anyNA(cal[q_names]) || anyNA(val[q_names]) || anyNA(alt[q_names])) {
    stop("Incomplete wide q profile in ", cell_meta$cell_label, call. = FALSE)
  }

  mq_cal <- multiq_scores(cal)
  mq_val <- multiq_scores(cal, val)
  mq_alt <- multiq_scores(cal, alt)
  mq_threshold <- unname(quantile(mq_cal$score, 1 - alpha, names = FALSE, type = 8))
  stability <- threshold_stability(cal)

  thresholds <- vapply(q_names, function(nm) {
    unname(quantile(cal[[nm]], 1 - alpha, names = FALSE, type = 8))
  }, numeric(1))

  reject_val <- cbind(
    multi_q = mq_val$score > mq_threshold,
    vapply(q_names, function(nm) val[[nm]] > thresholds[[nm]], logical(nrow(val)))
  )
  reject_alt <- cbind(
    multi_q = mq_alt$score > mq_threshold,
    vapply(q_names, function(nm) alt[[nm]] > thresholds[[nm]], logical(nrow(alt)))
  )
  colnames(reject_val) <- colnames(reject_alt) <- c("multi_q", q_names)

  method_keys <- c("multi_q", q_names)
  method_labels <- c(multi_q = "Adaptive Multi-Q O3", q60 = "O3(q=.60)", q75 = "O3(q=.75)", q80 = "O3(q=.80)")
  method_thresholds <- c(multi_q = mq_threshold, thresholds)
  method_auc <- c(
    multi_q = auc_of(mq_alt$score, mq_cal$score),
    vapply(q_names, function(nm) auc_of(alt[[nm]], cal[[nm]]), numeric(1))
  )

  for (method_key in method_keys) {
    size_k <- sum(reject_val[, method_key])
    power_k <- sum(reject_alt[, method_key])
    size_ci <- ci_exact(size_k, nrow(val))
    power_ci <- ci_exact(power_k, nrow(alt))
    cell_summary_list[[length(cell_summary_list) + 1L]] <- cbind(
      cell_meta,
      data.frame(
        method_key = method_key,
        method = method_labels[[method_key]],
        threshold = method_thresholds[[method_key]],
        calibration_n = nrow(cal), validation_n = nrow(val), h1_n = nrow(alt),
        size = size_k / nrow(val), size_lwr = size_ci[["lwr"]], size_upr = size_ci[["upr"]],
        power = power_k / nrow(alt), power_lwr = power_ci[["lwr"]], power_upr = power_ci[["upr"]],
        auc = method_auc[[method_key]],
        stringsAsFactors = FALSE
      )
    )
  }

  calibration_qc_list[[length(calibration_qc_list) + 1L]] <- cbind(
    cell_meta,
    data.frame(
      multiq_threshold = mq_threshold,
      split1_threshold = stability$first,
      split2_threshold = stability$second,
      split_relative_difference = stability$rel_diff,
      threshold_stable_15pct = stability$stable,
      calibration_rejection_rate = mean(mq_cal$score > mq_threshold),
      min_marginal_p = min(c(mq_cal$p, mq_val$p, mq_alt$p)),
      max_marginal_p = max(c(mq_cal$p, mq_val$p, mq_alt$p)),
      stringsAsFactors = FALSE
    )
  )

  for (q_index in seq_along(q_names)) {
    nm <- q_names[[q_index]]
    delta <- as.integer(reject_alt[, "multi_q"]) - as.integer(reject_alt[, nm])
    delta_ci <- bootstrap_delta(delta, bootstrap_reps, analysis_seed + cell_index * 100L + q_index)
    mq_only <- sum(reject_alt[, "multi_q"] & !reject_alt[, nm])
    q_only <- sum(!reject_alt[, "multi_q"] & reject_alt[, nm])
    discordant <- mq_only + q_only
    mcnemar_p <- if (discordant) {
      stats::binom.test(mq_only, discordant, p = .5, alternative = "greater")$p.value
    } else {
      1
    }
    paired_list[[length(paired_list) + 1L]] <- cbind(
      cell_meta,
      data.frame(
        comparator = q_display[[nm]], comparator_key = nm,
        multiq_power = mean(reject_alt[, "multi_q"]),
        comparator_power = mean(reject_alt[, nm]),
        paired_power_difference = mean(delta),
        difference_lwr = delta_ci[1], difference_upr = delta_ci[2],
        multiq_only_rejections = mq_only, comparator_only_rejections = q_only,
        discordant_pairs = discordant, one_sided_mcnemar_p = mcnemar_p,
        bootstrap_reps = bootstrap_reps,
        stringsAsFactors = FALSE
      )
    )
  }

  single_power <- colMeans(reject_alt[, q_names, drop = FALSE])
  best_q <- names(which.max(single_power))
  envelope_ci <- bootstrap_best_envelope(
    reject_alt[, c("multi_q", q_names), drop = FALSE],
    bootstrap_reps,
    analysis_seed + cell_index * 100L + 99L
  )
  best_list[[length(best_list) + 1L]] <- cbind(
    cell_meta,
    data.frame(
      best_single_q = q_display[[best_q]],
      multiq_power = mean(reject_alt[, "multi_q"]),
      best_single_power = max(single_power),
      paired_power_difference = mean(reject_alt[, "multi_q"]) - max(single_power),
      difference_lwr = envelope_ci[1], difference_upr = envelope_ci[2],
      bootstrap_reps = bootstrap_reps,
      bootstrap_reselects_best_q = TRUE,
      stringsAsFactors = FALSE
    )
  )

  for (population in c("H0_tau_calibration", "H1")) {
    z <- if (population == "H0_tau_calibration") cal else alt
    corr <- cor(z[q_names], method = "spearman")
    pairs <- combn(q_names, 2, simplify = FALSE)
    for (pair in pairs) {
      correlation_list[[length(correlation_list) + 1L]] <- cbind(
        cell_meta,
        data.frame(
          population = population,
          q1 = q_display[[pair[1]]], q2 = q_display[[pair[2]]],
          spearman_correlation = corr[pair[1], pair[2]],
          n = nrow(z),
          stringsAsFactors = FALSE
        )
      )
    }
  }

  row_min_p <- apply(mq_alt$p, 1, min)
  winner <- sweep(mq_alt$p, 1, row_min_p, FUN = "==")
  winner_weight <- winner / rowSums(winner)
  for (nm in q_names) {
    adaptive_rejections <- sum(reject_alt[, "multi_q"])
    contribution_list[[length(contribution_list) + 1L]] <- cbind(
      cell_meta,
      data.frame(
        q = q_display[[nm]],
        winner_share_all_h1 = mean(winner_weight[, nm]),
        winner_share_adaptive_rejections = if (adaptive_rejections) {
          sum(winner_weight[reject_alt[, "multi_q"], nm]) / adaptive_rejections
        } else {
          NA_real_
        },
        unique_single_rejection_rate = mean(reject_alt[, nm] & rowSums(reject_alt[, q_names, drop = FALSE]) == 1L),
        single_rejection_rate = mean(reject_alt[, nm]),
        adaptive_rejections = adaptive_rejections,
        h1_n = nrow(alt),
        stringsAsFactors = FALSE
      )
    )
  }

  pattern <- apply(reject_alt[, q_names, drop = FALSE], 1, function(z) {
    paste0(q_display, "=", as.integer(z), collapse = "; ")
  })
  overlap <- as.data.frame(table(pattern), stringsAsFactors = FALSE)
  names(overlap) <- c("single_q_rejection_pattern", "count")
  overlap$share <- overlap$count / nrow(alt)
  overlap_list[[length(overlap_list) + 1L]] <- cbind(cell_meta[rep(1, nrow(overlap)), ], overlap)

  log_msg("cell %d/%d complete: %s", cell_index, length(cell_groups), cell_meta$cell_label)
}

cell_summary <- bind_rows(cell_summary_list)
paired_power <- bind_rows(paired_list)
best_single <- bind_rows(best_list)
correlations <- bind_rows(correlation_list)
q_contribution <- bind_rows(contribution_list)
rejection_overlap <- bind_rows(overlap_list)
calibration_qc <- bind_rows(calibration_qc_list)

read_single_q_ceiling <- function(path, evidence_tier) {
  x <- read.csv(path, stringsAsFactors = FALSE)
  x %>%
    filter(
      statistic == "O3_count_pseudo_lr", q %in% q_values,
      abs(alpha - .05) < 1e-12
    ) %>%
    transmute(
      evidence_tier = evidence_tier, nu1, nu2, rho, N,
      method_key = q_names[match(q, q_values)],
      stored_threshold = threshold, stored_size = size, stored_power = power
    )
}

stored_single_q <- bind_rows(
  read_single_q_ceiling(primary_ceiling_path, "primary_strict_QC"),
  read_single_q_ceiling(sensitivity_ceiling_path, "sensitivity_relaxed_QC")
)
single_q_crosscheck <- cell_summary %>%
  filter(method_key %in% q_names) %>%
  select(evidence_tier, nu1, nu2, rho, N, method_key,
         recomputed_threshold = threshold, recomputed_size = size, recomputed_power = power) %>%
  left_join(stored_single_q, by = c("evidence_tier", "nu1", "nu2", "rho", "N", "method_key")) %>%
  mutate(
    threshold_difference = recomputed_threshold - stored_threshold,
    size_difference = recomputed_size - stored_size,
    power_difference = recomputed_power - stored_power,
    crosscheck_pass = abs(threshold_difference) < 1e-10 &
      abs(size_difference) < 1e-12 & abs(power_difference) < 1e-12
  )
if (nrow(single_q_crosscheck) != 24L || anyNA(single_q_crosscheck$crosscheck_pass) ||
    !all(single_q_crosscheck$crosscheck_pass)) {
  stop("Single-q cross-check against stored oracle ceilings failed.", call. = FALSE)
}

multiq_summary <- cell_summary %>%
  filter(method_key == "multi_q") %>%
  select(all_of(c(cell_vars, "cell_id", "cell_label")), multiq_threshold = threshold,
         size, size_lwr, size_upr, multiq_power = power, multiq_power_lwr = power_lwr,
         multiq_power_upr = power_upr, multiq_auc = auc) %>%
  left_join(
    best_single %>% select(
      all_of(c(cell_vars, "cell_id", "cell_label")), best_single_q,
      best_single_power, paired_power_difference, difference_lwr, difference_upr,
      bootstrap_reps, bootstrap_reselects_best_q
    ),
    by = c(cell_vars, "cell_id", "cell_label")
  ) %>%
  left_join(
    calibration_qc %>% select(all_of(c(cell_vars, "cell_id", "cell_label")), threshold_stable_15pct),
    by = c(cell_vars, "cell_id", "cell_label")
  ) %>%
  mutate(
    validation_size_pass = size_lwr <= alpha,
    significant_gain_vs_best = difference_lwr > 0,
    material_gain_010_vs_best = paired_power_difference >= .10 & difference_lwr > 0,
    material_loss_005_possible = difference_lwr < -.05
  )

primary_decision <- multiq_summary %>% filter(evidence_tier == "primary_strict_QC")
primary_size_pass <- all(primary_decision$validation_size_pass)
primary_threshold_stable <- all(primary_decision$threshold_stable_15pct)
n_significant <- sum(primary_decision$significant_gain_vs_best)
n_material <- sum(primary_decision$material_gain_010_vs_best)
n_possible_harm <- sum(primary_decision$material_loss_005_possible)
fresh_seed_gate <- primary_size_pass && primary_threshold_stable && n_material >= 2L && n_possible_harm == 0L
gate_verdict <- if (!primary_size_pass) {
  "FAIL_VALIDATION_SIZE"
} else if (!primary_threshold_stable) {
  "FAIL_THRESHOLD_STABILITY"
} else if (fresh_seed_gate) {
  "PASS_DESIGN_FRESH_CONFIRMATORY_EXPERIMENT"
} else {
  "FAIL_NO_MATERIAL_GAIN_OVER_BEST_SINGLE_Q"
}

gate_summary <- data.frame(
  alpha = alpha,
  q_set = "0.60|0.75|0.80",
  primary_cells = nrow(primary_decision),
  primary_validation_size_pass_all = primary_size_pass,
  primary_threshold_stable_all = primary_threshold_stable,
  primary_significant_gain_cells = n_significant,
  primary_material_gain_010_cells = n_material,
  primary_possible_material_loss_005_cells = n_possible_harm,
  fresh_seed_gate = fresh_seed_gate,
  verdict = gate_verdict,
  interpretation = if (fresh_seed_gate) {
    "Adaptive Multi-Q O3 warrants a fresh-seed confirmatory design under the predeclared materiality gate."
  } else {
    "Within q={.60,.75,.80} and the available strict-QC cells, adaptive q selection did not recover material power beyond the best single q."
  },
  claim_limit = paste(
    "Exploratory reuse of existing H1 results; primary inference covers only (2,8), rho={.3,.7}, N={500,1000}.",
    "Sensitivity cells use relaxed numerical QC and do not enter the gate."
  ),
  generated_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  R_version = paste0("R-", getRversion()),
  stringsAsFactors = FALSE
)

operating_summary <- multiq_summary %>%
  mutate(
    evidence_label = recode(
      evidence_tier,
      primary_strict_QC = "Primary: strict QC",
      sensitivity_relaxed_QC = "Sensitivity: relaxed QC"
    ),
    q_set = "q={.60,.75,.80}",
    size_gate = ifelse(validation_size_pass, "PASS", "FAIL")
  ) %>%
  transmute(
    evidence_tier, evidence_label, cell_id, cell_label, nu1, nu2, rho, N, q_set,
    validation_n = 1000L,
    validation_size = size, validation_size_lwr = size_lwr, validation_size_upr = size_upr,
    size_gate, h1_n = 1000L,
    power = multiq_power, power_lwr = multiq_power_lwr, power_upr = multiq_power_upr,
    best_single_q, best_single_power,
    paired_power_difference, difference_lwr, difference_upr,
    threshold_stable_15pct
  ) %>%
  arrange(factor(evidence_tier, levels = c("primary_strict_QC", "sensitivity_relaxed_QC")), rho, N)

write_csv(cell_summary, "o3_multq_cell_summary.csv")
write_csv(paired_power, "o3_multq_paired_power.csv")
write_csv(best_single, "o3_multq_best_single_envelope.csv")
write_csv(correlations, "o3_multq_correlations.csv")
write_csv(q_contribution, "o3_multq_q_contribution.csv")
write_csv(rejection_overlap, "o3_multq_rejection_overlap.csv")
write_csv(calibration_qc, "o3_multq_calibration_qc.csv")
write_csv(single_q_crosscheck, "o3_multq_single_q_crosscheck.csv")
write_csv(multiq_summary, "o3_multq_decision_cells.csv")
write_csv(gate_summary, "o3_multq_gate_summary.csv")
write_csv(operating_summary, "o3_multq_primary_sensitivity_summary.csv")

palette <- c(
  "Adaptive Multi-Q O3" = "#222222",
  "O3(q=.60)" = "#4477AA",
  "O3(q=.75)" = "#CCBB44",
  "O3(q=.80)" = "#EE7733"
)
q_palette <- c("q=.60" = "#4477AA", "q=.75" = "#CCBB44", "q=.80" = "#EE7733")

cell_levels <- operating_summary %>%
  arrange(factor(evidence_tier, levels = c("primary_strict_QC", "sensitivity_relaxed_QC")), rho, N) %>%
  pull(cell_label) %>%
  unique()

overview_plot_data <- bind_rows(
  operating_summary %>%
    transmute(
      evidence_label, cell_label,
      metric = "Validation size", estimate = validation_size,
      interval_lwr = validation_size_lwr, interval_upr = validation_size_upr
    ),
  operating_summary %>%
    transmute(
      evidence_label, cell_label,
      metric = "H1 power", estimate = power,
      interval_lwr = power_lwr, interval_upr = power_upr
    )
) %>%
  mutate(
    evidence_label = factor(
      evidence_label,
      levels = c("Primary: strict QC", "Sensitivity: relaxed QC")
    ),
    metric = factor(metric, levels = c("Validation size", "H1 power")),
    cell_label = factor(cell_label, levels = rev(cell_levels)),
    estimate_label = sprintf("%.3f", estimate)
  )

overview_references <- data.frame(
  metric = factor(c("Validation size", "H1 power"), levels = levels(overview_plot_data$metric)),
  reference = c(.05, .90)
)

plot_overview <- ggplot(overview_plot_data, aes(x = estimate, y = cell_label)) +
  geom_vline(
    data = overview_references,
    aes(xintercept = reference),
    inherit.aes = FALSE,
    linetype = "dashed", colour = "grey45", linewidth = .5
  ) +
  geom_errorbar(
    aes(xmin = interval_lwr, xmax = interval_upr),
    orientation = "y", width = .16, colour = "#4477AA", linewidth = .65
  ) +
  geom_point(shape = 21, size = 2.7, stroke = .55, fill = "white", colour = "#222222") +
  geom_text(aes(label = estimate_label), hjust = -.35, size = 3, colour = "#222222") +
  facet_grid(evidence_label ~ metric, scales = "free", space = "free_y") +
  scale_x_continuous(
    labels = function(x) sprintf("%.2f", x),
    expand = expansion(mult = c(.02, .18))
  ) +
  labs(
    title = "Adaptive Multi-Q O3 size and power by evidence tier",
    subtitle = paste(
      "q={.60,.75,.80}; 1,000 independent H0_tau validation and 1,000 paired H1 replicates per cell;",
      "bars are exact binomial 95% intervals"
    ),
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 9),
    panel.spacing = grid::unit(.8, "lines")
  )

ggsave(
  file.path(output_root, "fig_multq_primary_sensitivity_overview.png"),
  plot_overview, width = 11, height = 7.5, dpi = 220, bg = "white"
)

plot_power <- cell_summary %>%
  mutate(method = factor(method, levels = names(palette))) %>%
  ggplot(aes(x = power, y = method, colour = method, shape = method)) +
  geom_vline(xintercept = .90, linetype = "dashed", colour = "grey55") +
  geom_errorbar(aes(xmin = power_lwr, xmax = power_upr), orientation = "y", width = .16, linewidth = .5) +
  geom_point(size = 2.3) +
  facet_wrap(vars(evidence_tier, cell_label), ncol = 2) +
  scale_colour_manual(values = palette, drop = FALSE) +
  scale_shape_manual(values = c(16, 17, 15, 18), drop = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, .2)) +
  labs(
    title = "Adaptive Multi-Q and single-q O3 power",
    subtitle = "Level 5%; exact binomial 95% intervals; 1,000 paired H1 replicates per cell",
    x = "Power", y = NULL, colour = NULL, shape = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", panel.grid.major.y = element_blank(), strip.text = element_text(size = 8))

ggsave(file.path(output_root, "fig_multq_power.png"), plot_power, width = 12, height = 12, dpi = 220, bg = "white")

gain_plot_data <- bind_rows(
  paired_power %>%
    transmute(across(all_of(c(cell_vars, "cell_id", "cell_label"))), comparator,
              paired_power_difference, difference_lwr, difference_upr),
  best_single %>%
    transmute(across(all_of(c(cell_vars, "cell_id", "cell_label"))),
              comparator = "Best single envelope",
              paired_power_difference, difference_lwr, difference_upr)
)

plot_gain <- ggplot(gain_plot_data, aes(x = paired_power_difference, y = comparator)) +
  geom_vline(xintercept = 0, colour = "grey35", linewidth = .5) +
  geom_vline(xintercept = .10, colour = "grey65", linetype = "dashed", linewidth = .5) +
  geom_errorbar(aes(xmin = difference_lwr, xmax = difference_upr), orientation = "y", width = .16,
                colour = "#4477AA", linewidth = .6) +
  geom_point(colour = "#222222", size = 2.2) +
  facet_wrap(vars(evidence_tier, cell_label), ncol = 2, scales = "free_y") +
  labs(
    title = "Paired power difference: Adaptive Multi-Q minus comparator",
    subtitle = "10,000 paired bootstrap replicates; dashed line marks the +0.10 material-gain gate",
    x = "Paired power difference", y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_blank(), strip.text = element_text(size = 8))

ggsave(file.path(output_root, "fig_multq_paired_gain.png"), plot_gain, width = 12, height = 12, dpi = 220, bg = "white")

contribution_plot_data <- q_contribution %>%
  mutate(
    q = factor(q, levels = names(q_palette)),
    share_label = ifelse(winner_share_adaptive_rejections >= .055,
                         sprintf("%.0f%%", 100 * winner_share_adaptive_rejections), ""),
    cell_label = factor(cell_label, levels = rev(unique(cell_label)))
  )

plot_contribution <- ggplot(
  contribution_plot_data,
  aes(x = winner_share_adaptive_rejections, y = cell_label, fill = q)
) +
  geom_col(width = .72, colour = "white", linewidth = .25) +
  geom_text(aes(label = share_label), position = position_stack(vjust = .5), size = 3, colour = "#222222") +
  facet_grid(evidence_tier ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = q_palette, drop = FALSE) +
  scale_x_continuous(breaks = seq(0, 1, .2), labels = function(x) sprintf("%.0f%%", 100 * x), expand = c(0, 0)) +
  labs(
    title = "Tail depth providing the strongest evidence",
    subtitle = "Share of Adaptive Multi-Q rejections attributed to the smallest marginal null p-value",
    x = "Contribution among Adaptive Multi-Q rejections", y = NULL, fill = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "top", panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())

ggsave(file.path(output_root, "fig_q_contribution.png"), plot_contribution, width = 10, height = 7, dpi = 220, bg = "white")

size_plot_data <- cell_summary %>% filter(method_key == "multi_q")
plot_size <- ggplot(size_plot_data, aes(x = size, y = cell_label)) +
  geom_vline(xintercept = .05, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = size_lwr, xmax = size_upr), orientation = "y", width = .16,
                colour = "#4477AA", linewidth = .6) +
  geom_point(colour = "#222222", size = 2.3) +
  facet_grid(evidence_tier ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(0, max(.10, max(size_plot_data$size_upr) + .005))) +
  labs(
    title = "Independent validation size for Adaptive Multi-Q O3",
    subtitle = "1,000 H0_tau validation replicates per cell; exact binomial 95% intervals",
    x = "Achieved size", y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.y = element_blank())

ggsave(file.path(output_root, "fig_multq_validation_size.png"), plot_size, width = 10, height = 7, dpi = 220, bg = "white")

log_msg("analysis complete: verdict=%s", gate_verdict)
