# Academic analysis of AR_Codex V2 queue outputs.
# This script reads only completed Layer 1, BIC, and nu queue artifacts.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(mclust)
})

source("scripts/chapter4/AR_Codex/scripts/v2_load.R")

ANALYSIS_RESULTS_DIR <- file.path(AR_CODEX_ROOT, "results", "analysis_v2")
ANALYSIS_PLOTS_DIR <- file.path(AR_CODEX_ROOT, "plots", "analysis_v2")
dir.create(ANALYSIS_RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(ANALYSIS_PLOTS_DIR, recursive = TRUE, showWarnings = FALSE)

ANALYSIS_METHODS_FIXED <- c("V01", "V02", "V03", "V04", "V05", "V07", "V09a", "V09b")
ANALYSIS_METHODS_RANDOM <- c("V05", "V07", "C02_V05_V07")
TRUE_K <- length(unique(AR_CODEX_TRUE_LABELS))
BOOT_REPS <- 2000L

analysis_csv <- function(x, name) {
  path <- file.path(ANALYSIS_RESULTS_DIR, name)
  utils::write.csv(x, path, row.names = FALSE)
  invisible(path)
}

analysis_plot <- function(plot, name, width = 9, height = 5.5) {
  path <- file.path(ANALYSIS_PLOTS_DIR, name)
  ggplot2::ggsave(path, plot, width = width, height = height, dpi = 160)
  path
}

read_csv_safe <- function(path) {
  if (!file.exists(path)) stop("Missing required input: ", path, call. = FALSE)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

parse_int_string <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(integer())
  as.integer(strsplit(trimws(x), "\\s+")[[1]])
}

parse_num_string <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(trimws(x))) return(numeric())
  as.numeric(strsplit(trimws(x), "\\s+")[[1]])
}

safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_sd <- function(x) if (sum(!is.na(x)) <= 1L) NA_real_ else stats::sd(x, na.rm = TRUE)
safe_median <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)

bootstrap_ci_mean <- function(x, reps = BOOT_REPS) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(lo = NA_real_, hi = NA_real_))
  if (length(x) == 1L) return(c(lo = x, hi = x))
  vals <- replicate(reps, mean(sample(x, length(x), replace = TRUE)))
  stats::quantile(vals, c(0.025, 0.975), names = FALSE, na.rm = TRUE) |>
    stats::setNames(c("lo", "hi"))
}

paired_summary <- function(df, group_cols, value_col, compare_col, baseline, challenger) {
  split_key <- interaction(df[group_cols], drop = TRUE)
  out <- lapply(split(df, split_key), function(g) {
    wide <- reshape(
      g[, c("method", "rep", compare_col, value_col)],
      idvar = c("method", "rep"),
      timevar = compare_col,
      direction = "wide"
    )
    base_col <- paste0(value_col, ".", baseline)
    chal_col <- paste0(value_col, ".", challenger)
    if (!all(c(base_col, chal_col) %in% names(wide))) return(NULL)
    diff <- wide[[chal_col]] - wide[[base_col]]
    diff <- diff[is.finite(diff)]
    ci <- bootstrap_ci_mean(diff)
    wilcox_p <- if (length(diff) > 1L && any(diff != 0)) {
      tryCatch(stats::wilcox.test(diff, mu = 0, paired = FALSE, exact = FALSE)$p.value, error = function(e) NA_real_)
    } else {
      NA_real_
    }
    data.frame(
      method = g$method[1],
      n_pairs = length(diff),
      mean_diff = safe_mean(diff),
      median_diff = safe_median(diff),
      sd_diff = safe_sd(diff),
      ci_low = ci["lo"],
      ci_high = ci["hi"],
      cohen_dz = ifelse(is.finite(safe_sd(diff)) && safe_sd(diff) > 0, safe_mean(diff) / safe_sd(diff), NA_real_),
      wilcox_p = wilcox_p,
      stringsAsFactors = FALSE
    )
  })
  bind_rows(out)
}

load_experiment <- function(experiment) {
  list(
    layer = read_csv_safe(file.path(AR_CODEX_PATHS$results_layer1, experiment, "layer1_replicates_with_bic.csv")),
    layer_raw = read_csv_safe(file.path(AR_CODEX_PATHS$results_layer1, experiment, "layer1_replicates.csv")),
    candidates = read_csv_safe(file.path(AR_CODEX_PATHS$results_layer1, experiment, "candidate_structures.csv")),
    bic_candidates = read_csv_safe(file.path(AR_CODEX_PATHS$results_bic_queue, experiment, "bic_candidate_results_warm_joint_default.csv")),
    bic_selected = read_csv_safe(file.path(AR_CODEX_PATHS$results_bic_queue, experiment, "bic_selected_warm_joint_default.csv")),
    nu_mae = read_csv_safe(file.path(AR_CODEX_PATHS$results_nu_queue, experiment, "nu_mae_results_warm_joint_default.csv")),
    nu_variable = read_csv_safe(file.path(AR_CODEX_PATHS$results_nu_queue, experiment, "nu_variable_errors_warm_joint_default.csv"))
  )
}

validate_experiment <- function(name, obj, expected) {
  observed <- data.frame(
    experiment = name,
    layer_rows = nrow(obj$layer),
    candidate_rows = nrow(obj$candidates),
    bic_candidate_rows = nrow(obj$bic_candidates),
    nu_rows = nrow(obj$nu_mae),
    stringsAsFactors = FALSE
  )
  checks <- c(
    observed$layer_rows == expected$layer_rows,
    observed$bic_candidate_rows == expected$bic_candidate_rows,
    observed$nu_rows == expected$nu_rows
  )
  if (!all(checks)) {
    stop(
      "Input validation failed for ", name, ": observed ",
      paste(names(observed), observed[1, ], collapse = ", "),
      call. = FALSE
    )
  }
  observed
}

fixed_a <- load_experiment("fixed_sigma_tier_a")
fixed_b <- load_experiment("fixed_sigma_tier_b")
random_a <- load_experiment("random_rho_tier_a")

validation <- bind_rows(
  validate_experiment("fixed_sigma_tier_a", fixed_a, list(layer_rows = 160, bic_candidate_rows = 960, nu_rows = 320)),
  validate_experiment("fixed_sigma_tier_b", fixed_b, list(layer_rows = 40, bic_candidate_rows = 240, nu_rows = 80)),
  validate_experiment("random_rho_tier_a", random_a, list(layer_rows = 60, bic_candidate_rows = 360, nu_rows = 102))
)
analysis_csv(validation, "input_validation.csv")

if (any(fixed_a$layer$method %in% c("C01_combined", "C02_V05_V07"))) {
  warning("Fixed-Sigma queue unexpectedly contains C01/C02; update analysis assumptions.", call. = FALSE)
}
if (any(is.na(fixed_a$layer$K_bic)) || any(fixed_a$nu_mae$status != "success")) {
  stop("Fixed-Sigma Tier A has missing BIC or nu rows; refusing silent analysis.", call. = FALSE)
}

selection_long <- function(obj, experiment) {
  layer <- obj$layer
  knee <- layer |>
    transmute(
      experiment, tier, design, method, rep,
      selection_source = "Knee-WCSS",
      K = K_knee,
      K_error = abs(K_knee - TRUE_K),
      K_correct = K_knee == TRUE_K,
      ARI_selected = ARI_knee,
      runtime_selection_sec = 0,
      layer_runtime_sec = runtime_sec
    )
  bic_runtime <- obj$bic_candidates |>
    distinct(method, rep, cache_key, .keep_all = TRUE) |>
    group_by(method, rep) |>
    summarise(
      bic_runtime_sec = sum(runtime_sec[status == "success"], na.rm = TRUE),
      bic_success_candidates = sum(status == "success", na.rm = TRUE),
      bic_total_candidates = n(),
      .groups = "drop"
    )
  bic <- layer |>
    left_join(bic_runtime, by = c("method", "rep")) |>
    transmute(
      experiment, tier, design, method, rep,
      selection_source = "BIC",
      K = K_bic,
      K_error = abs(K_bic - TRUE_K),
      K_correct = K_bic == TRUE_K,
      ARI_selected = ARI_bic,
      runtime_selection_sec = bic_runtime_sec,
      layer_runtime_sec = runtime_sec,
      bic_success_candidates,
      bic_total_candidates
    )
  bind_rows(knee, bic)
}

selection_all <- bind_rows(
  selection_long(fixed_a, "fixed_sigma_tier_a"),
  selection_long(fixed_b, "fixed_sigma_tier_b"),
  selection_long(random_a, "random_rho_tier_a")
)
analysis_csv(selection_all, "k_selection_long.csv")

nu_with_rmse <- function(obj, experiment) {
  var_rmse <- obj$nu_variable |>
    group_by(method, rep, selection_source) |>
    summarise(
      rmse_variable = sqrt(mean(abs_error^2, na.rm = TRUE)),
      signed_bias_variable = mean(nu_hat_variable - true_nu, na.rm = TRUE),
      .groups = "drop"
    )
  obj$nu_mae |>
    mutate(
      experiment = experiment,
      selection_source_pretty = recode(selection_source, S_star_knee = "Knee-WCSS", S_star_bic = "BIC")
    ) |>
    left_join(var_rmse, by = c("method", "rep", "selection_source"))
}

nu_all <- bind_rows(
  nu_with_rmse(fixed_a, "fixed_sigma_tier_a"),
  nu_with_rmse(fixed_b, "fixed_sigma_tier_b"),
  nu_with_rmse(random_a, "random_rho_tier_a")
)
analysis_csv(nu_all, "nu_mae_rmse_long.csv")

k_mae <- selection_all |>
  left_join(
    nu_all |>
      transmute(
        experiment, method, rep,
        selection_source = selection_source_pretty,
        mae_variable,
        rmse_variable,
        nu_status = status,
        nu_fit_source = fit_source
      ),
    by = c("experiment", "method", "rep", "selection_source")
  )
analysis_csv(k_mae, "k_selection_with_mae_runtime.csv")

k_summary <- k_mae |>
  group_by(experiment, method, selection_source) |>
  summarise(
    n = n(),
    success_n = sum(!is.na(ARI_selected) & nu_status == "success", na.rm = TRUE),
    K_error_mean = safe_mean(K_error),
    K_correct_rate = safe_mean(as.numeric(K_correct)),
    ARI_mean = safe_mean(ARI_selected),
    ARI_median = safe_median(ARI_selected),
    MAE_mean = safe_mean(mae_variable),
    RMSE_mean = safe_mean(rmse_variable),
    selection_runtime_sec_mean = safe_mean(runtime_selection_sec),
    .groups = "drop"
  )
analysis_csv(k_summary, "k_selection_summary.csv")

fixed_a_k_paired <- bind_rows(
  paired_summary(k_mae |> filter(experiment == "fixed_sigma_tier_a"), "method", "ARI_selected", "selection_source", "Knee-WCSS", "BIC") |>
    mutate(metric = "ARI_selected"),
  paired_summary(k_mae |> filter(experiment == "fixed_sigma_tier_a"), "method", "mae_variable", "selection_source", "Knee-WCSS", "BIC") |>
    mutate(metric = "MAE"),
  paired_summary(k_mae |> filter(experiment == "fixed_sigma_tier_a"), "method", "rmse_variable", "selection_source", "Knee-WCSS", "BIC") |>
    mutate(metric = "RMSE"),
  paired_summary(k_mae |> filter(experiment == "fixed_sigma_tier_a"), "method", "K_error", "selection_source", "Knee-WCSS", "BIC") |>
    mutate(metric = "K_abs_error")
)
analysis_csv(fixed_a_k_paired, "fixed_sigma_tier_a_k_selection_paired_tests.csv")

pairwise_metrics <- function(S, truth) {
  n <- length(truth)
  idx <- utils::combn(seq_len(n), 2)
  pred_same <- S[idx[1, ]] == S[idx[2, ]]
  true_same <- truth[idx[1, ]] == truth[idx[2, ]]
  tp <- sum(pred_same & true_same)
  fp <- sum(pred_same & !true_same)
  fn <- sum(!pred_same & true_same)
  tn <- sum(!pred_same & !true_same)
  data.frame(
    pair_accuracy = (tp + tn) / (tp + fp + fn + tn),
    fowlkes_mallows = ifelse((tp + fp) > 0 && (tp + fn) > 0, tp / sqrt((tp + fp) * (tp + fn)), NA_real_),
    pair_precision = ifelse((tp + fp) > 0, tp / (tp + fp), NA_real_),
    pair_recall = ifelse((tp + fn) > 0, tp / (tp + fn), NA_real_)
  )
}

method_rds_path <- function(experiment, method, rep) {
  file.path(AR_CODEX_PATHS$results_layer1, experiment, "methods", method, sprintf("rep_%03d.rds", rep))
}

cophenetic_metrics <- function(experiment, method, rep, truth) {
  path <- method_rds_path(experiment, method, rep)
  if (!file.exists(path)) {
    return(data.frame(cophenetic_within_mean = NA_real_, cophenetic_between_mean = NA_real_, cophenetic_separation = NA_real_))
  }
  obj <- readRDS(path)
  coph <- as.matrix(stats::cophenetic(obj$hc))
  lower <- lower.tri(coph)
  same <- outer(truth, truth, "==")
  within <- coph[lower & same]
  between <- coph[lower & !same]
  data.frame(
    cophenetic_within_mean = safe_mean(within),
    cophenetic_between_mean = safe_mean(between),
    cophenetic_separation = safe_mean(between) - safe_mean(within)
  )
}

candidate_tree_metrics <- function(obj, experiment) {
  layer_truth <- obj$layer |>
    select(method, rep, S_true, oracle_ARI, runtime_sec, separation)
  rows <- lapply(seq_len(nrow(obj$candidates)), function(i) {
    row <- obj$candidates[i, ]
    truth_row <- layer_truth |> filter(method == row$method, rep == row$rep) |> slice(1)
    truth <- parse_int_string(truth_row$S_true)
    S <- parse_int_string(row$S_vector)
    pm <- pairwise_metrics(S, truth)
    data.frame(
      experiment = experiment,
      tier = row$tier,
      design = row$design,
      method = row$method,
      rep = row$rep,
      K = row$K,
      ARI_at_K = adjustedRandIndex(S, truth),
      pm,
      stringsAsFactors = FALSE
    )
  })
  candidate_metrics <- bind_rows(rows)
  coph_rows <- lapply(seq_len(nrow(layer_truth)), function(i) {
    row <- layer_truth[i, ]
    truth <- parse_int_string(row$S_true)
    cbind(
      data.frame(experiment = experiment, method = row$method, rep = row$rep, stringsAsFactors = FALSE),
      cophenetic_metrics(experiment, row$method, row$rep, truth)
    )
  }) |> bind_rows()
  tree_summary <- candidate_metrics |>
    group_by(experiment, method, rep) |>
    summarise(
      oracle_ARI_recomputed = ARI_at_K[K == TRUE_K][1],
      best_ARI_over_K = max(ARI_at_K, na.rm = TRUE),
      mean_ARI_over_K = mean(ARI_at_K, na.rm = TRUE),
      best_K_by_ARI = K[which.max(ARI_at_K)][1],
      mean_fowlkes_mallows_over_K = mean(fowlkes_mallows, na.rm = TRUE),
      .groups = "drop"
    ) |>
    left_join(layer_truth |> transmute(method, rep, oracle_ARI_stored = oracle_ARI, layer_runtime_sec = runtime_sec, distance_separation = separation),
              by = c("method", "rep")) |>
    left_join(coph_rows, by = c("experiment", "method", "rep"))
  list(candidate_metrics = candidate_metrics, tree_summary = tree_summary)
}

tree_fixed_a <- candidate_tree_metrics(fixed_a, "fixed_sigma_tier_a")
tree_fixed_b <- candidate_tree_metrics(fixed_b, "fixed_sigma_tier_b")
tree_random_a <- candidate_tree_metrics(random_a, "random_rho_tier_a")
tree_candidates_all <- bind_rows(tree_fixed_a$candidate_metrics, tree_fixed_b$candidate_metrics, tree_random_a$candidate_metrics)
tree_summary_all <- bind_rows(tree_fixed_a$tree_summary, tree_fixed_b$tree_summary, tree_random_a$tree_summary)
analysis_csv(tree_candidates_all, "tree_metrics_by_candidate_K.csv")
analysis_csv(tree_summary_all, "tree_metrics_by_replicate.csv")

ari_check <- tree_summary_all |>
  mutate(abs_diff = abs(oracle_ARI_recomputed - oracle_ARI_stored)) |>
  summarise(max_abs_diff = max(abs_diff, na.rm = TRUE), bad_rows = sum(abs_diff > 1e-10, na.rm = TRUE))
analysis_csv(ari_check, "ari_recompute_check.csv")
if (ari_check$bad_rows > 0) stop("ARI recomputation check failed.", call. = FALSE)

tree_method_summary <- tree_summary_all |>
  group_by(experiment, method) |>
  summarise(
    n = n(),
    oracle_ARI_mean = safe_mean(oracle_ARI_stored),
    oracle_ARI_median = safe_median(oracle_ARI_stored),
    oracle_ARI_sd = safe_sd(oracle_ARI_stored),
    best_ARI_mean = safe_mean(best_ARI_over_K),
    mean_ARI_over_K_mean = safe_mean(mean_ARI_over_K),
    mean_fowlkes_mallows = safe_mean(mean_fowlkes_mallows_over_K),
    cophenetic_separation_mean = safe_mean(cophenetic_separation),
    distance_separation_mean = safe_mean(distance_separation),
    layer_runtime_sec_mean = safe_mean(layer_runtime_sec),
    .groups = "drop"
  ) |>
  group_by(experiment) |>
  mutate(
    rank_oracle_ARI = rank(-oracle_ARI_mean, ties.method = "average"),
    rank_tree_mean_ARI = rank(-mean_ARI_over_K_mean, ties.method = "average")
  ) |>
  ungroup()
analysis_csv(tree_method_summary, "tree_method_summary.csv")

rank_stability <- tree_summary_all |>
  group_by(experiment, rep) |>
  mutate(
    rank_oracle_ARI = rank(-oracle_ARI_stored, ties.method = "average"),
    rank_mean_ARI = rank(-mean_ARI_over_K, ties.method = "average")
  ) |>
  ungroup() |>
  group_by(experiment, method) |>
  summarise(
    mean_rank_oracle_ARI = safe_mean(rank_oracle_ARI),
    median_rank_oracle_ARI = safe_median(rank_oracle_ARI),
    top1_rate_oracle_ARI = safe_mean(as.numeric(rank_oracle_ARI == 1)),
    mean_rank_tree_AUC = safe_mean(rank_mean_ARI),
    top1_rate_tree_AUC = safe_mean(as.numeric(rank_mean_ARI == 1)),
    .groups = "drop"
  )
analysis_csv(rank_stability, "method_rank_stability.csv")

fixed_var_errors <- fixed_a$nu_variable |>
  left_join(
    fixed_a$nu_mae |> select(method, rep, selection_source, status),
    by = c("method", "rep", "selection_source")
  ) |>
  filter(status == "success") |>
  mutate(
    selection_source_pretty = recode(selection_source, S_star_knee = "Knee-WCSS", S_star_bic = "BIC"),
    signed_error = nu_hat_variable - true_nu
  )
variable_summary <- fixed_var_errors |>
  group_by(method, selection_source_pretty, variable, true_nu) |>
  summarise(
    mae = mean(abs_error, na.rm = TRUE),
    rmse = sqrt(mean(abs_error^2, na.rm = TRUE)),
    signed_bias = mean(signed_error, na.rm = TRUE),
    max_abs_error = max(abs_error, na.rm = TRUE),
    .groups = "drop"
  )
analysis_csv(variable_summary, "fixed_sigma_tier_a_variable_error_summary.csv")

nu_summary <- nu_all |>
  group_by(experiment, method, selection_source_pretty) |>
  summarise(
    n = n(),
    success_n = sum(status == "success", na.rm = TRUE),
    mae_mean = safe_mean(mae_variable),
    mae_median = safe_median(mae_variable),
    rmse_mean = safe_mean(rmse_variable),
    rmse_median = safe_median(rmse_variable),
    max_abs_error_mean = safe_mean(max_abs_error_variable),
    runtime_sec_mean = safe_mean(runtime_sec),
    .groups = "drop"
  )
analysis_csv(nu_summary, "nu_error_summary.csv")

fixed_overlap <- tree_summary_all |>
  filter(experiment == "fixed_sigma_tier_a", method %in% c("V05", "V07")) |>
  transmute(
    method, rep,
    oracle_ARI_fixed = oracle_ARI_stored,
    mean_ARI_over_K_fixed = mean_ARI_over_K,
    best_ARI_over_K_fixed = best_ARI_over_K,
    cophenetic_separation_fixed = cophenetic_separation
  )
random_overlap <- tree_summary_all |>
  filter(experiment == "random_rho_tier_a", method %in% c("V05", "V07")) |>
  transmute(
    method, rep,
    oracle_ARI_random = oracle_ARI_stored,
    mean_ARI_over_K_random = mean_ARI_over_K,
    best_ARI_over_K_random = best_ARI_over_K,
    cophenetic_separation_random = cophenetic_separation
  )
fixed_random_overlap <- fixed_overlap |>
  inner_join(random_overlap, by = c("method", "rep")) |>
  mutate(
    delta_oracle_ARI_random_minus_fixed = oracle_ARI_random - oracle_ARI_fixed,
    delta_mean_ARI_random_minus_fixed = mean_ARI_over_K_random - mean_ARI_over_K_fixed,
    delta_best_ARI_random_minus_fixed = best_ARI_over_K_random - best_ARI_over_K_fixed,
    delta_cophenetic_separation_random_minus_fixed = cophenetic_separation_random - cophenetic_separation_fixed
  )
analysis_csv(fixed_random_overlap, "fixed_vs_random_overlap_tree_delta.csv")

random_sigma <- random_a$layer |>
  select(experiment, method, rep, K_knee, K_bic, ARI_knee, ARI_bic, oracle_ARI, bic_status) |>
  left_join(random_a$sigma <- read_csv_safe(file.path(AR_CODEX_PATHS$results_layer1, "random_rho_tier_a", "sigma_diagnostics.csv")),
            by = c("experiment", "rep")) |>
  group_by(rep) |>
  mutate(
    condition_number = {
      data_obj <- readRDS(file.path(AR_CODEX_PATHS$results_layer1, "random_rho_tier_a", "data", sprintf("rep_%03d.rds", rep[1])))
      ev <- eigen(data_obj$Sigma, symmetric = TRUE, only.values = TRUE)$values
      max(ev) / min(ev)
    }
  ) |>
  ungroup() |>
  mutate(bic_success = bic_status == "success")
analysis_csv(random_sigma, "random_rho_sigma_performance.csv")

random_summary <- random_sigma |>
  group_by(method) |>
  summarise(
    n = n(),
    bic_success_rate = mean(bic_success, na.rm = TRUE),
    oracle_ARI_mean = safe_mean(oracle_ARI),
    ARI_knee_mean = safe_mean(ARI_knee),
    ARI_bic_mean = safe_mean(ARI_bic),
    condition_number_median = safe_median(condition_number),
    .groups = "drop"
  )
analysis_csv(random_summary, "random_rho_method_summary.csv")

missing_methods <- data.frame(
  method = c("C01_combined", "C02_V05_V07"),
  fixed_sigma_target_queue_status = c(
    "missing; only older non-queue C01 outputs exist with different settings",
    "missing; present in random_rho_tier_a only"
  ),
  included_in_fixed_sigma_numeric_ranking = FALSE,
  recommendation = "Run fixed-Sigma Layer 1/BIC/nu queue at n=1000, B=100, reps=20 before numeric comparison.",
  stringsAsFactors = FALSE
)
analysis_csv(missing_methods, "missing_method_inventory.csv")

theme_set(theme_minimal(base_size = 12))
method_levels_fixed <- ANALYSIS_METHODS_FIXED

p1 <- k_mae |>
  filter(experiment == "fixed_sigma_tier_a", method %in% method_levels_fixed) |>
  mutate(method = factor(method, levels = method_levels_fixed)) |>
  ggplot(aes(selection_source, ARI_selected, fill = selection_source)) +
  geom_violin(alpha = 0.45, trim = FALSE, na.rm = TRUE) +
  geom_boxplot(width = 0.18, outlier.alpha = 0.35, na.rm = TRUE) +
  facet_wrap(~ method, nrow = 2) +
  labs(x = NULL, y = "Selected-structure ARI", title = "K-selection comparison by selected-structure ARI") +
  theme(legend.position = "none")
analysis_plot(p1, "k_selection_ari_fixed_sigma_tier_a.png", width = 11, height = 6.5)

p2 <- k_mae |>
  filter(experiment == "fixed_sigma_tier_a", method %in% method_levels_fixed, nu_status == "success") |>
  mutate(method = factor(method, levels = method_levels_fixed)) |>
  ggplot(aes(selection_source, mae_variable, fill = selection_source)) +
  geom_violin(alpha = 0.45, trim = FALSE, na.rm = TRUE) +
  geom_boxplot(width = 0.18, outlier.alpha = 0.35, na.rm = TRUE) +
  facet_wrap(~ method, nrow = 2) +
  labs(x = NULL, y = "Variable-mapped MAE", title = "K-selection comparison by downstream nu MAE") +
  theme(legend.position = "none")
analysis_plot(p2, "k_selection_mae_fixed_sigma_tier_a.png", width = 11, height = 6.5)

pareto <- k_summary |>
  filter(experiment == "fixed_sigma_tier_a", method %in% method_levels_fixed) |>
  mutate(method = factor(method, levels = method_levels_fixed))
p3 <- ggplot(pareto, aes(selection_runtime_sec_mean, ARI_mean, color = selection_source, label = method)) +
  geom_point(size = 2.6, alpha = 0.85) +
  geom_text(vjust = -0.6, size = 3) +
  labs(x = "Mean K-selection runtime (sec)", y = "Mean selected ARI", title = "Runtime-benefit tradeoff for K selection")
analysis_plot(p3, "runtime_benefit_pareto_fixed_sigma_tier_a.png", width = 9.5, height = 6)

p4 <- tree_summary_all |>
  filter(experiment == "fixed_sigma_tier_a", method %in% method_levels_fixed) |>
  mutate(method = factor(method, levels = method_levels_fixed)) |>
  ggplot(aes(method, oracle_ARI_stored, fill = method)) +
  geom_violin(alpha = 0.55, trim = FALSE, na.rm = TRUE) +
  geom_boxplot(width = 0.18, outlier.alpha = 0.4, na.rm = TRUE) +
  labs(x = NULL, y = "Oracle ARI at true K", title = "Group-structure recovery independent of K selection") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
analysis_plot(p4, "oracle_ari_by_method_fixed_sigma_tier_a.png", width = 9, height = 5.5)

p5 <- tree_candidates_all |>
  filter(experiment == "fixed_sigma_tier_a", method %in% method_levels_fixed) |>
  mutate(method = factor(method, levels = method_levels_fixed)) |>
  group_by(method, K) |>
  summarise(mean_ARI = mean(ARI_at_K, na.rm = TRUE), .groups = "drop") |>
  ggplot(aes(factor(K), method, fill = mean_ARI)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", mean_ARI)), size = 3) +
  scale_fill_gradient(low = "#f1f5f9", high = "#075985", na.value = "grey90") +
  labs(x = "K cut", y = NULL, fill = "Mean ARI", title = "ARI over the full candidate K range")
analysis_plot(p5, "ari_over_k_heatmap_fixed_sigma_tier_a.png", width = 8.5, height = 5.5)

p6 <- tree_summary_all |>
  filter(experiment == "fixed_sigma_tier_a", method %in% method_levels_fixed) |>
  mutate(method = factor(method, levels = method_levels_fixed)) |>
  ggplot(aes(method, cophenetic_separation, fill = method)) +
  geom_boxplot(outlier.alpha = 0.4, na.rm = TRUE) +
  labs(x = NULL, y = "Between-minus-within cophenetic distance", title = "Tree separation of true groups") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 35, hjust = 1))
analysis_plot(p6, "tree_cophenetic_separation_fixed_sigma_tier_a.png", width = 9, height = 5.5)

p7 <- nu_all |>
  filter(experiment == "fixed_sigma_tier_a", method %in% method_levels_fixed, status == "success") |>
  mutate(method = factor(method, levels = method_levels_fixed)) |>
  ggplot(aes(method, rmse_variable, fill = selection_source_pretty)) +
  geom_boxplot(outlier.alpha = 0.35, na.rm = TRUE, position = position_dodge(width = 0.8)) +
  labs(x = NULL, y = "Sample-wise RMSE", fill = "Selection", title = "Sample-wise nu estimation error") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
analysis_plot(p7, "sample_rmse_fixed_sigma_tier_a.png", width = 9.5, height = 5.5)

p8 <- variable_summary |>
  filter(selection_source_pretty == "BIC") |>
  mutate(method = factor(method, levels = method_levels_fixed)) |>
  ggplot(aes(factor(variable), method, fill = mae)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", mae)), size = 3) +
  scale_fill_gradient(low = "#ecfdf5", high = "#9f1239", na.value = "grey90") +
  labs(x = "Variable", y = NULL, fill = "MAE", title = "Variable-wise nu MAE after BIC-selected grouping")
analysis_plot(p8, "variable_error_heatmap_fixed_sigma_tier_a_bic.png", width = 8.5, height = 5.5)

p9 <- fixed_random_overlap |>
  ggplot(aes(method, delta_oracle_ARI_random_minus_fixed, fill = method)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45") +
  geom_boxplot(outlier.alpha = 0.45, na.rm = TRUE) +
  labs(x = NULL, y = "Random-rho minus fixed-Sigma oracle ARI", title = "Robustness penalty under random-rho design") +
  theme(legend.position = "none")
analysis_plot(p9, "random_rho_fixed_delta_oracle_ari.png", width = 7, height = 5)

p10 <- random_sigma |>
  ggplot(aes(condition_number, oracle_ARI, color = bic_success)) +
  geom_point(size = 2.3, alpha = 0.85) +
  scale_x_log10() +
  facet_wrap(~ method) +
  labs(x = "Sigma condition number (log scale)", y = "Oracle ARI", color = "BIC success", title = "Random-rho conditioning, recovery, and BIC success")
analysis_plot(p10, "random_rho_condition_performance.png", width = 9, height = 5.5)

p11 <- rank_stability |>
  filter(experiment == "fixed_sigma_tier_a", method %in% method_levels_fixed) |>
  mutate(method = factor(method, levels = method_levels_fixed)) |>
  ggplot(aes(method, mean_rank_oracle_ARI, fill = top1_rate_oracle_ARI)) +
  geom_col(color = "grey35") +
  geom_text(aes(label = sprintf("top1 %.0f%%", 100 * top1_rate_oracle_ARI)), vjust = -0.35, size = 3) +
  scale_fill_gradient(low = "#e0f2fe", high = "#0369a1") +
  labs(x = NULL, y = "Mean replicate rank (lower is better)", fill = "Top-1 rate", title = "Rank stability by oracle ARI") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
analysis_plot(p11, "rank_stability_oracle_ari_fixed_sigma_tier_a.png", width = 9, height = 5.5)

format_table <- function(df, n = 8) {
  x <- as.data.frame(head(df, n))
  num_cols <- vapply(x, is.numeric, logical(1))
  x[num_cols] <- lapply(x[num_cols], function(v) round(v, 4))
  utils::capture.output(print(x, row.names = FALSE, right = FALSE))
}

best_tree <- tree_method_summary |>
  filter(experiment == "fixed_sigma_tier_a") |>
  arrange(rank_oracle_ARI)
best_k <- k_summary |>
  filter(experiment == "fixed_sigma_tier_a") |>
  arrange(selection_source, desc(ARI_mean))
best_nu <- nu_summary |>
  filter(experiment == "fixed_sigma_tier_a") |>
  arrange(selection_source_pretty, mae_mean)

bic_vs_knee_overall <- k_mae |>
  filter(experiment == "fixed_sigma_tier_a") |>
  group_by(selection_source) |>
  summarise(
    mean_ARI = safe_mean(ARI_selected),
    mean_K_error = safe_mean(K_error),
    mean_MAE = safe_mean(mae_variable),
    mean_RMSE = safe_mean(rmse_variable),
    mean_selection_runtime_sec = safe_mean(runtime_selection_sec),
    .groups = "drop"
  )

overall_bic <- bic_vs_knee_overall |> filter(selection_source == "BIC")
overall_knee <- bic_vs_knee_overall |> filter(selection_source == "Knee-WCSS")
best_oracle <- best_tree |> slice(1)
best_tree_auc <- best_tree |> arrange(rank_tree_mean_ARI) |> slice(1)
best_bic_mae <- best_nu |> filter(selection_source_pretty == "BIC") |> slice(1)
best_knee_mae <- best_nu |> filter(selection_source_pretty == "Knee-WCSS") |> slice(1)
random_best <- random_summary |> arrange(desc(oracle_ARI_mean)) |> slice(1)
fmt <- function(x, digits = 3) format(round(x, digits), nsmall = digits, trim = TRUE)

discussion <- c(
  "# AR_Codex V2 Academic Result Analysis",
  "",
  sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "",
  "## Data Availability",
  "",
  "- Primary fixed-Sigma evidence uses `fixed_sigma_tier_a` with 20 replicates and eight active variants: `V01,V02,V03,V04,V05,V07,V09a,V09b`.",
  "- `C01_combined` and fixed-Sigma `C02_V05_V07` are not present in target-size Layer 1/BIC/nu queue outputs, so they are not included in fixed-Sigma numeric rankings.",
  "- Random-rho evidence uses `V05`, `V07`, and `C02_V05_V07`.",
  "- Random-rho BIC/nu failures remain explicit; no missing BIC result is imputed.",
  "",
  "## Knee-WCSS vs BIC",
  "",
  "Fixed-Sigma Tier A aggregate comparison:",
  "",
  "```",
  format_table(bic_vs_knee_overall, n = 20),
  "```",
  "",
  paste0(
    "BIC gives better average selected-structure ARI (",
    fmt(overall_bic$mean_ARI), " vs ", fmt(overall_knee$mean_ARI),
    ") and lower downstream MAE (", fmt(overall_bic$mean_MAE), " vs ",
    fmt(overall_knee$mean_MAE), "), but it has worse mean absolute K error (",
    fmt(overall_bic$mean_K_error), " vs ", fmt(overall_knee$mean_K_error),
    ") and adds about ", fmt(overall_bic$mean_selection_runtime_sec, 1),
    " seconds of BIC fitting per method-replicate."
  ),
  "",
  "Academic interpretation: BIC is worth reporting when the objective is selected-structure quality or downstream nu estimation, but Knee-WCSS remains preferable when the objective is cheap K selection or direct K accuracy. The report should therefore separate the scientific recovery question from the operational runtime question.",
  "",
  "Paired effect sizes, bootstrap CIs, and Wilcoxon p-values are saved in `fixed_sigma_tier_a_k_selection_paired_tests.csv`.",
  "",
  "Relevant plots: `k_selection_ari_fixed_sigma_tier_a.png`, `k_selection_mae_fixed_sigma_tier_a.png`, and `runtime_benefit_pareto_fixed_sigma_tier_a.png`.",
  "",
  "## Best Variant for Recovering Group Structure",
  "",
  "The primary recovery metric is `oracle_ARI`, which evaluates the hierarchical tree at the true number of groups and removes K-selection effects. Tree-wide summaries also include best ARI over K, mean ARI over K, Fowlkes-Mallows over K, and cophenetic separation.",
  "",
  "Fixed-Sigma Tier A tree ranking:",
  "",
  "```",
  format_table(best_tree, n = 20),
  "```",
  "",
  paste0(
    "The best method by mean oracle ARI is `", best_oracle$method,
    "` (mean ", fmt(best_oracle$oracle_ARI_mean), "), while the best method by mean ARI over the full K range is `",
    best_tree_auc$method, "` (mean-over-K ", fmt(best_tree_auc$mean_ARI_over_K_mean), ")."
  ),
  "",
  "This difference matters: oracle ARI answers whether the tree contains the true grouping at the true K, while mean-over-K ARI measures whether the whole tree remains useful if K is uncertain.",
  "",
  "Relevant plots: `oracle_ari_by_method_fixed_sigma_tier_a.png`, `ari_over_k_heatmap_fixed_sigma_tier_a.png`, `tree_cophenetic_separation_fixed_sigma_tier_a.png`, and `rank_stability_oracle_ari_fixed_sigma_tier_a.png`.",
  "",
  "## Nu Estimation Error",
  "",
  "Nu error is evaluated only after a selected grouping is chosen. This means MAE/RMSE reflects both grouping quality and grouped-t df estimation quality. Report it separately for `S_star_knee` and `S_star_bic`.",
  "",
  "Fixed-Sigma Tier A nu-error ranking:",
  "",
  "```",
  format_table(best_nu, n = 20),
  "```",
  "",
  paste0(
    "Under BIC-selected grouping, the lowest mean MAE is from `", best_bic_mae$method,
    "` (", fmt(best_bic_mae$mae_mean), "). Under Knee-WCSS-selected grouping, the lowest mean MAE is from `",
    best_knee_mae$method, "` (", fmt(best_knee_mae$mae_mean), ")."
  ),
  "",
  "Relevant plots: `sample_rmse_fixed_sigma_tier_a.png` and `variable_error_heatmap_fixed_sigma_tier_a_bic.png`.",
  "",
  "## Random-Rho Robustness",
  "",
  "Random-rho evaluates robustness to non-exchangeable dependence geometry. It should not be read as only another method ranking; the Sigma condition number is part of the experimental condition and strongly affects BIC feasibility.",
  "",
  "Random-rho method summary:",
  "",
  "```",
  format_table(random_summary, n = 20),
  "```",
  "",
  paste0(
    "Within random-rho, the best mean oracle ARI among the three tested methods is `",
    random_best$method, "` (", fmt(random_best$oracle_ARI_mean),
    "), but the absolute values are low and the BIC success rate is only ",
    fmt(random_best$bic_success_rate), " for all three methods."
  ),
  "",
  "The random-rho BIC/nu incomplete replicates are documented in `random_rho_bic_incomplete_replicates.csv` and summarized in `random_rho_sigma_performance.csv`. Reps `7,13,14,16,17,18` should be discussed as optimizer/conditioning limitations rather than silently dropped.",
  "",
  "Relevant plots: `random_rho_fixed_delta_oracle_ari.png` and `random_rho_condition_performance.png`.",
  "",
  "## Interpretation Discipline",
  "",
  "- Use paired differences and uncertainty intervals rather than raw means only.",
  "- Avoid claiming C01/C02 fixed-Sigma superiority until comparable target-size queue outputs exist.",
  "- Treat BIC runtime as part of the method cost; a small accuracy gain may not be worthwhile if runtime is orders of magnitude larger.",
  "- Use oracle/tree metrics for method quality and selected-structure metrics for deployment quality."
)
writeLines(discussion, file.path(ANALYSIS_RESULTS_DIR, "discussion.md"))

notes <- c(
  "# Notes for Future Runs",
  "",
  "- Run fixed-Sigma target-size `C01_combined` and `C02_V05_V07` through the same Layer 1/BIC/nu queue before including them in fixed-Sigma rankings.",
  "- Most Layer 1 artifacts retain only median bootstrap dissimilarities, not all `B = 100` dissimilarity matrices. Store `D_array` in future if bootstrap uncertainty of distance entries is needed.",
  "- Random-rho near-singular Sigma cases create real optimizer limitations for `fitgStudentcopula(..., fit.method = 'joint-MLE', scale = NULL)`. Consider a separate diagnostic on Sigma conditioning, optimizer controls, and whether a principled exclusion threshold is justified.",
  "- Method 1 and Method 2 random-rho reruns should use the same stored random-rho Sigma and U seeds if direct comparison is desired.",
  "- If final thesis figures need publication styling, keep these analysis tables as source data and produce a separate figure-polishing script."
)
writeLines(notes, file.path(ANALYSIS_RESULTS_DIR, "notes_for_future_runs.md"))

input_files <- c(
  file.path(AR_CODEX_PATHS$results_layer1, c("fixed_sigma_tier_a", "fixed_sigma_tier_b", "random_rho_tier_a"), "layer1_replicates_with_bic.csv"),
  file.path(AR_CODEX_PATHS$results_layer1, c("fixed_sigma_tier_a", "fixed_sigma_tier_b", "random_rho_tier_a"), "candidate_structures.csv"),
  file.path(AR_CODEX_PATHS$results_bic_queue, c("fixed_sigma_tier_a", "fixed_sigma_tier_b", "random_rho_tier_a"), "bic_candidate_results_warm_joint_default.csv"),
  file.path(AR_CODEX_PATHS$results_nu_queue, c("fixed_sigma_tier_a", "fixed_sigma_tier_b", "random_rho_tier_a"), "nu_mae_results_warm_joint_default.csv"),
  file.path(AR_CODEX_PATHS$results_nu_queue, c("fixed_sigma_tier_a", "fixed_sigma_tier_b", "random_rho_tier_a"), "nu_variable_errors_warm_joint_default.csv")
)
input_info <- file.info(input_files)
run_metadata <- data.frame(
  generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  git_commit = tryCatch(system("git rev-parse HEAD", intern = TRUE), error = function(e) NA_character_),
  r_version = paste(R.version$major, R.version$minor, sep = "."),
  dplyr_version = as.character(utils::packageVersion("dplyr")),
  ggplot2_version = as.character(utils::packageVersion("ggplot2")),
  mclust_version = as.character(utils::packageVersion("mclust")),
  input_file_count = length(input_files),
  input_latest_mtime = max(input_info$mtime, na.rm = TRUE),
  stringsAsFactors = FALSE
)
analysis_csv(run_metadata, "run_metadata.csv")

input_manifest <- data.frame(
  path = input_files,
  exists = file.exists(input_files),
  size = input_info$size,
  mtime = input_info$mtime,
  md5 = as.character(tools::md5sum(input_files)),
  stringsAsFactors = FALSE
)
analysis_csv(input_manifest, "input_manifest.csv")

cat("Analysis complete. Results:", ANALYSIS_RESULTS_DIR, "\n")
cat("Plots:", ANALYSIS_PLOTS_DIR, "\n")
