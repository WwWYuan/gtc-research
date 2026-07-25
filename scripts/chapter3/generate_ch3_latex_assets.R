required_pkgs <- c("copula", "ggplot2", "dplyr", "tidyr", "scales", "nvmix")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("Missing required package(s): ", paste(missing_pkgs, collapse = ", "), call. = FALSE)
}

suppressPackageStartupMessages({
  library(copula)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
})

find_project_root <- function(start = getwd()) {
  path <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(path, "Grouped T-copula.Rproj"))) {
      return(path)
    }
    parent <- dirname(path)
    if (identical(parent, path)) {
      stop("Could not locate project root from ", start, call. = FALSE)
    }
    path <- parent
  }
}

project_root <- find_project_root()
chapter_dir <- file.path(project_root, "scripts", "chapter3")
data_dir <- file.path(chapter_dir, "data")
figure_dir <- file.path(chapter_dir, "figures")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

source(file.path(chapter_dir, "generate_ch3_smoke_data.R"))

env_flag <- function(name, default = FALSE) {
  value <- tolower(Sys.getenv(name, unset = ""))
  if (!nzchar(value)) {
    return(default)
  }
  value %in% c("1", "true", "yes", "y")
}

env_int <- function(name, default) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    return(default)
  }
  as.integer(value)
}

log_msg <- function(...) {
  message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
}

pilot_path <- file.path(data_dir, "ch3_pilot_results.rds")
smoke <- readRDS(pilot_path)

add_sample_n <- function(df) {
  if ("sample_n" %in% names(df)) {
    return(df)
  }
  if ("n" %in% names(df)) {
    df$sample_n <- df$n
  } else {
    df$sample_n <- smoke$config$n[1]
  }
  df
}

model_results <- add_sample_n(smoke$model_results)
tail_summary <- add_sample_n(smoke$tail_summary)
tail_pairwise <- add_sample_n(smoke$tail_pairwise)
tail_screen <- add_sample_n(smoke$tail_screen)
timing_results <- add_sample_n(smoke$timing_results)
risk_results <- add_sample_n(smoke$risk_results)
truth_risk <- smoke$truth_risk
scenarios <- smoke$scenarios
n_values <- sort(unique(model_results$sample_n))
residual_cutoff <- 1.96
exchangeability_alpha <- 0.05

theme_report <- function() {
  theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      plot.title.position = "plot"
    )
}

save_plot <- function(plot, filename, width = 7.2, height = 4.6) {
  path <- file.path(figure_dir, filename)
  ggsave(path, plot, width = width, height = height, dpi = 180)
  path
}

latex_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("([_%$#&{}])", "\\\\\\1", x, perl = TRUE)
  x
}

write_latex_table <- function(df, path, align = NULL, escape_header = TRUE,
                              escape_values = TRUE) {
  if (is.null(align)) {
    align <- paste0("l", paste(rep("r", max(0, ncol(df) - 1)), collapse = ""))
  }
  con <- file(path, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(sprintf("\\begin{tabular}{%s}", align), con)
  writeLines("\\toprule", con)
  header <- if (escape_header) latex_escape(names(df)) else names(df)
  writeLines(paste(header, collapse = " & "), con)
  writeLines("\\\\", con)
  writeLines("\\midrule", con)
  for (i in seq_len(nrow(df))) {
    values <- df[i, , drop = TRUE]
    if (escape_values) {
      values <- latex_escape(values)
    } else {
      values <- as.character(values)
    }
    writeLines(paste(values, collapse = " & "), con)
    writeLines("\\\\", con)
  }
  writeLines("\\bottomrule", con)
  writeLines("\\end{tabular}", con)
}

format_num <- function(x, digits = 3) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = digits))
}

latex_percent <- function(x, accuracy = 0.1) {
  paste0(gsub("%", "", percent(x, accuracy = accuracy), fixed = TRUE), "\\%")
}

# Rate with Monte-Carlo SE, both in percent: "12.3\% (2.1)"
# (ch3_discrimination_contract.md: every reported rate carries its MC-SE).
fmt_rate_se <- function(p, n) {
  ifelse(is.na(p) | n == 0, "--",
         sprintf("%.1f\\%% (%.1f)", 100 * p,
                 100 * sqrt(pmax(p * (1 - p), 0) / pmax(n, 1))))
}

scenario_lookup <- bind_rows(lapply(seq_along(scenarios), function(idx) {
  x <- scenarios[[idx]]
  data.frame(
    scenario_index = idx,
    scenario_id = x$label,
    dgp = x$dgp,
    scale = x$scale,
    nu_label = x$nu_label,
    group_label = x$group_label,
    stringsAsFactors = FALSE
  )
}))

model_wide <- model_results %>%
  select(scenario_id, rep, sample_n, dgp, scale, nu_label, group_label,
         model, loglik, npar, AIC, BIC) %>%
  pivot_wider(
    names_from = model,
    values_from = c(loglik, npar, AIC, BIC),
    names_sep = "_"
  ) %>%
  mutate(
    lr_t_vs_gaussian = pmax(0, 2 * (loglik_t - loglik_Gaussian)),
    lr_gtc_vs_t = pmax(0, 2 * (loglik_GTC - loglik_t)),
    df_t_vs_gaussian = npar_t - npar_Gaussian,
    df_gtc_vs_t = npar_GTC - npar_t,
    p_t_vs_gaussian = stats::pchisq(lr_t_vs_gaussian, df_t_vs_gaussian,
                                    lower.tail = FALSE),
    p_gtc_vs_t = stats::pchisq(lr_gtc_vs_t, df_gtc_vs_t,
                               lower.tail = FALSE),
    AIC_selected = c("Gaussian", "t", "GTC")[
      max.col(-cbind(AIC_Gaussian, AIC_t, AIC_GTC), ties.method = "first")
    ],
    BIC_selected = c("Gaussian", "t", "GTC")[
      max.col(-cbind(BIC_Gaussian, BIC_t, BIC_GTC), ties.method = "first")
    ],
    LRT_selected = case_when(
      is.finite(p_gtc_vs_t) & p_gtc_vs_t < 0.05 ~ "GTC",
      is.finite(p_t_vs_gaussian) & p_t_vs_gaussian < 0.05 ~ "t",
      TRUE ~ "Gaussian"
    )
  )

criterion_choice_long <- model_wide %>%
  select(scenario_id, rep, sample_n, dgp, scale, nu_label, group_label,
         AIC_selected, BIC_selected, LRT_selected) %>%
  pivot_longer(ends_with("_selected"),
               names_to = "criterion", values_to = "selected_model") %>%
  mutate(
    criterion = recode(
      criterion,
      AIC_selected = "AIC",
      BIC_selected = "BIC",
      LRT_selected = "LRT sequential, alpha = 0.05"
    )
  )

model_choice <- model_results %>%
  group_by(sample_n, scenario_id, rep) %>%
  filter(!is.na(BIC)) %>%
  slice_min(BIC, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(scenario_id, rep, sample_n, selected_model = model, dgp, scale,
         nu_label, group_label)

config_table <- data.frame(
  Item = c("seed", "N", "repetitions", "risk_n", "truth_n",
           "$\\chi(u)$ thresholds", "exchangeability threshold"),
  Value = c(
    paste(smoke$config$seed, collapse = ", "),
    paste(smoke$config$n, collapse = ", "),
    smoke$config$reps,
    smoke$config$risk_n,
    smoke$config$truth_n,
    paste(smoke$config$tail_thresholds, collapse = ", "),
    sprintf("%.2f", exchangeability_alpha)
  ),
  check.names = FALSE
)

collapse_unique <- function(x) {
  paste(sort(unique(x)), collapse = ", ")
}

scenario_table <- scenario_lookup %>%
  group_by(dgp) %>%
  summarise(
    `Generated from` = first(dgp),
    scale = collapse_unique(scale),
    `group partition` = collapse_unique(group_label),
    dof = collapse_unique(nu_label),
    N = paste(n_values, collapse = ", "),
    .groups = "drop"
  ) %>%
  select(`Generated from`, scale, `group partition`, dof, N) %>%
  arrange(factor(`Generated from`, levels = c("Gaussian", "t", "GTC")))

bic_t_table_raw <- model_choice %>%
  filter(dgp == "t") %>%
  left_join(
    model_wide %>%
      transmute(scenario_id, rep, sample_n,
                gap_gtc_minus_t = BIC_GTC - BIC_t,
                gap_t_minus_gaussian = BIC_t - BIC_Gaussian),
    by = c("sample_n", "scenario_id", "rep")
  ) %>%
  mutate(bic_success = selected_model == "t") %>%
  group_by(nu_label) %>%
  summarise(
    success_count = sum(bic_success, na.rm = TRUE),
    selected_gaussian_rate = mean(selected_model == "Gaussian", na.rm = TRUE),
    selected_gtc_rate = mean(selected_model == "GTC", na.rm = TRUE),
    median_gap_gtc_minus_t = median(gap_gtc_minus_t, na.rm = TRUE),
    median_gap_t_minus_gaussian = median(gap_t_minus_gaussian, na.rm = TRUE),
    .groups = "drop"
  )

bic_t_table <- bic_t_table_raw %>%
  transmute(
    `$\\nu$` = nu_label,
    `BIC selects $t$` = success_count,
    `Selects Gaussian` = percent(selected_gaussian_rate, accuracy = 0.1),
    `Selects GTC` = percent(selected_gtc_rate, accuracy = 0.1),
    `Median $\\Delta$BIC(GTC - $t$)` = format_num(median_gap_gtc_minus_t),
    `Median $\\Delta$BIC($t$ - Gaussian)` = format_num(median_gap_t_minus_gaussian)
  )

confusion_df <- model_choice %>%
  count(sample_n, scale, dgp, selected_model, name = "count") %>%
  group_by(sample_n, scale, dgp) %>%
  mutate(rate = count / sum(count)) %>%
  ungroup()

model_selection_plot <- ggplot(confusion_df, aes(x = dgp, y = selected_model, fill = rate)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = percent(rate, accuracy = 1)), size = 3) +
  scale_fill_viridis_c(labels = percent_format()) +
  facet_grid(sample_n ~ scale) +
  labs(x = "True DGP", y = "BIC-selected model", fill = "Rate",
       title = "BIC confusion matrix") +
  theme_report() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(model_selection_plot, "ch3_bic_confusion.pdf", width = 8.5, height = 6)

criterion_success <- criterion_choice_long %>%
  mutate(success = selected_model == dgp) %>%
  group_by(criterion, sample_n, dgp) %>%
  summarise(success_rate = mean(success, na.rm = TRUE), .groups = "drop")

model_selection_success_plot <- ggplot(
  criterion_success,
  aes(x = factor(sample_n), y = success_rate, fill = criterion)
) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  facet_wrap(~ dgp) +
  scale_y_continuous(labels = percent_format()) +
  labs(
    x = "Sample size N",
    y = "Correct model-selection rate",
    fill = "Criterion",
    title = "Likelihood-based criteria model selection"
  ) +
  theme_report()
save_plot(model_selection_success_plot, "ch3_model_selection_success.pdf", width = 7.6, height = 4.2)

scenario_stability <- criterion_choice_long %>%
  group_by(criterion, sample_n, scenario_id, dgp, scale, nu_label, group_label) %>%
  summarise(
    n_selected_models = n_distinct(selected_model),
    agreement = n_selected_models == 1,
    agreement_choice = names(which.max(table(selected_model))),
    false_agreement = agreement && agreement_choice != first(dgp),
    .groups = "drop"
  )

stability_summary_raw <- scenario_stability %>%
  group_by(criterion, sample_n) %>%
  summarise(
    scenarios = n(),
    agreement_rate = mean(agreement),
    false_agreement_rate = mean(false_agreement),
    .groups = "drop"
  )

stability_summary <- stability_summary_raw %>%
  transmute(
    Criterion = criterion,
    N = sample_n,
    scenarios = scenarios,
    `Agreement rate` = percent(agreement_rate, accuracy = 0.1),
    `False agreement rate` = percent(false_agreement_rate, accuracy = 0.1)
  )

bic_gap_df <- model_wide %>%
  mutate(
    `GTC - t` = BIC_GTC - BIC_t,
    `t - Gaussian` = BIC_t - BIC_Gaussian
  ) %>%
  pivot_longer(c(`GTC - t`, `t - Gaussian`), names_to = "gap", values_to = "value")

bic_gap_plot <- ggplot(bic_gap_df, aes(x = value, fill = dgp)) +
  geom_density(alpha = 0.35, na.rm = TRUE) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  facet_grid(gap ~ scale, scales = "free_y") +
  labs(x = "BIC difference", y = "Density", fill = "True DGP",
       title = "BIC gaps show Gaussian separation and t/GTC ambiguity") +
  theme_report()
save_plot(bic_gap_plot, "ch3_bic_gap_density.pdf", width = 8.2, height = 5.2)

tail_curve_df <- tail_summary %>%
  group_by(dgp, scale, u) %>%
  summarise(
    mean_chi = mean(mean_chi, na.rm = TRUE),
    se_chi = sd(mean_chi, na.rm = TRUE) / sqrt(n()),
    mean_barchi = mean(mean_barchi, na.rm = TRUE),
    se_barchi = sd(mean_barchi, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

tail_curve_plot_df <- bind_rows(
  tail_curve_df %>%
    transmute(dgp, scale, u, statistic = "chi(u)",
              mean_value = mean_chi, se_value = se_chi),
  tail_curve_df %>%
    transmute(dgp, scale, u, statistic = "bar-chi(u)",
              mean_value = mean_barchi, se_value = se_barchi)
)

tail_threshold_plot <- ggplot(
  tail_curve_plot_df,
  aes(x = u, y = mean_value, color = dgp, group = dgp)
) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_ribbon(aes(ymin = mean_value - 1.96 * se_value,
                  ymax = mean_value + 1.96 * se_value,
                  fill = dgp),
              alpha = 0.15, color = NA) +
  facet_grid(statistic ~ scale, scales = "free_y") +
  labs(
    x = "Threshold u",
    y = "Average pairwise summary",
    color = "True DGP",
    fill = "True DGP",
    title = "Tail summaries across thresholds"
  ) +
  theme_report()
save_plot(tail_threshold_plot, "ch3_tail_threshold_curves.pdf", width = 8.8, height = 5.4)

tail_curve_base <- tail_summary %>%
  filter(sample_n == 1000, scale == "equi_0.7") %>%
  mutate(
    curve_group = case_when(
      dgp == "Gaussian" ~ "Gaussian copula",
      dgp == "t" ~ paste0("t copula, df=", nu_label),
      TRUE ~ NA_character_
    ),
    kind = case_when(
      dgp == "Gaussian" ~ "Gaussian",
      dgp == "t" ~ "t copula",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(curve_group)) %>%
  group_by(u, curve_group, kind) %>%
  summarise(
    chi = mean(mean_chi, na.rm = TRUE),
    chi_se = sd(mean_chi, na.rm = TRUE) / sqrt(n()),
    barchi = mean(mean_barchi, na.rm = TRUE),
    barchi_se = sd(mean_barchi, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

tail_curve_gtc <- tail_pairwise %>%
  filter(sample_n == 1000, scale == "equi_0.7", dgp == "GTC",
         group_label == "balanced_3v3") %>%
  group_by(scenario_id, rep, u, nu_label, pair_type) %>%
  summarise(chi = mean(chi, na.rm = TRUE),
            barchi = mean(barchi, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    curve_group = case_when(
      pair_type == "within" ~ paste0("GTC within, df=", gsub(",", "/", nu_label)),
      pair_type == "between" ~ paste0("GTC between, df=", gsub(",", "/", nu_label)),
      TRUE ~ NA_character_
    ),
    kind = ifelse(pair_type == "within", "GTC within-group", "GTC between-group")
  ) %>%
  group_by(u, curve_group, kind) %>%
  summarise(
    chi = mean(chi, na.rm = TRUE),
    chi_se = sd(chi, na.rm = TRUE) / sqrt(n()),
    barchi = mean(barchi, na.rm = TRUE),
    barchi_se = sd(barchi, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

tail_curve_all <- bind_rows(tail_curve_base, tail_curve_gtc) %>%
  mutate(
    kind = factor(kind, levels = c("Gaussian", "t copula", "GTC within-group", "GTC between-group")),
    curve_group = factor(curve_group, levels = c(
      "Gaussian copula",
      "t copula, df=3", "t copula, df=8", "t copula, df=15",
      "GTC within, df=2/8", "GTC within, df=8/15",
      "GTC between, df=2/8", "GTC between, df=8/15"
    ))
  )

plot_tail_metric <- function(df, value_col, se_col, y_label, title) {
  ggplot(df, aes(x = u, y = .data[[value_col]], color = curve_group,
                 linetype = kind, shape = kind, group = curve_group)) +
    geom_ribbon(aes(ymin = .data[[value_col]] - 1.96 * .data[[se_col]],
                    ymax = .data[[value_col]] + 1.96 * .data[[se_col]],
                    fill = curve_group),
                alpha = 0.10, color = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.85) +
    geom_point(size = 2) +
    scale_linetype_manual(values = c("dashed", "solid", "dotdash", "twodash")) +
    labs(x = "Threshold u", y = y_label, color = "Curve",
         linetype = "Copula class", shape = "Copula class", title = title) +
    guides(
      color = guide_legend(ncol = 2),
      fill = guide_legend(ncol = 2),
      linetype = guide_legend(ncol = 2),
      shape = guide_legend(ncol = 2)
    ) +
    theme_report() +
    theme(
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9),
      legend.key.width = grid::unit(1.2, "cm")
    )
}

tail_chi_plot <- plot_tail_metric(
  tail_curve_all, "chi", "chi_se", expression(chi(u)),
  expression(paste("Finite-threshold ", chi(u), " at ", N == 1000, ", equal correlation ", rho == 0.7))
)
save_plot(tail_chi_plot, "ch3_tail_chi_curves.pdf", width = 9.5, height = 6.4)

tail_barchi_plot <- plot_tail_metric(
  tail_curve_all, "barchi", "barchi_se", expression(bar(chi)(u)),
  expression(paste("Residual tail association ", bar(chi)(u), " at ", N == 1000, ", equal correlation ", rho == 0.7))
)
save_plot(tail_barchi_plot, "ch3_tail_barchi_curves.pdf", width = 9.5, height = 6.4)

gtc_09_df <- tail_pairwise %>%
  filter(sample_n == 1000, scale == "equi_0.7", dgp == "GTC",
         nu_label == "2,8", group_label == "balanced_3v3", abs(u - 0.9) < 1e-9) %>%
  group_by(rep, pair_type) %>%
  summarise(`chi(u)` = mean(chi, na.rm = TRUE),
            `bar chi(u)` = mean(barchi, na.rm = TRUE), .groups = "drop") %>%
  pivot_longer(c(`chi(u)`, `bar chi(u)`), names_to = "statistic", values_to = "value")

gtc_09_plot <- ggplot(gtc_09_df, aes(x = pair_type, y = value, fill = statistic)) +
  geom_boxplot(width = 0.55, outlier.alpha = 0.35, position = position_dodge(width = 0.7)) +
  labs(x = "Pair type", y = "Pairwise average", fill = "Statistic",
       title = "GTC nu=(2,8) balanced case at u=0.9, N=1000, rho=0.7") +
  theme_report()
save_plot(gtc_09_plot, "ch3_gtc_2_8_u09_tail_boxplot.pdf", width = 6.6, height = 4.1)

tail_residual_box <- tail_screen %>%
  filter(sample_n == 1000) %>%
  mutate(dgp_label = ifelse(nu_label == "none", dgp, paste(dgp, nu_label)))

tail_residual_box_plot <- ggplot(tail_residual_box, aes(x = dgp_label, y = max_tail_gaussian_residual, fill = dgp)) +
  geom_hline(yintercept = residual_cutoff, linetype = "dashed") +
  geom_boxplot(width = 0.62, outlier.alpha = 0.35) +
  facet_wrap(~ scale, scales = "free_y") +
  labs(x = "True DGP / degrees of freedom", y = "Max Gaussian-null residual",
       fill = "True DGP",
       title = "Sample-level max chi residual relative to fitted Gaussian null, N = 1000") +
  theme_report() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(tail_residual_box_plot, "ch3_tail_residual_boxplot.pdf", width = 8.2, height = 5.2)

tail_residual_rate <- tail_screen %>%
  group_by(sample_n, dgp) %>%
  summarise(
    rate_over_cutoff = mean(max_tail_gaussian_residual > residual_cutoff, na.rm = TRUE),
    mean_residual = mean(max_tail_gaussian_residual, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  pivot_longer(c(rate_over_cutoff, mean_residual), names_to = "statistic", values_to = "value") %>%
  mutate(statistic = recode(statistic,
                            rate_over_cutoff = "Gaussian-null over-cutoff rate",
                            mean_residual = "Mean residual"))

tail_residual_rate_plot <- ggplot(tail_residual_rate,
                                  aes(x = sample_n, y = value, color = dgp, group = dgp)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2) +
  facet_wrap(~ statistic, scales = "free_y") +
  scale_x_continuous(breaks = n_values) +
  labs(x = "Sample size N", y = "Value", color = "True DGP",
       title = "Gaussian-null tail residual summaries by sample size") +
  theme_report()
save_plot(tail_residual_rate_plot, "ch3_tail_residual_rate_mean.pdf", width = 7.4, height = 4.1)

pair_type_table <- bind_rows(lapply(scenarios, function(x) {
  group <- x$true_group
  idx <- which(upper.tri(matrix(FALSE, length(group), length(group))), arr.ind = TRUE)
  data.frame(
    scenario_id = x$label,
    i = idx[, 1],
    j = idx[, 2],
    pair_type = ifelse(group[idx[, 1]] == group[idx[, 2]], "within", "between"),
    stringsAsFactors = FALSE
  )
}))

dataset_grid <- expand.grid(
  sample_n = n_values,
  scenario_index = seq_along(scenarios),
  rep = seq_len(smoke$config$reps),
  KEEP.OUT.ATTRS = FALSE
) %>%
  arrange(sample_n, scenario_index, rep)

cvm_full <- env_flag("CH3_CVM_FULL", TRUE)
cvm_max_datasets <- env_int("CH3_CVM_MAX_DATASETS", if (cvm_full) nrow(dataset_grid) else 240L)
cvm_sim_reps <- env_int("CH3_CVM_SIM_REPS", 50L)
cvm_cache_path <- file.path(data_dir, "ch3_cvm_exchangeability.rds")

read_cvm_cache <- function(path) {
  if (file.exists(path)) {
    readRDS(path)
  } else {
    data.frame()
  }
}

dataset_key <- function(sample_n, scenario_index, rep) {
  paste(sample_n, scenario_index, rep, sep = "__")
}

cvm_exchangeability_for_dataset <- function(sample_n, scenario_index, rep_id, cvm_N) {
  spec <- scenarios[[scenario_index]]
  seed_value <- as.integer((as.numeric(smoke$config$seed) + sample_n * 1009 +
                              scenario_index * 9176 + rep_id * 37) %% .Machine$integer.max)
  set.seed(seed_value)
  U <- simulate_scenario(spec, sample_n)
  idx <- which(upper.tri(matrix(FALSE, ncol(U), ncol(U))), arr.ind = TRUE)
  rows <- vector("list", nrow(idx))
  for (k in seq_len(nrow(idx))) {
    timer <- proc.time()[["elapsed"]]
    pair <- idx[k, ]
    test <- tryCatch(
      copula::exchTest(U[, pair, drop = FALSE], N = cvm_N),
      error = function(e) e
    )
    elapsed <- proc.time()[["elapsed"]] - timer
    rows[[k]] <- data.frame(
      sample_n = sample_n,
      scenario_id = spec$label,
      rep = rep_id,
      dgp = spec$dgp,
      scale = spec$scale,
      nu_label = spec$nu_label,
      group_label = spec$group_label,
      i = pair[1],
      j = pair[2],
      pair_type = ifelse(spec$true_group[pair[1]] == spec$true_group[pair[2]], "within", "between"),
      cvm_statistic = if (inherits(test, "error")) NA_real_ else unname(test$statistic),
      p_value = if (inherits(test, "error")) NA_real_ else test$p.value,
      elapsed_sec = elapsed,
      cvm_N = cvm_N,
      seed = seed_value,
      error = if (inherits(test, "error")) conditionMessage(test) else NA_character_,
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows)
  out$p_adj <- p.adjust(out$p_value, method = "BH")
  out$reject_5pct <- out$p_adj < exchangeability_alpha
  out
}

cvm_results <- read_cvm_cache(cvm_cache_path)
if (!nrow(cvm_results) || !"dataset_id" %in% names(cvm_results)) {
  cvm_results$dataset_id <- character(nrow(cvm_results))
}
if (!"cvm_N" %in% names(cvm_results)) {
  cvm_results$cvm_N <- NA_integer_
}
completed <- unique(cvm_results$dataset_id[cvm_results$cvm_N == cvm_sim_reps])
dataset_grid <- dataset_grid %>%
  mutate(dataset_id = dataset_key(sample_n, scenario_index, rep)) %>%
  slice_head(n = cvm_max_datasets)

missing_grid <- dataset_grid %>% filter(!(dataset_id %in% completed))
if (nrow(missing_grid)) {
  log_msg("Computing CvM exchangeability cache for ", nrow(missing_grid),
          " dataset(s), exchTest N=", cvm_sim_reps)
}
for (row_idx in seq_len(nrow(missing_grid))) {
  g <- missing_grid[row_idx, ]
  one <- cvm_exchangeability_for_dataset(g$sample_n, g$scenario_index, g$rep, cvm_sim_reps)
  one$dataset_id <- g$dataset_id
  cvm_results <- bind_rows(cvm_results, one)
  if (row_idx %% 5 == 0 || row_idx == nrow(missing_grid)) {
    saveRDS(cvm_results, cvm_cache_path)
    log_msg("Saved CvM cache: ", n_distinct(cvm_results$dataset_id), " dataset(s)")
  }
}
saveRDS(cvm_results, cvm_cache_path)

cvm_results <- cvm_results %>%
  filter(cvm_N == cvm_sim_reps) %>%
  mutate(pair_type_for_summary = ifelse(dgp == "GTC", pair_type, "all pairs"))

cvm_n1000 <- cvm_results %>% filter(sample_n == 1000)
if (!nrow(cvm_n1000)) {
  cvm_n1000 <- cvm_results %>% filter(sample_n == max(sample_n, na.rm = TRUE))
}

cvm_pvalue_df <- cvm_n1000 %>%
  mutate(
    pvalue_group = case_when(
      dgp == "GTC" ~ paste("GTC", pair_type),
      TRUE ~ dgp
    ),
    pvalue_group = factor(pvalue_group, levels = c("Gaussian", "t", "GTC within", "GTC between"))
  )

cvm_pvalue_plot <- ggplot(cvm_pvalue_df, aes(x = p_adj, color = pvalue_group)) +
  stat_ecdf(linewidth = 0.9, na.rm = TRUE) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "BH-adjusted CvM p-value", y = "Empirical CDF",
       color = "DGP / pair type",
       title = "CvM exchangeability p-value distribution, N = 1000") +
  theme_report()
save_plot(cvm_pvalue_plot, "ch3_cvm_pvalue_ecdf_n1000.pdf", width = 7.2, height = 4.2)

cvm_summary <- cvm_results %>%
  group_by(sample_n, dgp, pair_type_for_summary) %>%
  summarise(
    pair_tests = n(),
    rejection_rate = mean(reject_5pct, na.rm = TRUE),
    median_statistic = median(cvm_statistic, na.rm = TRUE),
    .groups = "drop"
  )

cvm_rejection_plot <- ggplot(cvm_summary,
                             aes(x = dgp, y = rejection_rate, fill = pair_type_for_summary)) +
  geom_col(position = position_dodge(width = 0.7), color = "white", linewidth = 0.2) +
  facet_wrap(~ sample_n) +
  scale_y_continuous(labels = percent_format()) +
  labs(x = "True DGP", y = "CvM rejection rate", fill = "Pair type",
       title = "CvM exchangeability rejection by DGP") +
  theme_report()
save_plot(cvm_rejection_plot, "ch3_cvm_rejection_by_dgp.pdf", width = 7.4, height = 4.3)

chosen_heatmap <- cvm_results %>%
  filter(sample_n == 1000,
         (dgp == "Gaussian" & nu_label == "none") |
           (dgp == "t" & nu_label == "3") |
           (dgp == "GTC" & nu_label == "2,8" & group_label == "balanced_3v3")) %>%
  group_by(dgp, scale) %>%
  mutate(chosen_rep = min(rep, na.rm = TRUE)) %>%
  ungroup() %>%
  filter(rep == chosen_rep) %>%
  mutate(model_case = case_when(
    dgp == "Gaussian" ~ "Gaussian",
    dgp == "t" ~ "t, df=3",
    TRUE ~ "GTC, df=(2,8)"
  ))

if (nrow(chosen_heatmap)) {
  heatmap_mirror <- chosen_heatmap %>%
    select(model_case, scale, i, j, cvm_statistic) %>%
    bind_rows(chosen_heatmap %>%
                transmute(model_case, scale, i = j, j = i, cvm_statistic)) %>%
    bind_rows(chosen_heatmap %>%
                distinct(model_case, scale) %>%
                tidyr::expand_grid(i = 1:6, j = 1:6) %>%
                filter(i == j) %>%
                mutate(cvm_statistic = NA_real_))
} else {
  heatmap_mirror <- data.frame(
    model_case = "CvM cache subset has no selected N=1000 cases",
    scale = "debug",
    i = 1,
    j = 1,
    cvm_statistic = NA_real_
  )
}

cvm_heatmap_plot <- ggplot(heatmap_mirror, aes(x = factor(j), y = factor(i), fill = cvm_statistic)) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_grid(model_case ~ scale) +
  coord_equal() +
  scale_fill_viridis_c(option = "C", na.value = "grey94") +
  labs(x = "Variable", y = "Variable", fill = "CvM statistic",
       title = "Selected-sample CvM exchangeability statistic heatmaps, N = 1000") +
  theme_report()
save_plot(cvm_heatmap_plot, "ch3_cvm_statistic_heatmaps_n1000.pdf", width = 8.6, height = 5.4)

cvm_dataset_summary <- cvm_results %>%
  group_by(sample_n, scenario_id, rep, dgp, scale, nu_label, group_label) %>%
  summarise(
    any_cvm_reject = any(reject_5pct, na.rm = TRUE),
    cvm_rejection_rate = mean(reject_5pct, na.rm = TRUE),
    cvm_sec = sum(elapsed_sec, na.rm = TRUE),
    .groups = "drop"
  )

sample_size_summary <- tail_screen %>%
  group_by(sample_n, scenario_id, rep, dgp, scale, nu_label, group_label) %>%
  summarise(tail_over_cutoff = max(max_tail_gaussian_residual, na.rm = TRUE) > residual_cutoff,
            .groups = "drop") %>%
  left_join(cvm_dataset_summary,
            by = c("sample_n", "scenario_id", "rep", "dgp", "scale", "nu_label", "group_label")) %>%
  left_join(model_choice %>%
              transmute(sample_n, scenario_id, rep, bic_right_choice = selected_model == dgp),
            by = c("sample_n", "scenario_id", "rep")) %>%
  group_by(dgp, sample_n) %>%
  summarise(
    datasets = n(),
    `BIC right choice rate` = mean(bic_right_choice, na.rm = TRUE),
    `Gaussian-null over-cutoff rate` = mean(tail_over_cutoff, na.rm = TRUE),
    `CvM rejection rate` = mean(any_cvm_reject, na.rm = TRUE),
    .groups = "drop"
  )

runtime_summary <- timing_results %>%
  left_join(cvm_dataset_summary %>%
              select(sample_n, scenario_id, rep, cvm_sec),
            by = c("sample_n", "scenario_id", "rep")) %>%
  group_by(sample_n) %>%
  summarise(
    `Likelihood fitting` = median(fit_sec, na.rm = TRUE),
    `Tail summaries` = median(tail_sec, na.rm = TRUE),
    `CvM exchangeability` = median(cvm_sec, na.rm = TRUE),
    `AR/bootstrap` = median(ar_sec + consensus_sec, na.rm = TRUE),
    `Risk simulation` = median(risk_sec, na.rm = TRUE),
    `Total pilot row` = median(total_sec, na.rm = TRUE),
    .groups = "drop"
  )

risk_table <- risk_results %>%
  filter(sample_n == 1000, level == 0.99) %>%
  group_by(dgp, model) %>%
  summarise(
    VaR = mean(VaR, na.rm = TRUE),
    ES = mean(ES, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(dgp, model)

tables <- list(
  config = config_table,
  scenarios = scenario_table,
  stability_summary = stability_summary,
  bic_t = bic_t_table,
  cvm_summary = cvm_summary,
  sample_size_summary = sample_size_summary,
  runtime_summary = runtime_summary,
  risk_table = risk_table
)
saveRDS(tables, file.path(data_dir, "ch3_latex_tables.rds"))

write_latex_table(config_table, file.path(data_dir, "table_config.tex"), align = "ll")
write_latex_table(scenario_table, file.path(data_dir, "table_scenarios.tex"), align = "lllll")
write_latex_table(stability_summary, file.path(data_dir, "table_model_selection_stability.tex"),
                  align = "lrrrr")
write_latex_table(bic_t_table, file.path(data_dir, "table_bic_t.tex"), align = "lrrrrr",
                  escape_header = FALSE)

for (dgp_value in unique(sample_size_summary$dgp)) {
  tbl_raw <- sample_size_summary %>%
    filter(dgp == dgp_value) %>%
    arrange(sample_n)
  rate_cols <- c("BIC right choice rate", "Gaussian-null over-cutoff rate", "CvM rejection rate")
  tbl <- tbl_raw %>%
    mutate(across(all_of(rate_cols), ~ fmt_rate_se(.x, datasets))) %>%
    transmute(
      N = sample_n,
      datasets = datasets,
      `BIC right choice` = `BIC right choice rate`,
      `Tail over cutoff` = `Gaussian-null over-cutoff rate`,
      `CvM rejection` = `CvM rejection rate`
    )
  for (col in c("BIC right choice", "Tail over cutoff", "CvM rejection")) {
    raw_col <- switch(col,
                      `BIC right choice` = "BIC right choice rate",
                      `Tail over cutoff` = "Gaussian-null over-cutoff rate",
                      `CvM rejection` = "CvM rejection rate")
    max_value <- max(tbl_raw[[raw_col]], na.rm = TRUE)
    is_max <- !is.na(tbl_raw[[raw_col]]) & tbl_raw[[raw_col]] == max_value
    tbl[[col]][is_max] <- paste0("\\textbf{", tbl[[col]][is_max], "}")
  }
  write_latex_table(tbl, file.path(data_dir, paste0("table_sample_size_", dgp_value, ".tex")),
                    align = "rrrrr", escape_values = FALSE)
}

runtime_table <- runtime_summary %>%
  mutate(across(-sample_n, ~ format_num(.x, digits = 2))) %>%
  rename(N = sample_n)
write_latex_table(runtime_table, file.path(data_dir, "table_runtime.tex"), align = "rrrrrrr")

risk_table_tex <- risk_table %>%
  transmute(DGP = dgp, model = model, VaR = format_num(VaR), ES = format_num(ES))
write_latex_table(risk_table_tex, file.path(data_dir, "table_risk_appendix.tex"), align = "llrr")

cvm_summary_table <- cvm_summary %>%
  transmute(N = sample_n, DGP = dgp, `pair type` = pair_type_for_summary,
            `pair tests` = pair_tests,
            `CvM rejection` = fmt_rate_se(rejection_rate, pair_tests),
            `median statistic` = format_num(median_statistic))
write_latex_table(cvm_summary_table, file.path(data_dir, "table_cvm_summary.tex"),
                  align = "lllrll", escape_values = FALSE)

log_msg("Wrote chapter 3 LaTeX assets to ", chapter_dir)
