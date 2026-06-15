suppressPackageStartupMessages({
  library(ggplot2)
})

root <- "scripts/chapter4/AR_Codex"
prod_dir <- file.path(root, "results", "bootstrap_uncertainty_v2", "production")
bic_dir <- file.path(root, "results", "bic_queue", "uncertainty_v2_confirm")
nu_dir <- file.path(root, "results", "nu_queue", "uncertainty_v2_confirm")
out_dir <- file.path(root, "report", "generated")
fig_dir <- file.path(root, "report", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

focus_methods <- c("V01", "V04", "V09a", "C01_V07_V01", "C02_V07_V04")
method_labels <- c(
  V01 = "V01",
  V04 = "V04",
  V09a = "V09a",
  C01_V07_V01 = "C01",
  C02_V07_V04 = "C02"
)
truth_labels <- c(
  gt_small_gap = "small gap",
  gt_medium_gap = "medium gap",
  gt_large_gap = "large gap",
  t_small_nu = "t null, nu=3",
  t_large_nu = "t null, nu=15"
)
scenario_labels <- c(
  ar1_neg_075 = "AR1(-0.75)",
  equicorr_neg_005 = "eq(-0.05)",
  equicorr_neg_010 = "eq(-0.10)",
  signed_factor_050 = "signed factor"
)

read_csv <- function(name, dir = prod_dir) {
  path <- file.path(dir, name)
  if (!file.exists(path)) stop("Missing required artifact: ", path)
  read.csv(path, check.names = FALSE)
}

write_out <- function(x, name) {
  write.csv(x, file.path(out_dir, name), row.names = FALSE)
}

mean_na <- function(x) mean(x, na.rm = TRUE)
median_na <- function(x) median(x, na.rm = TRUE)
min_na <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
max_na <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

sig <- read_csv("truth_signature_summary.csv")
pd <- read_csv("pair_distance_uncertainty.csv")
cc <- read_csv("coclustering_stability.csv")
rank_stab <- read_csv("rank_stability.csv")
sigma_diag <- read_csv("sigma_diagnostics.csv")

pd_focus <- pd[pd$method %in% focus_methods, ]
sig_focus <- sig[sig$method %in% focus_methods, ]
cc_focus <- cc[cc$method %in% focus_methods, ]

# Bootstrap distance and sample-size sensitivity.
distance_sensitivity <- aggregate(
  cbind(median, iqr, se) ~ truth_role + sample_size + method,
  pd_focus,
  mean_na
)
names(distance_sensitivity)[names(distance_sensitivity) == "median"] <- "median_distance"
names(distance_sensitivity)[names(distance_sensitivity) == "iqr"] <- "iqr_distance"
names(distance_sensitivity)[names(distance_sensitivity) == "se"] <- "se_distance"
write_out(distance_sensitivity, "distance_sensitivity_focus.csv")

distance_sensitivity_grouped <- aggregate(
  cbind(median_distance, iqr_distance, se_distance) ~ truth_role + sample_size,
  distance_sensitivity,
  mean_na
)
write_out(distance_sensitivity_grouped, "distance_sensitivity_by_role.csv")

p <- ggplot(distance_sensitivity_grouped,
            aes(x = factor(sample_size), y = iqr_distance, group = truth_role,
                color = truth_role)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  scale_color_manual(values = c(grouped = "#1B6CA8", t_null = "#8A5A00")) +
  labs(x = "sample size", y = "mean bootstrap IQR of pair distances",
       color = "truth role") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path(fig_dir, "uncertainty_iqr_by_sample_size.png"), p,
       width = 5.5, height = 3.2, dpi = 300)

# Sigma/sign robustness at n = 1000.
sig_n1000 <- sig_focus[sig_focus$sample_size == 1000 & sig_focus$truth_role == "grouped", ]
sigma_method <- aggregate(
  cbind(oracle_ARI, ARI_knee, K_knee, separation, prob_between_gt_within) ~ scenario + method,
  sig_n1000,
  mean_na
)
sigma_method$scenario_label <- scenario_labels[sigma_method$scenario]
sigma_method$method_label <- method_labels[sigma_method$method]
write_out(sigma_method, "sigma_method_grouped_n1000.csv")

best_oracle <- do.call(rbind, lapply(split(sigma_method, sigma_method$scenario), function(x) {
  x[which.max(x$oracle_ARI), c("scenario", "method", "oracle_ARI", "ARI_knee", "K_knee")]
}))
best_oracle$criterion <- "oracle_ARI"
best_knee <- do.call(rbind, lapply(split(sigma_method, sigma_method$scenario), function(x) {
  x[which.max(x$ARI_knee), c("scenario", "method", "oracle_ARI", "ARI_knee", "K_knee")]
}))
best_knee$criterion <- "ARI_knee"
best_by_scenario <- rbind(best_oracle, best_knee)
write_out(best_by_scenario, "best_method_by_scenario_n1000.csv")

sigma_long <- rbind(
  data.frame(sigma_method[, c("scenario", "scenario_label", "method", "method_label")],
             metric = "oracle ARI", value = sigma_method$oracle_ARI),
  data.frame(sigma_method[, c("scenario", "scenario_label", "method", "method_label")],
             metric = "Knee-WCSS ARI", value = sigma_method$ARI_knee)
)
p <- ggplot(sigma_long, aes(x = method_label, y = value, fill = method_label)) +
  geom_col(width = 0.72) +
  facet_grid(metric ~ scenario_label) +
  scale_fill_manual(values = c(V01 = "#5B7C99", V04 = "#79A35A", V09a = "#B9792E",
                               C01 = "#7C5CA8", C02 = "#A84E5A")) +
  labs(x = NULL, y = "ARI", fill = "method") +
  theme_minimal(base_size = 9) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        axis.text.x = element_text(angle = 35, hjust = 1))
ggsave(file.path(fig_dir, "sigma_method_ari_n1000.png"), p,
       width = 7.3, height = 4.2, dpi = 300)

# Co-clustering and variable-level stability.
truth_group <- function(truth_case) {
  if (grepl("^t_", truth_case)) rep(1L, 9L) else c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 4L)
}
cc_focus$pair_type <- NA_character_
for (tc in unique(cc_focus$truth_case)) {
  labs <- truth_group(tc)
  idx <- cc_focus$truth_case == tc
  cc_focus$pair_type[idx] <- ifelse(
    labs[cc_focus$i[idx]] == labs[cc_focus$j[idx]], "within_truth", "between_truth"
  )
}
cc_n1000 <- cc_focus[cc_focus$sample_size == 1000, ]
cluster_stability <- aggregate(value ~ scenario + truth_case + method + pair_type,
                               cc_n1000, mean_na)
cluster_wide <- reshape(cluster_stability,
                        idvar = c("scenario", "truth_case", "method"),
                        timevar = "pair_type", direction = "wide")
names(cluster_wide) <- sub("^value\\.", "", names(cluster_wide))
cluster_wide$stability_contrast <- cluster_wide$within_truth - cluster_wide$between_truth
write_out(cluster_wide, "cluster_stability_n1000.csv")

var_rows <- list()
for (key in seq_len(nrow(unique(cc_n1000[c("scenario", "truth_case", "method")])))) {
  keys <- unique(cc_n1000[c("scenario", "truth_case", "method")])[key, ]
  sub <- cc_n1000[
    cc_n1000$scenario == keys$scenario &
      cc_n1000$truth_case == keys$truth_case &
      cc_n1000$method == keys$method, ]
  labs <- truth_group(keys$truth_case)
  for (i in seq_len(9L)) {
    pair <- sub[sub$i == i | sub$j == i, ]
    other <- ifelse(pair$i == i, pair$j, pair$i)
    agree <- ifelse(labs[i] == labs[other], pair$value, 1 - pair$value)
    var_rows[[length(var_rows) + 1L]] <- data.frame(
      scenario = keys$scenario,
      truth_case = keys$truth_case,
      truth_role = ifelse(grepl("^t_", keys$truth_case), "t_null", "grouped"),
      method = keys$method,
      variable = i,
      variable_stability = mean_na(agree),
      mean_coclustering = mean_na(pair$value)
    )
  }
}
variable_stability <- do.call(rbind, var_rows)
write_out(variable_stability, "variable_stability_n1000.csv")
variable_bottom <- aggregate(variable_stability ~ truth_role + method + variable,
                             variable_stability, mean_na)
variable_bottom <- variable_bottom[order(variable_bottom$truth_role, variable_bottom$method,
                                         variable_bottom$variable_stability), ]
write_out(variable_bottom, "variable_stability_ranked_n1000.csv")

p <- ggplot(variable_bottom[variable_bottom$truth_role == "grouped", ],
            aes(x = factor(variable), y = variable_stability, fill = method)) +
  geom_col(position = "dodge", width = 0.75) +
  scale_fill_manual(values = c(V01 = "#5B7C99", V04 = "#79A35A", V09a = "#B9792E",
                               C01_V07_V01 = "#7C5CA8", C02_V07_V04 = "#A84E5A"),
                    labels = method_labels) +
  labs(x = "variable", y = "mean variable-level stability", fill = "method") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave(file.path(fig_dir, "variable_stability_grouped_n1000.png"), p,
       width = 6.2, height = 3.4, dpi = 300)

# t-null signature comparison.
tnull_sig <- sig_focus[sig_focus$sample_size == 1000, ]
tnull_comp <- aggregate(cbind(K_knee, within_mean, oracle_ARI, ARI_knee) ~ truth_role + truth_case + method,
                        tnull_sig, mean_na)
write_out(tnull_comp, "truth_signature_focus_n1000.csv")

pdat <- tnull_comp
pdat$truth_label <- ifelse(pdat$truth_role == "grouped", "grouped-t", "ordinary t")
p <- ggplot(pdat, aes(x = method, y = K_knee, fill = truth_label)) +
  geom_col(position = "dodge", width = 0.72) +
  scale_fill_manual(values = c("grouped-t" = "#1B6CA8", "ordinary t" = "#8A5A00")) +
  labs(x = NULL, y = "mean Knee-WCSS selected K", fill = "truth") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        axis.text.x = element_text(angle = 35, hjust = 1))
ggsave(file.path(fig_dir, "tnull_vs_grouped_knee_k_n1000.png"), p,
       width = 5.8, height = 3.4, dpi = 300)

# BIC/Knee confirmation.
bic_path <- file.path(bic_dir, "layer1_replicates_with_bic_warm_joint_default.csv")
nu_path <- file.path(nu_dir, "nu_mae_results_warm_joint_default.csv")
if (file.exists(bic_path)) {
  bic <- read.csv(bic_path, check.names = FALSE)
  bic$K_true <- ifelse(bic$truth_role == "t_null", 1, 4)
  bic$K_error_knee <- abs(bic$K_knee - bic$K_true)
  bic$K_error_bic <- abs(bic$K_bic - bic$K_true)
  bic_focus <- bic[bic$method %in% c(focus_methods, "V07"), ]
  bic_summary <- aggregate(
    cbind(K_knee, K_bic, K_error_knee, K_error_bic, ARI_knee, ARI_bic, oracle_ARI) ~
      scenario + truth_role + method,
    bic_focus,
    mean_na
  )
  range_summary <- aggregate(
    cbind(K_knee, K_bic) ~ scenario + truth_role + method,
    bic_focus,
    function(x) paste0(min_na(x), "-", max_na(x))
  )
  names(range_summary)[names(range_summary) == "K_knee"] <- "K_knee_range"
  names(range_summary)[names(range_summary) == "K_bic"] <- "K_bic_range"
  bic_summary <- merge(bic_summary, range_summary,
                       by = c("scenario", "truth_role", "method"), all.x = TRUE)
  write_out(bic_summary, "bic_k_confirmation_summary.csv")
}
if (file.exists(nu_path)) {
  nu <- read.csv(nu_path, check.names = FALSE)
  nu_focus <- nu[nu$method %in% c(focus_methods, "V07"), ]
  nu_summary <- aggregate(cbind(mae_variable, max_abs_error_variable) ~ method + selection_source,
                          nu_focus, mean_na)
  write_out(nu_summary, "nu_confirmation_summary.csv")
}

# Scenario diagnostics compact table.
sigma_summary <- aggregate(
  cbind(min_eigen, condition_number, negative_offdiag_prop, mean_positive_rho, mean_negative_rho) ~ scenario,
  sigma_diag,
  mean_na
)
write_out(sigma_summary, "sigma_diagnostics_compact.csv")

cat("Report assets written to", out_dir, "and", fig_dir, "\n")
