# ==============================================================================
# FILE:    Plot2_NuHat_BandPlot.R
# PURPOSE: 9-variable line plot with 95% CI bands for nu_hat across N values.
#          Band type: Normal CI  (mean ± 1.96 × SE)  — default; see note below.
#          Based on Method1_Example1_BandPlot.rds  (array [30 × 6 × 9])
#
# CI NOTE: Two options are implemented; set CI_TYPE to switch.
#   "normal"   — mean ± 1.96 * (sd / sqrt(R))   [DEFAULT: more stable at R=30]
#   "empirical"— 2.5th / 97.5th percentile across the R reps
#   See script comments for the trade-off discussion.
# ==============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# ── 0.  Options ───────────────────────────────────────────────────────────────
CI_TYPE  <- "normal"                            # "normal" or "empirical"
fig_dir <- "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Plots/chapter4"
rds_path <- file.path(fig_dir, "Method1_Example1_BandPlot.rds")

fig_path <- paste0("Plot2_NuHat_BandPlot_", CI_TYPE, ".png")
fig_path <- file.path(fig_dir, fig_path)

# ── 1.  Load data ─────────────────────────────────────────────────────────────
nu_hat_array <- readRDS(rds_path)   # dim: [R=30, n_N=6, d=9]
stopifnot(length(dim(nu_hat_array)) == 3)

R        <- dim(nu_hat_array)[1]
N_values <- c(50, 100, 200, 300, 500, 1000)
d        <- dim(nu_hat_array)[3]
var_labs <- paste0("v", seq_len(d))

# True parameters
dof_true <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)
grp_true <- c(1, 1, 2, 2, 3, 3,  4,  4,  4)

# ── 2.  Colour palette ────────────────────────────────────────────────────────
#  Group 1 (v1,v2):  reds       Group 2 (v3,v4): blues
#  Group 3 (v5,v6):  greens     Group 4 (v7-v9): purples
group_colors <- list(
  `1` = c("#CC0000", "#FF7777"),
  `2` = c("#0033CC", "#6699FF"),
  `3` = c("#006600", "#55BB55"),
  `4` = c("#660099", "#9933CC", "#CC99EE")
)

grp_counter <- integer(4)
var_colors  <- character(d)
for (v in seq_len(d)) {
  g <- grp_true[v]
  grp_counter[g] <- grp_counter[g] + 1
  var_colors[v]  <- group_colors[[as.character(g)]][grp_counter[g]]
}

# ── 3.  Compute summary statistics ───────────────────────────────────────────
# Aggregate over dimension 1 (reps) -> [n_N x d] matrices
nu_mean <- apply(nu_hat_array, c(2, 3), mean, na.rm = TRUE)
nu_sd   <- apply(nu_hat_array, c(2, 3), sd,   na.rm = TRUE)
nu_n    <- apply(!is.na(nu_hat_array), c(2, 3), sum)

if (CI_TYPE == "normal") {
  nu_se    <- nu_sd / sqrt(pmax(nu_n, 1L))
  nu_lower <- nu_mean - 1.96 * nu_se
  nu_upper <- nu_mean + 1.96 * nu_se
  band_label <- "95% CI  (mean +/- 1.96 x SE)"
} else {
  nu_lower <- apply(nu_hat_array, c(2, 3), quantile, probs = 0.025, na.rm = TRUE)
  nu_upper <- apply(nu_hat_array, c(2, 3), quantile, probs = 0.975, na.rm = TRUE)
  band_label <- "95% empirical CI  (2.5th-97.5th percentile)"
}

# ── 4.  Build long data frame ─────────────────────────────────────────────────
make_df <- function(mat, name) {
  as.data.frame(mat) |>
    setNames(var_labs) |>
    mutate(N = N_values) |>
    pivot_longer(-N, names_to = "var", values_to = name)
}

df_mean  <- make_df(nu_mean,  "mean")
df_lower <- make_df(nu_lower, "lower")
df_upper <- make_df(nu_upper, "upper")

df_plot <- df_mean |>
  left_join(df_lower, by = c("N", "var")) |>
  left_join(df_upper, by = c("N", "var")) |>
  mutate(
    var      = factor(var, levels = var_labs),
    var_idx  = as.integer(var),
    color    = var_colors[var_idx],
    dof_lab  = dof_true[var_idx],
    # cap CI at [0, 20] for display
    upper_cap = pmin(upper, 20),
    lower_cap = pmax(lower, 0)
  )

# ── 5.  Reference-line data ───────────────────────────────────────────────────
ref_hues    <- c("#CC0000", "#0033CC", "#006600", "#660099")
true_levels <- c(2, 5, 8, 15)

df_ref <- data.frame(
  nu_true = true_levels,
  color   = ref_hues
)

# ── 6.  Legend labels ─────────────────────────────────────────────────────────
leg_labels <- paste0(var_labs, "  (nu=", dof_true, ")")
names(var_colors) <- var_labs

# ── 7.  Line-type mapping (solid / dashed within group) ──────────────────────
var_lty <- c("solid", "dashed",          # group 1
             "solid", "dashed",          # group 2
             "solid", "dashed",          # group 3
             "solid", "dashed", "dotted")# group 4
names(var_lty) <- var_labs

# ── 8.  Build plot ────────────────────────────────────────────────────────────
p <- ggplot(df_plot, aes(x = N, group = var)) +
  
  # Reference lines (faint, behind everything)
  geom_hline(
    data        = df_ref,
    aes(yintercept = nu_true),
    colour      = df_ref$color,
    linetype    = "dashed",
    alpha       = 0.30,
    linewidth   = 0.7,
    inherit.aes = FALSE
  ) +
  
  # CI bands
  geom_ribbon(
    aes(ymin = lower_cap, ymax = upper_cap, fill = var),
    alpha  = 0.18,
    colour = NA
  ) +
  
  # Mean lines with points
  geom_line(
    aes(y = mean, colour = var, linetype = var),
    linewidth = 0.90
  ) +
  geom_point(
    aes(y = mean, colour = var),
    size = 1.8, shape = 19
  ) +
  
  # Scales
  scale_colour_manual(
    values = var_colors,
    labels = leg_labels,
    name   = "Variable  (true nu)"
  ) +
  scale_fill_manual(
    values = var_colors,
    labels = leg_labels,
    name   = "Variable  (true nu)"
  ) +
  scale_linetype_manual(
    values = var_lty,
    labels = leg_labels,
    name   = "Variable  (true nu)"
  ) +
  scale_x_continuous(
    breaks = N_values,
    labels = as.character(N_values),
    trans  = "log10",        # log scale spreads small-N ticks nicely
    name   = "Sample size  N"
  ) +
  scale_y_continuous(
    limits = c(0, 10),
    breaks = c(0, 2, 5, 8, 10, 15, 20),
    name   = "nu-hat"
  ) +
  
  labs(
    title   = "nu-hat estimates across sample sizes  -- grouped-t copula  (R = 30)",
    caption = paste0(
      "R = 30 independent replicates per N.  ",
      "Shaded bands: ", band_label, ".  ",
      "Faint dashed lines: true nu values (matching group colour).  ",
      "y-axis capped at 20."
    )
  ) +
  
  guides(
    colour   = guide_legend(ncol = 3, override.aes = list(linewidth = 1.2)),
    fill     = guide_legend(ncol = 3),
    linetype = guide_legend(ncol = 3)
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major   = element_line(colour = "grey92", linewidth = 0.35),
    plot.title         = element_text(size = 12, hjust = 0.5,
                                      margin = margin(b = 5)),
    plot.caption       = element_text(size = 7.5, colour = "grey40",
                                      hjust = 0, margin = margin(t = 6)),
    legend.position    = "right",
    legend.title       = element_text(size = 9),
    legend.text        = element_text(size = 8.5),
    legend.key.width   = unit(1.4, "cm"),
    axis.title         = element_text(size = 10)
  )

# ── 9.  Save ──────────────────────────────────────────────────────────────────
ggsave(fig_path, p,
       width = 10, height = 5.6, units = "in", device = "pdf")

message("Saved: ", fig_path)


# ==============================================================================
# CI CHOICE RATIONALE (printed to console)
# ==============================================================================
cat("
=== CI Choice Note ===
NORMAL CI  (mean +/- 1.96 x SE):
  + Stable with small R: at R=30, SE = sd/sqrt(30) is a consistent estimator
    with reasonable precision.  Bands change smoothly with N.
  + Appropriate for summarising precision of the MEAN estimate across reps.
  - Symmetric; slightly underestimates uncertainty when nu_hat is right-skewed
    (common for large true-nu variables at small N).

EMPIRICAL (percentile) CI  (2.5th-97.5th quantile across R reps):
  + No distributional assumption; automatically captures asymmetry.
  - With R=30, the 2.5th pctile is effectively the minimum and the 97.5th is
    nearly the maximum.  Bounds are dominated by 1-2 extreme observations and
    jump erratically between N values, potentially misleading the reader.
  - More appropriate for characterising the spread of individual-rep outcomes
    than the precision of the mean.

RECOMMENDATION at R=30:
  Use NORMAL CI.  It is more stable and conveys the intended message
  (how precisely is the mean nu_hat estimated?) more cleanly.
  If R >= 200, empirical CI becomes competitive and handles skewness better.
  Switch by setting CI_TYPE <- 'empirical' at the top of this script.
")