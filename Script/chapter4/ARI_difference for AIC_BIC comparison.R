# ==============================================================================
# FILE:    FigD_ARI_Difference.R
# PURPOSE: 
# 1. Histogram of per-rep ARI differences (AIC - BIC), with:
#            - vertical line at 0 and at the median difference
#            - Wilcoxon signed-rank test result annotated on the plot
#            - effect-size measure (median difference + 95% bootstrap CI)
# 2.  Side-by-side violin + jitter plots of ARI_aic and ARI_bic.
# 3. Paired dot plot — each line connects one rep's ARI_aic to ARI_bic. Exploits the paired structure: both criteria see the SAME data.

#          Gives the marginal distribution of each criterion's ARI performance.
# OUTPUT:  FigA_Violin_ARI.pdf 
#           FigB_Paired_ARI.pdf
#          FigD_ARI_Difference.pdf
#         
# ==============================================================================


# OUTPUT:  

# ── 0.  Load data ──────────────────────────────────────────────────────────────
res <- readRDS("/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter4/Method1_Pipeline30rep_N200.rds")   # <- adjust path if needed

df_long <- data.frame(
  rep       = seq_along(res$ARI_aic),
  ARI_aic   = res$ARI_aic,
  ARI_bic   = res$ARI_bic
) |>
  pivot_longer(
    cols      = c(ARI_aic, ARI_bic),
    names_to  = "criterion",
    values_to = "ARI"
  ) |>
  mutate(
    criterion = factor(
      criterion,
      levels = c("ARI_aic", "ARI_bic"),
      labels = c("AIC", "BIC")
    )
  )

# ── 1.  Summary stats for annotation ──────────────────────────────────────────
df_summ <- df_long |>
  group_by(criterion) |>
  summarise(
    med  = median(ARI, na.rm = TRUE),
    mn   = mean(ARI,   na.rm = TRUE),
    .groups = "drop"
  )

# ── 2.  Palette ───────────────────────────────────────────────────────────────
pal <- c("AIC" = "#2C6FAC", "BIC" = "#B5441B")

# ── 3.  Plot ──────────────────────────────────────────────────────────────────
p <- ggplot(df_long, aes(x = criterion, y = ARI, fill = criterion,
                         colour = criterion)) +
  
  # violin
  geom_violin(
    trim      = FALSE,
    alpha     = 0.25,
    linewidth = 0.55,
    width     = 0.65
  ) +
  
  # box-plot spine inside violin
  geom_boxplot(
    width         = 0.14,
    outlier.shape = NA,
    fill          = "white",
    colour        = "grey30",
    linewidth     = 0.55
  ) +
  
  # jittered dots
  geom_jitter(
    width  = 0.07,
    size   = 2.0,
    alpha  = 0.80,
    shape  = 19
  ) +
  
  # median label
  geom_text(
    data     = df_summ,
    aes(x    = criterion, y = med, label = sprintf("med=%.3f", med)),
    vjust    = -0.9,
    size     = 3.0,
    fontface = "bold",
    colour   = "grey20",
    inherit.aes = FALSE
  ) +
  
  scale_fill_manual(values = pal, guide = "none") +
  scale_colour_manual(values = pal, guide = "none") +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0.02, 0.06))
  ) +
  
  labs(
    x     = "Model-selection criterion",
    y     = "Adjusted Rand Index (ARI)",
    title = "ARI distribution: AIC vs. BIC  (N = 200, R = 30)"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor  = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.35),
    plot.title        = element_text(size = 12, face = "bold", hjust = 0.5,
                                     margin = margin(b = 6)),
    axis.title        = element_text(size = 11),
    axis.text         = element_text(size = 10)
  )
# ── 4.  Save ──────────────────────────────────────────────────────────────────
ggsave("FigA_Violin_ARI.pdf", p,
       width = 5.5, height = 5.0, units = "in", device = "pdf")
message("Saved: FigA_Violin_ARI.pdf")


###### Plot 2 — Paired band plot of ARI_aic vs ARI_bic per rep##### 

R <- length(res$ARI_aic)

df_wide <- data.frame(
  rep     = seq_len(R),
  AIC     = res$ARI_aic,
  BIC     = res$ARI_bic,
  diff    = res$ARI_aic - res$ARI_bic
) |>
  mutate(
    winner = case_when(
      diff < -1e-9 ~ "BIC wins",
      diff >  1e-9 ~ "AIC wins",
      TRUE         ~ "Tie"
    ),
    winner = factor(winner, levels = c("AIC wins", "Tie", "BIC wins"))
  )

df_long <- df_wide |>
  pivot_longer(
    cols      = c(AIC, BIC),
    names_to  = "criterion",
    values_to = "ARI"
  ) |>
  mutate(criterion = factor(criterion, levels = c("AIC", "BIC")))

# colour by winner
win_pal <- c("AIC wins" = "#2C6FAC", "Tie" = "grey60", "BIC wins" = "#B5441B")

# win/loss summary for subtitle
n_aic <- sum(df_wide$winner == "AIC wins")
n_bic <- sum(df_wide$winner == "BIC wins")
n_tie <- sum(df_wide$winner == "Tie")

# ── 1.  Plot ──────────────────────────────────────────────────────────────────
p <- ggplot() +
  
  # connecting lines (one per rep)
  geom_line(
    data = df_long,
    aes(x = criterion, y = ARI, group = rep,
        colour = df_wide$winner[df_long$rep]),
    alpha     = 0.60,
    linewidth = 0.55
  ) +
  
  # dots at each end
  geom_point(
    data = df_long,
    aes(x = criterion, y = ARI, colour = df_wide$winner[df_long$rep]),
    size  = 2.2,
    shape = 19,
    alpha = 0.85
  ) +
  
  scale_colour_manual(
    values = win_pal,
    name   = "Outcome per rep"
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  
  labs(
    x        = "Model-selection criterion",
    y        = "Adjusted Rand Index (ARI)",
    title    = "Paired ARI comparison: AIC vs. BIC  (N = 200, R = 30)",
    subtitle = sprintf(
      "AIC wins: %d  |  BIC wins: %d  |  Tie: %d  (out of %d reps)",
      n_aic, n_bic, n_tie, R
    )
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.35),
    plot.title    = element_text(size = 12, face = "bold", hjust = 0.5,
                                 margin = margin(b = 3)),
    plot.subtitle = element_text(size = 9.5, colour = "grey35", hjust = 0.5,
                                 margin = margin(b = 6)),
    axis.title    = element_text(size = 11),
    axis.text     = element_text(size = 10),
    legend.position     = "right",
    legend.title        = element_text(size = 9),
    legend.text         = element_text(size = 9)
  )

##### Plot 3 ###############
R    <- length(res$ARI_aic)
diff <- res$ARI_aic - res$ARI_bic   # positive = AIC wins, negative = BIC wins

# ── 1.  Formal tests ──────────────────────────────────────────────────────────
# Paired Wilcoxon signed-rank test (no normality assumption needed)
wt <- wilcox.test(res$ARI_aic, res$ARI_bic,
                  paired      = TRUE,
                  alternative = "two.sided",
                  exact       = FALSE)

# Paired t-test as a supplementary check
tt <- t.test(res$ARI_aic, res$ARI_bic, paired = TRUE)

# Bootstrap 95% CI for the median difference
B         <- 10000
boot_meds <- replicate(B, median(sample(diff, R, replace = TRUE)))
boot_ci   <- quantile(boot_meds, c(0.025, 0.975))

med_diff  <- median(diff, na.rm = TRUE)
mean_diff <- mean(diff,   na.rm = TRUE)

# Win / Loss / Tie
n_aic_wins <- sum(diff >  1e-9)
n_bic_wins <- sum(diff < -1e-9)
n_ties     <- sum(abs(diff) <= 1e-9)

cat("\n=== Statistical tests ===\n")
cat(sprintf("Paired Wilcoxon: W = %.0f,  p = %.4f\n", wt$statistic, wt$p.value))
cat(sprintf("Paired t-test:   t = %.3f, df = %.0f, p = %.4f\n",
            tt$statistic, tt$parameter, tt$p.value))
cat(sprintf("Median(AIC-BIC) = %.4f  [95%% bootstrap CI: %.4f, %.4f]\n",
            med_diff, boot_ci[1], boot_ci[2]))
cat(sprintf("Mean(AIC-BIC)   = %.4f\n", mean_diff))
cat(sprintf("AIC wins / BIC wins / Tie: %d / %d / %d\n",
            n_aic_wins, n_bic_wins, n_ties))

# ── 2.  Annotation text for plot ─────────────────────────────────────────────
p_label <- ifelse(wt$p.value < 0.001,
                  "p < 0.001",
                  sprintf("p = %.3f", wt$p.value))

annot <- sprintf(
  "Wilcoxon signed-rank: %s\nMedian diff = %.3f  [95%% CI: %.3f, %.3f]\nAIC > BIC: %d reps  |  BIC > AIC: %d reps",
  p_label, med_diff, boot_ci[1], boot_ci[2], n_aic_wins, n_bic_wins
)

# ── 3.  Build data frame ───────────────────────────────────────────────────────
df_diff <- data.frame(diff = diff)

# colour each bar by direction
bin_width <- 0.05

# ── 4.  Plot ──────────────────────────────────────────────────────────────────
p <- ggplot(df_diff, aes(x = diff)) +
  
  # zero reference
  geom_vline(xintercept = 0,
             colour = "grey30", linetype = "solid", linewidth = 0.7) +
  
  # histogram coloured by sign
  geom_histogram(
    aes(fill = after_stat(x > 0)),
    binwidth  = bin_width,
    colour    = "white",
    linewidth = 0.30,
    boundary  = 0
  ) +
  scale_fill_manual(
    values = c(`TRUE` = "#2C6FAC", `FALSE` = "#B5441B"),
    labels = c(`TRUE` = "AIC wins", `FALSE` = "BIC wins"),
    name   = NULL,
    guide  = guide_legend(reverse = TRUE)
  ) +
  
  # median difference marker
  geom_vline(
    xintercept = med_diff,
    colour     = "gold3",
    linetype   = "dashed",
    linewidth  = 0.85
  ) +
  annotate(
    "text",
    x      = med_diff + 0.005,
    y      = Inf,
    label  = sprintf("Median = %.3f", med_diff),
    hjust  = 0, vjust = 1.5,
    size   = 3.2,
    colour = "gold4",
    fontface = "italic"
  ) +
  
  # test result annotation box
  annotate(
    "label",
    x         = min(diff, na.rm = TRUE),
    y         = Inf,
    label     = annot,
    hjust     = 0,
    vjust     = 1.35,
    size      = 3.0,
    colour    = "grey20",
    fill      = "white",
    label.size = 0.25,
    lineheight = 1.35
  ) +
  
  scale_x_continuous(
    breaks = seq(-1, 1, 0.1),
    name   = "ARI difference  (AIC \u2212 BIC)"
  ) +
  scale_y_continuous(
    breaks = scales::pretty_breaks(6),
    expand = expansion(mult = c(0, 0.15)),
    name   = "Number of replications"
  ) +
  
  labs(
    title = "Per-replication ARI difference: AIC \u2212 BIC  (N = 200, R = 30)"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.35),
    plot.title    = element_text(size = 12, face = "bold", hjust = 0.5,
                                 margin = margin(b = 6)),
    axis.title    = element_text(size = 11),
    axis.text     = element_text(size = 10),
    legend.position   = c(0.88, 0.80),
    legend.background = element_rect(fill = "white", colour = "grey80",
                                     linewidth = 0.3),
    legend.text  = element_text(size = 9)
  )
