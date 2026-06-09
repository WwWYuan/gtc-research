# =============================================================================
# Plot 1: Original 1D Dataset Structure
# Combined view + 4 separate density plots
# =============================================================================

if (!require("ggplot2"))   install.packages("ggplot2")
if (!require("patchwork")) install.packages("patchwork")

library(ggplot2)
library(patchwork)

# =============================================================================
# 1. DATASET
# =============================================================================
set.seed(42)

n <- 50

G1 <- data.frame(x = rnorm(n, mean = -3.0, sd = 1.20), group = "G1")  # broad left
G2 <- data.frame(x = rnorm(n, mean = -1.0, sd = 0.80), group = "G2")  # medium, overlaps G1 & G3
G3 <- data.frame(x = rnorm(n, mean =  1.0, sd = 0.18), group = "G3")  # sharp spike
G4 <- data.frame(x = rnorm(n, mean =  4.0, sd = 1.40), group = "G4")  # broad right

df           <- rbind(G1, G2, G3, G4)
df$group     <- factor(df$group, levels = c("G1","G2","G3","G4"))

cat("Dataset summary:\n")
print(tapply(df$x, df$group, function(v) round(c(mean=mean(v), sd=sd(v), n=length(v)), 3)))

# =============================================================================
# 2. COLOUR WHEEL  (same as before — cyan anchor)
# =============================================================================
hue_start <- 195
hues4     <- (hue_start + (0:3) * 90) %% 360
hue2hex   <- function(h, s = 0.85, v = 0.90) hsv(h / 360, s, v)
pal4      <- setNames(sapply(hues4, hue2hex), c("G1","G2","G3","G4"))

# =============================================================================
# 3. COMBINED VIEW
# =============================================================================
x_range <- c(-7, 9)

p_combined <- ggplot(df, aes(x = x, colour = group, fill = group)) +
  geom_density(linewidth = 0.9, alpha = 0.18, adjust = 1.1) +
  geom_rug(aes(colour = group), alpha = 0.45, linewidth = 0.4,
           length = unit(0.03, "npc")) +
  scale_colour_manual(values = pal4, name = "Group") +
  scale_fill_manual(values   = pal4, name = "Group") +
  coord_cartesian(xlim = x_range) +
  labs(
    title    = "Combined View — All Groups",
    subtitle = "N = 200  ·  4 groups  ·  n = 50 each",
    x = NULL, y = "Density"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 12, hjust = 0.5),
    plot.subtitle    = element_text(size = 9, hjust = 0.5, colour = "grey45"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey93", linewidth = 0.4),
    panel.border     = element_rect(colour = "grey70", linewidth = 0.5),
    legend.position  = "right",
    legend.title     = element_text(face = "bold", size = 9),
    legend.text      = element_text(size = 9),
    axis.title.y     = element_text(size = 9, colour = "grey35"),
    axis.text        = element_text(size = 8, colour = "grey50"),
    plot.margin      = margin(8, 8, 6, 8)
  )

# =============================================================================
# 4. INDIVIDUAL DENSITY PANELS
# =============================================================================
descriptions <- c(
  "G1" = "Broad & diffuse  ·  μ = −3.0  ·  σ = 1.20",
  "G2" = "Medium spread  ·  μ = −1.0  ·  σ = 0.80  ·  overlaps G1 & G3",
  "G3" = "Sharp spike  ·  μ =  1.0  ·  σ = 0.18  ·  tight control",
  "G4" = "Broad & diffuse  ·  μ =  4.0  ·  σ = 1.40"
)

make_single <- function(grp, show_x = FALSE) {
  sub <- df[df$group == grp, ]
  
  ggplot(sub, aes(x = x)) +
    geom_density(colour = pal4[grp], fill = pal4[grp],
                 alpha = 0.22, linewidth = 0.95, adjust = 1.1) +
    geom_rug(colour = pal4[grp], alpha = 0.50, linewidth = 0.45,
             length = unit(0.06, "npc")) +
    coord_cartesian(xlim = x_range) +
    labs(
      title    = grp,
      subtitle = descriptions[grp],
      x = if (show_x) "x" else NULL,
      y = "Density"
    ) +
    theme_bw(base_size = 10.5) +
    theme(
      plot.title       = element_text(face = "bold", size = 11,
                                      hjust = 0.5, colour = pal4[grp]),
      plot.subtitle    = element_text(size = 8, hjust = 0.5, colour = "grey45"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.4),
      panel.border     = element_rect(colour = "grey70", linewidth = 0.5),
      legend.position  = "none",
      axis.title       = element_text(size = 9, colour = "grey35"),
      axis.text        = element_text(size = 8, colour = "grey50"),
      plot.margin      = margin(6, 8, 6, 8)
    )
}

p_G1 <- make_single("G1", show_x = FALSE)
p_G2 <- make_single("G2", show_x = FALSE)
p_G3 <- make_single("G3", show_x = FALSE)
p_G4 <- make_single("G4", show_x = TRUE)

# =============================================================================
# 5. ASSEMBLE
# =============================================================================
final <- p_combined /
  p_G1 / p_G2 / p_G3 / p_G4 +
  plot_layout(heights = c(2, 1, 1, 1, 1)) +
  plot_annotation(
    title   = "1D Dataset — True Structure",
    caption = paste0(
      "G1 broad left  ·  G2 medium overlapping  ·  ",
      "G3 sharp spike (tight control)  ·  G4 broad right\n",
      "Rug marks show individual data points  ·  ",
      "All axes on the same x scale for direct comparison"
    ),
    theme = theme(
      plot.title      = element_text(face = "bold", size = 14,
                                     hjust = 0.5, margin = margin(b = 4)),
      plot.caption    = element_text(size = 8, hjust = 0.5,
                                     colour = "grey45", margin = margin(t = 6)),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin     = margin(12, 12, 10, 12)
    )
  )

ggsave("1d_true_structure.png", plot = final,
       width = 8, height = 13, dpi = 200, bg = "white")
cat("Saved: 1d_true_structure.png\n")