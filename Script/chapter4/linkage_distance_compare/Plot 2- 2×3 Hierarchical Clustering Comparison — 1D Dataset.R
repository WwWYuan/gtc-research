# =============================================================================
# Plot 2: 2×3 Hierarchical Clustering Comparison — 1D Dataset
# Distance: Euclidean vs Canberra
# Linkage:  Ward · Complete · Average
# =============================================================================

if (!require("ggplot2"))   install.packages("ggplot2")
if (!require("patchwork")) install.packages("patchwork")

library(ggplot2)
library(patchwork)

# =============================================================================
# 1. DATASET  (identical seed/params as plot1_true_structure.R)
# =============================================================================
set.seed(42)

n <- 50
G1 <- data.frame(x = rnorm(n, mean = -3.0, sd = 1.20), group = "G1")
G2 <- data.frame(x = rnorm(n, mean = -1.0, sd = 0.80), group = "G2")
G3 <- data.frame(x = rnorm(n, mean =  1.0, sd = 0.18), group = "G3")
G4 <- data.frame(x = rnorm(n, mean =  4.0, sd = 1.40), group = "G4")

df           <- rbind(G1, G2, G3, G4)
df$group     <- factor(df$group, levels = c("G1","G2","G3","G4"))
true_labels  <- as.character(df$group)
data_1d      <- matrix(df$x, ncol = 1)

# =============================================================================
# 2. COLOUR WHEEL
# =============================================================================
hue_start <- 195
hues4     <- (hue_start + (0:3) * 90) %% 360
hue2hex   <- function(h, s = 0.85, v = 0.90) hsv(h / 360, s, v)
pal_int   <- setNames(sapply(hues4, hue2hex), as.character(1:4))

# =============================================================================
# 3. HELPERS
# =============================================================================
get_dist <- function(data, method) dist(data, method = method)

get_clusters <- function(d, linkage) {
  hc <- hclust(d, method = if (linkage == "ward") "ward.D2" else linkage)
  cutree(hc, k = 4)
}

purity <- function(clusters, truth) {
  tbl <- table(clusters, truth)
  round(sum(apply(tbl, 1, max)) / length(clusters) * 100, 1)
}

x_range <- c(-7, 9)

# =============================================================================
# 4. PANEL BUILDER
# In 1D: show density curves coloured by found cluster,
#        with rug marks underneath and a small cluster-label strip
# =============================================================================
make_panel <- function(dist_method, linkage,
                       show_x = FALSE, show_y = FALSE) {
  
  d        <- get_dist(data_1d, dist_method)
  clusters <- get_clusters(d, linkage)
  pur      <- purity(clusters, true_labels)
  
  plot_df  <- data.frame(x = df$x, cluster = as.factor(clusters))
  
  linkage_label <- switch(linkage,
                          "ward"     = "ward.D2 Linkage",
                          "complete" = "Complete Linkage",
                          "average"  = "Average Linkage"
  )
  dist_label <- switch(dist_method,
                       "euclidean" = "Euclidean",
                       "canberra"  = "Canberra"
  )
  
  # Cluster means for label annotation
  means <- aggregate(x ~ cluster, data = plot_df, FUN = mean)
  
  ggplot(plot_df, aes(x = x, colour = cluster, fill = cluster)) +
    
    # Density per found cluster
    geom_density(linewidth = 0.85, alpha = 0.16,
                 adjust = 1.1, position = "identity") +
    
    # Rug marks
    geom_rug(aes(colour = cluster), alpha = 0.40,
             linewidth = 0.40, length = unit(0.05, "npc")) +
    
    # Cluster mean lines
    geom_vline(data = means, aes(xintercept = x, colour = cluster),
               linewidth = 0.55, linetype = "dashed", alpha = 0.70) +
    
    # Cluster labels at mean
    geom_label(data = means,
               aes(x = x, y = Inf, label = paste0("C", cluster),
                   colour = cluster),
               fill       = "grey25",
               colour     = "white",
               size       = 2.8,
               fontface   = "bold",
               label.size = 0,
               label.padding = unit(0.16, "lines"),
               vjust      = 1.4,
               inherit.aes = FALSE) +
    
    scale_colour_manual(values = pal_int) +
    scale_fill_manual(values   = pal_int) +
    coord_cartesian(xlim = x_range) +
    
    labs(
      title    = paste0(dist_label, " + ", linkage_label),
      subtitle = paste0("Purity: ", pur, "%"),
      x = if (show_x) "x" else NULL,
      y = if (show_y) "Density" else NULL
    ) +
    
    theme_bw(base_size = 10.5) +
    theme(
      plot.title       = element_text(face = "bold", size = 10.5,
                                      hjust = 0.5, margin = margin(b = 2)),
      plot.subtitle    = element_text(size = 9, hjust = 0.5,
                                      colour = "grey40", margin = margin(b = 3)),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey93", linewidth = 0.4),
      panel.border     = element_rect(colour = "grey70", linewidth = 0.5),
      legend.position  = "none",
      axis.title       = element_text(size = 9, colour = "grey30"),
      axis.text        = element_text(size = 8, colour = "grey50"),
      plot.margin      = margin(6, 8, 6, 8)
    )
}

# =============================================================================
# 5. BUILD 6 PANELS
# =============================================================================
p_euc_ward <- make_panel("euclidean", "ward",     show_x = FALSE, show_y = TRUE)
p_euc_comp <- make_panel("euclidean", "complete", show_x = FALSE, show_y = FALSE)
p_euc_avg  <- make_panel("euclidean", "average",  show_x = FALSE, show_y = FALSE)

p_can_ward <- make_panel("canberra",  "ward",     show_x = TRUE,  show_y = TRUE)
p_can_comp <- make_panel("canberra",  "complete", show_x = TRUE,  show_y = FALSE)
p_can_avg  <- make_panel("canberra",  "average",  show_x = TRUE,  show_y = FALSE)

# =============================================================================
# 6. ASSEMBLE 2×3 GRID
# =============================================================================
final_plot <-
  (p_euc_ward | p_euc_comp | p_euc_avg) /
  (p_can_ward | p_can_comp | p_can_avg) +
  
  plot_annotation(
    title    = "Hierarchical Clustering: Distance Metric × Linkage Criteria",
    subtitle = "(1D dataset · N = 200 · k = 4)",
    caption  = paste0(
      "Each panel shows k = 4 clusters cut from dendrogram  |  ",
      "Dashed lines = cluster means  |  ",
      "Purity = % of points in dominant true-cluster per group\n",
      "G1 broad left  ·  G2 medium overlapping  ·  ",
      "G3 sharp spike  ·  G4 broad right  |  ",
      "Canberra amplifies near-zero distances (G2/G3 boundary)"
    ),
    theme = theme(
      plot.title      = element_text(face = "bold", size = 14,
                                     hjust = 0.5, margin = margin(b = 2)),
      plot.subtitle   = element_text(size = 11, hjust = 0.5,
                                     colour = "grey40", margin = margin(b = 10)),
      plot.caption    = element_text(size = 8, hjust = 0.5,
                                     colour = "grey45", margin = margin(t = 8)),
      plot.background = element_rect(fill = "white", colour = NA),
      plot.margin     = margin(14, 14, 10, 14)
    )
  )

# =============================================================================
# 7. SAVE
# =============================================================================
ggsave("1d_clustering_2x3.png", plot = final_plot,
       width = 14, height = 9, dpi = 200, bg = "white")
cat("Saved: 1d_clustering_2x3.png\n")

# =============================================================================
# 8. PURITY TABLE
# =============================================================================
cat("\n==========================================\n")
cat("  Purity Scores\n")
cat("==========================================\n")
for (metric in c("euclidean", "canberra")) {
  for (linkage in c("ward", "complete", "average")) {
    d   <- get_dist(data_1d, metric)
    cl  <- get_clusters(d, linkage)
    pur <- purity(cl, true_labels)
    cat(sprintf("  %-12s + %-10s -> Purity = %.1f%%\n",
                toupper(metric), linkage, pur))
  }
}
cat("==========================================\n")