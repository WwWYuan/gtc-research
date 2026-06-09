# ==============================================================================
# FILE: Section_1_3_2_Example1.R
#
# PURPOSE: Reproduce all outputs for Section 1.3.2 (Method 1, B=1 single run).
#   Data-generating process:  9-dim grouped-t copula
#     nu  = (2,2,5,5,8,8,15,15,15),  rho = 0.7,  K_true = 4
#   N values tested: 50, 100, 200, 300, 500, 1000
#
# OUTPUTS:
#   Output1  — Two dendrograms for N=200 (Euclidean+average, Euclidean+Ward)
#   Output2  — Line plot: nu_hat across N, coloured by true group
#   Output3  — Metrics plot (WCSS | AIC-BIC) with K* indicators, N=200
#   Output4  — LaTeX table: K*, group structure, ARI per criterion
#   Output5  — Line plot: re-estimated nu_hat* across N under AIC-chosen structure
#
# DEPENDS:
#   nvmix                          (rgStudentcopula, fitgStudentcopula)
#   mclust                         (adjustedRandIndex)
#   Cluster_Evaluation_Metrics.R   (WCSS_BallHall, AIC_BIC, find_knee)
# ==============================================================================


# ── 0. Setup ───────────────────────────────────────────────────────────────────
library(nvmix)
library(mclust)

source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/Functions/Cluster_Evaluation_Metrics.R")

output_dir <- "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Plots/chapter4/"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ── True DGP parameters ────────────────────────────────────────────────────────
dof_true <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)
grp_true <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)
K_true   <- 4
d        <- length(dof_true)
rho      <- 0.7
P        <- matrix(rho, d, d); diag(P) <- 1

N_values  <- c(50, 100, 200, 300, 500, 1000)
k_values  <- 1:d
set.seed(2026)                   # one global seed; per-N seeds derived below

# Variable labels (used in all plots)
var_labs <- paste0("v", seq_len(d))


# ==============================================================================
# STEP 1 — Estimate nu_hat for each N  (B = 1, groupings = 1:d)
# ==============================================================================

# Storage: rows = N_values, cols = variables
nu_hat_mat <- matrix(NA_real_, nrow = length(N_values), ncol = d,
                     dimnames = list(as.character(N_values), var_labs))

for (i in seq_along(N_values)) {
  N <- N_values[i]
  set.seed(1000 + i)                             # reproducible, independent seeds
  U  <- rgStudentcopula(N, groupings = grp_true, df = unique(dof_true), scale = P)
  message(sprintf("Estimating nu_hat for N = %d ...", N))
  fit <- tryCatch(
    fitgStudentcopula(U,
                      groupings  = seq_len(d),   # every variable its own group
                      df.init    = rep(5, d),
                      fit.method = "joint-MLE"),
    error = function(e) { message("  fit failed: ", e$message); NULL }
  )
  if (!is.null(fit)) nu_hat_mat[i, ] <- fit$df
}

message("\nnu_hat estimates across N:")
print(round(nu_hat_mat, 2))



# ==============================================================================
# OUTPUT 2 — Line plot: nu_hat across N, coloured by true group (same group =
#            same hue, different shade within group)
# ==============================================================================

# Colour palette: 4 hues, up to 3 shades each
#   Group 1 (v1,v2,  nu=2):  reds
#   Group 2 (v3,v4,  nu=5):  blues
#   Group 3 (v5,v6,  nu=8):  greens
#   Group 4 (v7,v8,v9, nu=15): purples
group_colors <- list(
  `1` = c("#CC0000", "#FF7777"),           # 2 shades of red
  `2` = c("#0033CC", "#6699FF"),           # 2 shades of blue
  `3` = c("#006600", "#55BB55"),           # 2 shades of green
  `4` = c("#660099", "#9933CC", "#CC99EE") # 3 shades of purple
)

# Assign one colour per variable
var_colors <- character(d)
grp_counter <- integer(4)
for (v in seq_len(d)) {
  g <- grp_true[v]
  grp_counter[g] <- grp_counter[g] + 1
  var_colors[v] <- group_colors[[as.character(g)]][grp_counter[g]]
}

# Line-type cycles within group for extra distinction when printed in B&W
var_lty <- c(1, 2, 1, 2, 1, 2, 1, 2, 3)

png(file.path(output_dir, "Output2_nu_hat_across_N.png"),
    width = 800, height = 520, res = 100)

# Determine y-axis range (cap at 30 to keep plot readable)
y_max <- min(max(nu_hat_mat, na.rm = TRUE), 30)
y_min <- 0

plot(N_values, nu_hat_mat[, 1],
     type  = "b",
     pch   = 19, cex = 0.9,
     col   = var_colors[1],
     lty   = var_lty[1],
     ylim  = c(y_min, y_max),
     xlab  = "Sample size N",
     ylab  = expression(hat(nu)),
     main  = expression("Single-run " * hat(nu) * " estimates across N"),
     cex.main = 1.0,
     xaxt = "n")
axis(1, at = N_values, labels = N_values)

for (v in 2:d) {
  lines(N_values, nu_hat_mat[, v],
        type = "b", pch = 19, cex = 0.9,
        col  = var_colors[v],
        lty  = var_lty[v])
}

# True nu reference lines (dashed, matching group colour, lightest shade)
true_nu_per_group <- c(2, 5, 8, 15)
ref_cols <- c("#CC0000", "#0033CC", "#006600", "#660099")
for (g in seq_along(true_nu_per_group)) {
  abline(h = true_nu_per_group[g], lty = 3,
         col = adjustcolor(ref_cols[g], alpha.f = 0.4))
}

# Legend: one entry per variable, label includes true nu
legend("topright",
       legend = paste0(var_labs, "  (nu=", dof_true, ")"),
       col    = var_colors,
       lty    = var_lty,
       pch    = 19,
       pt.cex = 0.8,
       cex    = 0.72,
       ncol   = 3,
       bty    = "n")

dev.off()
message("Output 2 saved.")
