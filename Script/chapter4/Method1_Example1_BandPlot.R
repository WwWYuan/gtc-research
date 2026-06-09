# ==============================================================================
# FILE:    Section_4_3_2_Method1_Example1_BandPlot.R
# PURPOSE: Reproduce Output 2 (nu_hat across N) as a 9-band plot with
#          95% confidence intervals, based on R=30 independent replications
#          per N value.
#
# SEEDS:   set.seed(2000 + r * 100 + i)  for rep r, N_values index i.
#          At i=3 (N=200) this matches Section_1_3_2_Pipeline30.R exactly,
#          so the two scripts are consistent at the N=200 slice.
#
# OUTPUT:  Method1_Example1_BandPlot.rds 
#         <fig_dir>/CB_Output2_nu_hat_CI.png
#
# DEPENDS: nvmix  (rgStudentcopula, fitgStudentcopula)
#          No sourcing of Cluster_Evaluation_Metrics.R needed here.
# ==============================================================================


# ── 0. Setup ───────────────────────────────────────────────────────────────────
library(nvmix)

fig_dir <- "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Plots/chapter4"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)


# ── True DGP parameters ────────────────────────────────────────────────────────
dof_true <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)
grp_true <- c(1, 1, 2, 2, 3, 3,  4,  4,  4)
d        <- length(dof_true)
rho      <- 0.7
P        <- matrix(rho, d, d); diag(P) <- 1

N_values <- c(50, 100, 200, 300, 500, 1000)
n_N      <- length(N_values)
var_labs <- paste0("v", seq_len(d))
R        <- 30


# ── Colour scheme (identical to original Output 2) ────────────────────────────
group_colors <- list(
  `1` = c("#CC0000", "#FF7777"),
  `2` = c("#0033CC", "#6699FF"),
  `3` = c("#006600", "#55BB55"),
  `4` = c("#660099", "#9933CC", "#CC99EE")
)

var_colors <- character(d)
grp_counter <- integer(4)
for (v in seq_len(d)) {
  g <- grp_true[v]
  grp_counter[g] <- grp_counter[g] + 1
  var_colors[v]  <- group_colors[[as.character(g)]][grp_counter[g]]
}
var_lty <- c(1, 2, 1, 2, 1, 2, 1, 2, 3) # alternating solid/dashed, with last variable dashed for visibility


# ==============================================================================
# PHASE 1 — Generate data and estimate nu_hat: [R x n_N x d]
# ==============================================================================
nu_hat_array <- array(
  NA_real_,
  dim      = c(R, n_N, d),
  dimnames = list(paste0("rep", seq_len(R)),
                  as.character(N_values),
                  var_labs)
)

fail_count <- 0L

message(sprintf("Estimating nu_hat: R=%d reps x %d N-values x %d variables",
                R, n_N, d))
message(sprintf("Total model fits: %d\n", R * n_N))

for (r in seq_len(R)) {
  message(sprintf("  Rep %2d / %d", r, R))
  
  for (i in seq_along(N_values)) {
    N <- N_values[i]
    set.seed(2000 + r * 100 + i)
    
    U <- rgStudentcopula(N, groupings = grp_true, df = unique(dof_true), scale = P)
    
    fit <- tryCatch(
      fitgStudentcopula(U,
                        groupings  = seq_len(d),
                        df.init    = rep(5, d),
                        fit.method = "joint-MLE"),
      error = function(e) NULL
    )
    
    if (!is.null(fit)) {
      nu_hat_array[r, i, ] <- fit$df
    } else {
      fail_count <- fail_count + 1L
    }
  }
}

message(sprintf("\nEstimation complete. Failed cells: %d / %d\n",
                fail_count, R * n_N))

rds_path <- file.path(fig_dir, "Method1_Example1_BandPlot.rds")
saveRDS(nu_hat_array, rds_path)
message(sprintf("\nNu_hat_array saved to: %s", rds_path))

# ==============================================================================
# PHASE 2 — Compute summary statistics across reps (dimension 1)
# ==============================================================================

# mean, sd over reps → [n_N x d] matrices
nu_mean  <- apply(nu_hat_array, c(2, 3), mean, na.rm = TRUE)
nu_sd    <- apply(nu_hat_array, c(2, 3), sd,   na.rm = TRUE)
nu_n     <- apply(!is.na(nu_hat_array), c(2, 3), sum)
nu_se    <- nu_sd / sqrt(pmax(nu_n, 1L))        # SE; guard against n=0
nu_lower <- nu_mean - 1.96 * nu_se              # 95% CI lower
nu_upper <- nu_mean + 1.96 * nu_se              # 95% CI upper

# Diagnostic: CI width at each N, averaged over variables
ci_width <- nu_upper - nu_lower
message("=== Mean 95% CI width per N (averaged over 9 variables) ===")
for (i in seq_along(N_values)) {
  message(sprintf("  N = %4d:  mean CI width = %.3f",
                  N_values[i], mean(ci_width[i, ], na.rm = TRUE)))
}


# ==============================================================================
# PHASE 3 — Plot: 9 bands (mean ± 95% CI)
# ==============================================================================

# y-axis limits: cap at 20 to keep readable; floor at 0
y_max <- min(quantile(nu_upper, 0.95, na.rm = TRUE), 20)
y_min <- max(0, min(nu_lower,          na.rm = TRUE) - 0.3)

png(file.path(fig_dir, "CB_Output2_nu_hat_CI.png"),
    width = 880, height = 560, res = 110)

# ── Base plot ─────────────────────────────────────────────────────────────────
plot(NA,
     xlim = range(N_values),
     ylim = c(y_min, y_max),
     xlab = "Sample size N",
     ylab = expression(hat(nu)),
     main = expression(
       "Single-run " * hat(nu) * " estimates across N  (mean \u00b1 95% CI,  R = 30)"
     ),
     cex.main = 0.97,
     xaxt = "n")
axis(1, at = N_values, labels = N_values)

# ── True nu reference lines (faint dashed, grouped by hue) ───────────────────
ref_hues  <- c("#CC0000", "#0033CC", "#006600", "#660099")
true_levels <- unique(dof_true)               # 2, 5, 8, 15

for (k in seq_along(true_levels)) {
  abline(h   = true_levels[k],
         lty = 3,
         col = adjustcolor(ref_hues[k], alpha.f = 0.30),
         lwd = 0.9)
}

# ── Draw band then mean line for each variable ────────────────────────────────
# Bands first (all 9), then lines on top so lines are never hidden by bands.

# Pass 1: polygons
for (v in seq_len(d)) {
  ym <- nu_mean[,  v]
  yl <- nu_lower[, v]
  yu <- nu_upper[, v]
  ok <- !is.na(ym) & !is.na(yl) & !is.na(yu)
  if (sum(ok) < 2) next
  
  x  <- N_values[ok]
  polygon(c(x, rev(x)),
          c(yu[ok], rev(yl[ok])),
          col    = adjustcolor(var_colors[v], alpha.f = 0.18),
          border = NA)
}

# Pass 2: mean lines + points
for (v in seq_len(d)) {
  ym <- nu_mean[, v]
  ok <- !is.na(ym)
  if (sum(ok) < 2) next
  
  lines(N_values[ok], ym[ok],
        col  = var_colors[v],
        lty  = var_lty[v],
        lwd  = 1.8,
        type = "b",
        pch  = 19,
        cex  = 0.80)
}

# ── Legend ────────────────────────────────────────────────────────────────────
legend("topright",
       legend = paste0(var_labs, "  (true \u03bd=", dof_true, ")"),
       col    = var_colors,
       lty    = var_lty,
       pch    = 19,
       pt.cex = 0.75,
       lwd    = 1.8,
       cex    = 0.68,
       ncol   = 3,
       bty    = "n")

# ── Footer annotation ─────────────────────────────────────────────────────────
mtext(paste0("R = 30 independent replicates  |  ",
             "shaded region: 95% CI  |  ",
             "flat grouping (1:9), joint-MLE"),
      side = 1, line = 3.8, cex = 0.72, col = "grey40")

dev.off()

message(sprintf("\nBand plot saved to: %s",
                file.path(fig_dir, "Band_Output2_nu_hat_CI.png")))

