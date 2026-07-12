# Unit tests for the Experiment 3 aggregate statistics (experiment3_contract.md).
# Must pass before any full run of run_exp3_stats_shootout.R.
#
# Usage: Rscript scripts/chapter4/v4_GTCScreening/tests/test_exp3_stats.R

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  cur
}
root <- find_root(getwd())
setwd(root)
source(file.path("scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"))

pass <- function(label) cat("PASS:", label, "\n")

near <- function(x, y, tol = 1e-10) all(abs(x - y) < tol)

# --- 1. top-K on a hand-computed z vector (d = 4, np = 6) -------------------
pw_fixed <- list(z = c(3, -2, 1, 0.5, -0.5, 0), d = 4,
                 rho = c(0.9, 0.8, 0.7, 0.6, 0.5, 0.4))
agg <- gtc_aggregate_stats_v2(pw_fixed)
# z^2 = 9, 4, 1, 0.25, 0.25, 0 -> sorted 9, 4, 1, 0.25, 0.25, 0
stopifnot(near(agg[["T_top1"]], 9))
stopifnot(near(agg[["T_top4"]], 9 + 4 + 1 + 0.25))
stopifnot(near(agg[["T_top8"]], sum(pw_fixed$z^2)))   # K > np truncates to np
stopifnot(near(agg[["T_top16"]], agg[["T_chi2_C02"]]))
stopifnot(near(agg[["T_chi2_C02"]], 14.5))
pass("top-K hand-computed values, K > np truncation, T_topK -> T_chi2")

# --- 2. T_wchi2 hand-computed -----------------------------------------------
stopifnot(near(agg[["T_wchi2"]], sum(abs(pw_fixed$rho) * pw_fixed$z^2)))
pass("T_wchi2 = |rho|-weighted sum of z^2")

# --- 3. rowsum orientation: variable 1 dominates all its pairs --------------
# combn(4,2) order: (1,2),(1,3),(1,4),(2,3),(2,4),(3,4).
# z_k > 0 means the SECOND variable of the pair is tail-heavier, so
# "variable 1 heavier than every j" is z = -2 on the (1,j) pairs.
z_dom <- c(-2, -2, -2, 0, 0, 0)
s <- gtc_rowsum_scores(z_dom, d = 4)
stopifnot(near(s, c(6, -2, -2, -2)))
stopifnot(near(sum(s), 0))                       # signed scores always sum to 0
pw_dom <- list(z = z_dom, d = 4, rho = rep(0.5, 6))
agg_dom <- gtc_aggregate_stats_v2(pw_dom)
stopifnot(near(agg_dom[["T_rowsum"]], 36 + 3 * 4))  # 48
# coherent signal is amplified relative to T_chi2 (12) by the signed pooling
stopifnot(agg_dom[["T_rowsum"]] > agg_dom[["T_chi2_C02"]])
pass("T_rowsum orientation and amplification on a dominant-variable case")

# --- 4. T_mahal reproduces T_chi2 at mu = 0, Sigma = I ----------------------
np <- 6
mahal_id <- list(mu = rep(0, np), Sigma = diag(np), Sigma_inv = diag(np))
agg_m <- gtc_aggregate_stats_v2(pw_fixed, mahal = mahal_id)
stopifnot(near(agg_m[["T_mahal"]], agg_m[["T_chi2_C02"]]))
pass("T_mahal == T_chi2 when mu = 0, Sigma = I")

# --- 5. gtc_null_z_moments shapes and invertibility -------------------------
set.seed(1)
Z_null <- matrix(rnorm(500 * np), 500, np)
mm <- gtc_null_z_moments(Z_null)
stopifnot(length(mm$mu) == np, all(dim(mm$Sigma_inv) == c(np, np)))
stopifnot(near(mm$Sigma_inv %*% (mm$Sigma + 1e-6 * mean(diag(mm$Sigma)) * diag(np)),
               diag(np), tol = 1e-8))
pass("gtc_null_z_moments: shapes, ridge-regularized inverse")

# --- 6. regression: gtc_pairwise on real U, old and new fields agree --------
set.seed(20260709)
U <- matrix(runif(200 * 9), 200, 9)
pw <- gtc_pairwise(U)
stopifnot(length(pw$z) == choose(9, 2), pw$d == 9, length(pw$rho) == choose(9, 2))
old <- gtc_aggregate_stats(pw)                  # v1 API unchanged
new <- gtc_aggregate_stats_v2(pw)
stopifnot(near(old[["T_chi2_C02"]], new[["T_chi2_C02"]]))
stopifnot(all(is.finite(new)))
# rho field must equal sin(pi*tau/2) evaluated pairwise
tau <- suppressWarnings(stats::cor(U, method = "kendall"))
pairs <- utils::combn(9, 2)
rho_expect <- vapply(seq_len(ncol(pairs)),
                     function(k) sin(pi * tau[pairs[1, k], pairs[2, k]] / 2), numeric(1))
stopifnot(near(pw$rho, rho_expect))
pass("gtc_pairwise regression: v1 aggregate unchanged, new fields consistent")

cat("ALL TESTS PASSED\n")
