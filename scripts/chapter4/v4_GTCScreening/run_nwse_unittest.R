# Gate G0: unit-test the empirical nwse_new pairwise counts against the
# theoretical grid (Script/chapter4/AR3/data/C02_V07_V04_theoretical_grid.csv,
# negative-rho rows, all of which use region == "nwse_new").
#
# Usage: Rscript scripts/chapter4/v4_GTCScreening/run_nwse_unittest.R [N_mc]

suppressPackageStartupMessages({
  library(nvmix)
})

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  cur
}
root <- find_root(getwd())
setwd(root)
source(file.path("scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"))

args <- commandArgs(trailingOnly = TRUE)
N_mc <- if (length(args) >= 1) as.integer(args[1]) else 300000L
tol_k <- 6  # pass if |log_ratio_emp - log_ratio_theory| <= tol_k * analytic SE

grid <- read.csv("Script/chapter4/AR3/data/C02_V07_V04_theoretical_grid.csv",
                  stringsAsFactors = FALSE)
neg <- grid[grid$rho < 0 & grid$region == "nwse_new" & is.finite(grid$distance), ]
stopifnot(nrow(neg) > 0)

# Representative subset: all sparse rho-line rows (nu1=2, nu2 varies; and the
# nu1-varies lines at rho=-0.5) + a random sample from the dense rho=-0.5
# nu1 x nu2 surface, for broader (nu1,nu2) coverage.
dense <- neg[neg$rho == -0.5, ]
sparse <- neg[neg$rho != -0.5, ]
set.seed(20260706)
dense_sample <- dense[sample(nrow(dense), min(24L, nrow(dense))), ]
test_rows <- unique(rbind(sparse, dense_sample))
cat(sprintf("G0 unit test: %d theoretical rows selected, N_mc=%d per row\n",
            nrow(test_rows), N_mc))

sim_bivariate_t <- function(N, rho, nu1, nu2) {
  Sigma <- matrix(c(1, rho, rho, 1), 2, 2)
  nvmix::rgStudentcopula(N, groupings = c(1, 2), df = c(nu1, nu2), scale = Sigma)
}

rows <- list()
t0 <- Sys.time()
for (idx in seq_len(nrow(test_rows))) {
  r <- test_rows[idx, ]
  U <- sim_bivariate_t(N_mc, r$rho, r$nu1, r$nu2)
  cnt <- nwse_new_pair_counts(U[, 1], U[, 2], q = r$q)
  ell_emp <- gtc_safe_log_ratio(cnt["A"], cnt["B"], a = 0)  # no smoothing: compare raw ratio to theory
  se_emp <- gtc_safe_se(cnt["A"], cnt["B"], a = 0.5)         # analytic SE for the tolerance band only
  diff <- abs(ell_emp - r$log_ratio)
  pass <- is.finite(diff) && diff <= tol_k * se_emp
  rows[[idx]] <- data.frame(
    rho = r$rho, nu1 = r$nu1, nu2 = r$nu2, q = r$q,
    A_emp = unname(cnt["A"]), B_emp = unname(cnt["B"]),
    log_ratio_theory = r$log_ratio, log_ratio_emp = unname(ell_emp),
    abs_diff = diff, tol = tol_k * se_emp, pass = pass
  )
}
res <- do.call(rbind, rows)
res <- gtc_add_region_metadata(res)
elapsed <- as.numeric(Sys.time() - t0, units = "secs")

out_dir <- file.path("scripts", "chapter4", "v4_GTCScreening", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(out_dir, "exp1_nwse_unittest.csv")
write.csv(res, out_path, row.names = FALSE)

n_fail <- sum(!res$pass)
cat(sprintf("G0 result: %d/%d rows pass (tol = %d x analytic SE), elapsed=%.1fs\n",
            sum(res$pass), nrow(res), tol_k, elapsed))
if (n_fail > 0) {
  cat("FAILING ROWS:\n")
  print(res[!res$pass, c("rho", "nu1", "nu2", "log_ratio_theory", "log_ratio_emp", "abs_diff", "tol")],
        row.names = FALSE)
}
cat("Output written to:", out_path, "\n")
cat(if (n_fail == 0) "G0: PASS\n" else "G0: FAIL\n")
