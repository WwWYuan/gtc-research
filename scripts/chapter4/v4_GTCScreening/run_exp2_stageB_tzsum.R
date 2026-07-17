# Experiment 2 Stage B: T_zsum power on alt_reference, B in {100,200},
# evaluated at T_zsum's own pivotal threshold (results/exp1b_tzsum_calibration.csv,
# nominal alpha=0.05 column -- the operating threshold, per the same size-vs-nominal
# inversion documented for T_chi2_C02 in task.md: the nominal-0.05 tau is the one
# that keeps real worst-case size <= 0.10; the nominal-0.10 tau does not).
# Compares against T_chi2_C02's power (results/exp2_power.csv) on the same cells.
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp2_stageB_tzsum.R smoke
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp2_stageB_tzsum.R full

suppressPackageStartupMessages({
  library(nvmix)
  library(parallel)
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
mode <- if (length(args) >= 1) args[1] else "smoke"
stopifnot(mode %in% c("smoke", "full"))

out_dir <- file.path("scripts", "chapter4", "v4_GTCScreening", "results")
log_dir <- file.path(out_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(log_dir, sprintf("exp2_stageB_%s.log", mode)), open = "wt")
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_con)
}

d <- 9L
q <- 0.6
a_smooth <- 0.5
n_cores <- max(1L, as.integer(Sys.getenv("GTC_EXP2B_CORES", unset = as.character(max(1, parallel::detectCores() - 1L)))))

calib <- read.csv(file.path(out_dir, "exp1b_tzsum_calibration.csv"), stringsAsFactors = FALSE)
get_tau <- function(N, B, alpha) {
  row <- calib[calib$N == N & calib$B == B & calib$alpha == alpha, ]
  stopifnot(nrow(row) == 1)
  row$tau_alpha
}

make_equicorr <- function(d, rho) { S <- matrix(rho, d, d); diag(S) <- 1; S }
S0 <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)
gen_gtc <- function(N, Sigma, nu0, d) nvmix::rgStudentcopula(N, groupings = S0, df = nu0, scale = Sigma)

alt_reference_nu0 <- c(2, 5, 8, 15)

if (mode == "smoke") {
  N_values <- c(200L)
  B_values <- c(200L)
  rhos <- c(0.7)
  R <- 5L
} else {
  N_values <- c(200L, 500L)
  B_values <- c(100L, 200L)
  rhos <- c(0.3, 0.5, 0.7)
  R <- 500L
}

cells <- expand.grid(N = N_values, B = B_values, rho = rhos)
log_msg("Mode=%s: %d cells, R=%d", mode, nrow(cells), R)

t0 <- Sys.time()
res <- do.call(rbind, mclapply(seq_len(nrow(cells)), function(i) {
  cl <- cells[i, ]
  Sigma <- make_equicorr(d, cl$rho)
  vals <- vapply(seq_len(R), function(r) {
    U <- gen_gtc(cl$N, Sigma, alt_reference_nu0, d)
    gtc_T_zsum(U, q = q, a = a_smooth, B = cl$B)
  }, numeric(1))
  tau <- get_tau(cl$N, cl$B, 0.05)
  data.frame(alt = "alt_reference", rho = cl$rho, N = cl$N, B = cl$B,
             statistic = "T_zsum_C02", distance = "C02", alpha = 0.05,
             tau_alpha = tau, R = R, power = mean(vals > tau))
}, mc.cores = n_cores, mc.preschedule = FALSE))
res <- gtc_add_region_metadata(res)
elapsed <- as.numeric(Sys.time() - t0, units = "secs")
log_msg("Stage B grid computed in %.1fs", elapsed)

stopifnot(all(res$power >= 0 & res$power <= 1))
out_path <- file.path(out_dir, if (mode == "smoke") "exp2_power_tzsum_smoke.csv" else "exp2_power_tzsum.csv")
write.csv(res, out_path, row.names = FALSE)
log_msg("Wrote %s (%d rows)", out_path, nrow(res))

log_msg("=== T_zsum_C02 power on alt_reference ===")
res <- res[order(res$rho, res$N, res$B), ]
for (i in seq_len(nrow(res))) {
  r <- res[i, ]
  log_msg("  rho=%.2f N=%d B=%d: power=%.3f", r$rho, r$N, r$B, r$power)
}

close(log_con)
cat("DONE mode=", mode, "\n")
