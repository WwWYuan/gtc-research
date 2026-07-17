# Experiment 2, Stages A-B (experiment2_contract.md).
# Stage A: power grid for grouped-t alternatives, evaluated at the Exp-1
# frozen calibration thresholds (results/exp1_size_pivotal.csv). Also reports
# AUC (gtc vs a matched homogeneous-t null: same Sigma, common
# nu = round(mean(nu0))) as a threshold-free companion metric.
# Stage B (T_zsum B-sensitivity) is only triggered if T_chi2_C02 (the sole
# size-valid statistic from Exp1) proves underpowered here; not implemented
# in this script until that evidence exists (see task.md gate G2 notes).
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp2_power.R smoke
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp2_power.R full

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
log_con <- file(file.path(log_dir, sprintf("exp2_%s.log", mode)), open = "wt")
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_con)
}

d <- 9L
q <- 0.6
a_smooth <- 0.5
n_cores <- max(1L, as.integer(Sys.getenv("GTC_EXP2_CORES", unset = as.character(max(1, parallel::detectCores() - 1L)))))

# --- Exp1 frozen thresholds (calibration route: pivotal, variant B) --------
exp1_path <- file.path(out_dir, "exp1_size_pivotal.csv")
stopifnot(file.exists(exp1_path))
exp1 <- read.csv(exp1_path, stringsAsFactors = FALSE)
thr_tab <- unique(exp1[, c("N", "statistic", "alpha", "tau_alpha")])
get_tau <- function(N, stat, alpha) {
  row <- thr_tab[thr_tab$N == N & thr_tab$statistic == stat & thr_tab$alpha == alpha, ]
  stopifnot(nrow(row) == 1)
  row$tau_alpha
}

# --- scale designs ----------------------------------------------------------
make_equicorr <- function(d, rho) { S <- matrix(rho, d, d); diag(S) <- 1; S }
S0 <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)  # fixed grouping, per experiment2_contract.md

gen_gtc <- function(N, Sigma, nu0, d) nvmix::rgStudentcopula(N, groupings = S0, df = nu0, scale = Sigma)
gen_null_t <- function(N, Sigma, nu, d) nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu, scale = Sigma)

one_dataset_stats <- function(U, q, a_smooth) {
  pw <- gtc_pairwise(U, q = q, a = a_smooth)
  gtc_aggregate_stats(pw)
}

stat_names <- c("T_sum_C01", "T_sum_C02", "T_chi2_C02")
distance_of <- c(T_sum_C01 = "C01", T_sum_C02 = "C02", T_chi2_C02 = "C02")
alphas <- c(0.05, 0.10)

# --- alternative grid (experiment2_contract.md Stage A) ---------------------
alt_defs <- list(
  alt_reference = list(nu0 = c(2, 5, 8, 15), rhos = c(0.3, 0.5, 0.7)),
  alt_no_low_nu = list(nu0 = c(8, 8, 12, 15), rhos = c(0.7)),
  alt_small_gap = list(nu0 = c(5, 6, 7, 8), rhos = c(0.7))
)

if (mode == "smoke") {
  N_values <- c(200L)
  R <- 5L
  alt_defs_run <- list(alt_reference = list(nu0 = c(2, 5, 8, 15), rhos = c(0.7)))
} else {
  N_values <- c(200L, 500L, 1000L)
  R <- 500L
  alt_defs_run <- alt_defs
}

cells <- list()
for (alt_name in names(alt_defs_run)) {
  ad <- alt_defs_run[[alt_name]]
  for (rho in ad$rhos) for (N in N_values) {
    cells[[length(cells) + 1]] <- list(alt = alt_name, nu0 = ad$nu0, rho = rho, N = N)
  }
}
log_msg("Mode=%s: %d cells, R=%d, N=%s", mode, length(cells), R, paste(N_values, collapse = ","))

t0 <- Sys.time()
cell_results <- mclapply(cells, function(cl) {
  Sigma <- make_equicorr(d, cl$rho)
  nu_null <- round(mean(cl$nu0))
  mat_h1 <- t(vapply(seq_len(R), function(r) {
    U <- gen_gtc(cl$N, Sigma, cl$nu0, d)
    one_dataset_stats(U, q, a_smooth)
  }, numeric(length(stat_names))))
  mat_h0 <- t(vapply(seq_len(R), function(r) {
    U <- gen_null_t(cl$N, Sigma, nu_null, d)
    one_dataset_stats(U, q, a_smooth)
  }, numeric(length(stat_names))))
  out <- list()
  for (s in stat_names) {
    n1 <- nrow(mat_h1); n2 <- nrow(mat_h0)
    rk <- rank(c(mat_h1[, s], mat_h0[, s]))
    auc <- (sum(rk[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
    for (al in alphas) {
      tau <- get_tau(cl$N, s, al)
      out[[length(out) + 1]] <- data.frame(
        alt = cl$alt, rho = cl$rho, N = cl$N, nu0 = paste(cl$nu0, collapse = "_"),
        nu_null = nu_null, statistic = s, distance = distance_of[[s]],
        alpha = al, tau_alpha = unname(tau), R = R,
        power = mean(mat_h1[, s] > tau), auc = auc
      )
    }
  }
  do.call(rbind, out)
}, mc.cores = n_cores, mc.preschedule = FALSE)
elapsed <- as.numeric(Sys.time() - t0, units = "secs")
log_msg("Stage A grid computed in %.1fs", elapsed)

res <- do.call(rbind, cell_results)
res <- gtc_add_region_metadata(res)
stopifnot(all(res$power >= 0 & res$power <= 1))
stopifnot(all(res$auc >= 0 & res$auc <= 1))

out_path <- file.path(out_dir, if (mode == "smoke") "exp2_power_smoke.csv" else "exp2_power.csv")
write.csv(res, out_path, row.names = FALSE)
log_msg("Wrote %s (%d rows)", out_path, nrow(res))

# --- reporting: power at the frozen (size-valid) operating threshold --------
# Per Exp1 G1: only T_chi2_C02 is size-valid, and only using the tau_alpha
# tagged alpha=0.05 in exp1_size_pivotal.csv (that is the operating threshold
# giving worst-case REAL size 0.076 <= 0.10; the tau tagged alpha=0.10 gives
# worse real size 0.144 and is NOT a valid operating point). See task.md.
frozen <- res[res$statistic == "T_chi2_C02" & res$alpha == 0.05, ]
log_msg("=== T_chi2_C02 power @ frozen operating threshold (nominal alpha=0.05 tau) ===")
for (i in seq_len(nrow(frozen))) {
  r <- frozen[i, ]
  log_msg("  alt=%s rho=%.2f N=%d: power=%.3f auc=%.3f", r$alt, r$rho, r$N, r$power, r$auc)
}

close(log_con)
cat("DONE mode=", mode, "\n")
