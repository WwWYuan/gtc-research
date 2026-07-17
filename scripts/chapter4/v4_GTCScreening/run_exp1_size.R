# Experiment 1: size & null calibration (experiment1_contract.md).
# Stage 1A: analytic statistics (T_sum_C01, T_sum_C02, T_chi2_C02), pivotal
# calibration (variant B): one reference of size M at a canonical H0 model per
# N, reused across the full null grid. Reports empirical rejection rate at
# alpha in {0.05, 0.10}.
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp1_size.R smoke
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp1_size.R full
#
# Design-grid deviation from experiment1_contract.md (documented, user-approved
# 2026-07-06): the contract lists equicorrelation rho=-0.5 at d=9, which is not
# positive-semidefinite for d=9 (valid range rho > -1/(d-1) = -0.125). Replaced
# with the nearest feasible boundary value rho=-0.12 (still PD, closest to the
# intended "most negative equicorrelation" cell). See task.md decision log.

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
log_con <- file(file.path(log_dir, sprintf("exp1_%s.log", mode)), open = "wt")
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_con)
}

d <- 9L
q <- 0.6
a_smooth <- 0.5
n_cores <- max(1L, as.integer(Sys.getenv("GTC_EXP1_CORES", unset = as.character(max(1, parallel::detectCores() - 1L)))))

# --- scale designs -----------------------------------------------------
make_equicorr <- function(d, rho) { S <- matrix(rho, d, d); diag(S) <- 1; S }
make_ar1 <- function(d, rho) rho^abs(outer(seq_len(d), seq_len(d), "-"))
s0 <- c(1, -1, 1, 1, -1, 1, -1, -1, 1)  # fixed sign vector, not aligned to any grouping
make_signed_factor <- function(d, s, w = 0.5) w * diag(d) + (1 - w) * outer(s, s)

equicorr_rhos <- c(-0.12, 0.1, 0.3, 0.5, 0.7, 0.9)  # -0.12 substitutes contract's -0.5 (infeasible at d=9)
scale_designs <- list()
for (rho in equicorr_rhos) {
  nm <- paste0("equicorr_", formatC(rho, format = "f", digits = 2))
  scale_designs[[nm]] <- list(Sigma = make_equicorr(d, rho), type = "equicorr", rho_equicorr = rho)
}
scale_designs[["signed_factor_050"]] <- list(Sigma = make_signed_factor(d, s0, 0.5), type = "signed_factor", rho_equicorr = NA_real_)
scale_designs[["ar1_075"]] <- list(Sigma = make_ar1(d, 0.75), type = "ar1", rho_equicorr = NA_real_)

# --- df / family settings ----------------------------------------------
df_settings <- list(
  gaussian = list(family = "gaussian", nu = Inf),
  t_nu2  = list(family = "t", nu = 2),
  t_nu3  = list(family = "t", nu = 3),
  t_nu5  = list(family = "t", nu = 5),
  t_nu8  = list(family = "t", nu = 8),
  t_nu15 = list(family = "t", nu = 15)
)

gen_dataset <- function(N, Sigma, family, nu, d) {
  if (family == "gaussian") {
    L <- chol(Sigma)
    Z <- matrix(rnorm(N * d), N, d) %*% L
    pnorm(Z)
  } else {
    nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu, scale = Sigma)
  }
}

one_dataset_stats <- function(N, Sigma, family, nu, d, q, a_smooth) {
  U <- gen_dataset(N, Sigma, family, nu, d)
  pw <- gtc_pairwise(U, q = q, a = a_smooth)
  gtc_aggregate_stats(pw)
}

stat_names <- c("T_sum_C01", "T_sum_C02", "T_chi2_C02")
distance_of <- c(T_sum_C01 = "C01", T_sum_C02 = "C02", T_chi2_C02 = "C02")
alphas <- c(0.05, 0.10)

# --- mode-specific sizes -------------------------------------------------
if (mode == "smoke") {
  N_values <- c(200L, 500L, 1000L)
  df_names <- c("t_nu5")                              # 1 nu
  scale_names <- c("equicorr_0.70", "equicorr_0.10")   # 2 rho
  R <- 5L
  M_cal <- 100L
} else {
  N_values <- c(200L, 500L, 1000L)
  df_names <- names(df_settings)
  scale_names <- names(scale_designs)
  R <- 1000L
  M_cal <- 2000L
}

log_msg("Mode=%s N=%s df_names=%s scale_names=%s R=%d M_cal=%d cores=%d",
        mode, paste(N_values, collapse = ","), paste(df_names, collapse = ","),
        paste(scale_names, collapse = ","), R, M_cal, n_cores)

# --- Stage 1A calibration (variant B: pivotal / precomputed) -------------
# Canonical model: ordinary-t, nu=5, equicorrelation rho=0.7. One reference
# per N, reused for the whole grid at that N.
canon_family <- "t"; canon_nu <- 5; canon_Sigma <- scale_designs[["equicorr_0.70"]]$Sigma

calib_thresholds <- list()   # N -> named vector per statistic per alpha
timing_rows <- list()

for (N in N_values) {
  t0 <- Sys.time()
  reps <- mclapply(seq_len(M_cal), function(m) {
    one_dataset_stats(N, canon_Sigma, canon_family, canon_nu, d, q, a_smooth)
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  calib_elapsed <- as.numeric(Sys.time() - t0, units = "secs")
  mat <- do.call(rbind, reps)
  stopifnot(all(is.finite(mat)))

  thr <- list()
  for (s in stat_names) {
    thr[[s]] <- sapply(alphas, function(al) stats::quantile(mat[, s], probs = 1 - al, names = FALSE))
    names(thr[[s]]) <- paste0("alpha_", alphas)
  }
  calib_thresholds[[as.character(N)]] <- thr

  sec_per_dataset <- calib_elapsed / M_cal  # includes generation
  for (s in stat_names) {
    timing_rows[[length(timing_rows) + 1]] <- data.frame(
      stage = "1A", statistic = s, distance = distance_of[[s]], N = N,
      sec_per_dataset = sec_per_dataset, sec_per_calibration = calib_elapsed
    )
  }
  log_msg("Calibration N=%d done: M=%d elapsed=%.1fs (%.4f s/dataset)", N, M_cal, calib_elapsed, sec_per_dataset)
}

# --- Stage 1A full null grid: rejection rates ----------------------------
cells <- expand.grid(N = N_values, df_name = df_names, scale_name = scale_names,
                      stringsAsFactors = FALSE)
log_msg("Total grid cells: %d, R=%d reps/cell -> %d datasets", nrow(cells), R, nrow(cells) * R)

t_grid0 <- Sys.time()
cell_results <- mclapply(seq_len(nrow(cells)), function(idx) {
  cl <- cells[idx, ]
  N <- cl$N; dfs <- df_settings[[cl$df_name]]; sd_ <- scale_designs[[cl$scale_name]]
  mat <- t(vapply(seq_len(R), function(r) {
    one_dataset_stats(N, sd_$Sigma, dfs$family, dfs$nu, d, q, a_smooth)
  }, numeric(length(stat_names))))
  thr <- calib_thresholds[[as.character(N)]]
  out <- list()
  for (s in stat_names) {
    for (al in alphas) {
      tau <- thr[[s]][paste0("alpha_", al)]
      rr <- mean(mat[, s] > tau)
      out[[length(out) + 1]] <- data.frame(
        N = N, family = dfs$family, nu = ifelse(is.infinite(dfs$nu), NA_real_, dfs$nu),
        df_name = cl$df_name, scale_name = cl$scale_name, scale_type = sd_$type,
        rho_equicorr = sd_$rho_equicorr, statistic = s, distance = distance_of[[s]],
        alpha = al, tau_alpha = unname(tau), R = R, reject_rate = rr
      )
    }
  }
  do.call(rbind, out)
}, mc.cores = n_cores, mc.preschedule = FALSE)
grid_elapsed <- as.numeric(Sys.time() - t_grid0, units = "secs")
log_msg("Full grid computed in %.1fs", grid_elapsed)

res <- do.call(rbind, cell_results)
res <- gtc_add_region_metadata(res)
stopifnot(all(res$reject_rate >= 0 & res$reject_rate <= 1))
stopifnot(all(is.finite(res$tau_alpha)))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
pivotal_path <- file.path(out_dir, "exp1_size_pivotal.csv")
write.csv(res, pivotal_path, row.names = FALSE)
log_msg("Wrote %s (%d rows)", pivotal_path, nrow(res))

timing_df <- do.call(rbind, timing_rows)
timing_df <- gtc_add_region_metadata(timing_df)
timing_path <- file.path(out_dir, "exp1_timing.csv")
write.csv(timing_df, timing_path, row.names = FALSE)
log_msg("Wrote %s (%d rows)", timing_path, nrow(timing_df))

# --- Gate G1 check: worst-case size per (distance, statistic) -----------
worst <- do.call(rbind, lapply(split(res, list(res$statistic, res$alpha), drop = TRUE), function(sub) {
  data.frame(statistic = sub$statistic[1], distance = sub$distance[1], alpha = sub$alpha[1],
             worst_size = max(sub$reject_rate))
}))
worst <- worst[order(worst$alpha, worst$worst_size), ]
log_msg("=== Worst-case size by (distance, statistic, alpha) ===")
for (i in seq_len(nrow(worst))) {
  log_msg("  alpha=%.2f  %s (%s): worst-case size = %.4f", worst$alpha[i], worst$statistic[i], worst$distance[i], worst$worst_size[i])
}

any_valid_010 <- any(worst$alpha == 0.10 & worst$worst_size <= 0.10)
any_valid_005 <- any(worst$alpha == 0.05 & worst$worst_size <= 0.05)
log_msg("G1 (mode=%s): any (distance,statistic) with worst-case size <= 0.10 at alpha=0.10? %s", mode, any_valid_010)
log_msg("G1 (mode=%s): any (distance,statistic) with worst-case size <= 0.05 at alpha=0.05? %s", mode, any_valid_005)

close(log_con)
cat("DONE mode=", mode, "\n")
