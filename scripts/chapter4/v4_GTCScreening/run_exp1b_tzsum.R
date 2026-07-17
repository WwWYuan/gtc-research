# Experiment 1, Stage 1B (deferred, now triggered by Experiment 2 evidence):
# T_zsum has never been calibrated or size-checked, because Stage 1A's G1
# passed via (C02, T_chi2) and Stage 1B was therefore skipped
# (experiment1_contract.md). Experiment 2 Stage A shows the analytic
# statistics are badly underpowered at n=200 (task.md, 2026-07-06), which
# triggers evaluating T_zsum per experiment2_contract.md Stage A. Before
# power/Stage B, T_zsum needs (i) its own pivotal calibration reference and
# (ii) a size spot-check -- not a full re-run of Exp1's whole H0 grid, but a
# reduced set of the cells Exp1 identified as the worst stress points
# (high equicorrelation, ar1, mixed scale, low nu; task.md decision log
# 2026-07-06: "size inflates monotonically with equicorrelation rho, worst at
# rho=0.9 and ar1_075, roughly uniformly across nu").
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp1b_tzsum.R smoke
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp1b_tzsum.R full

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
log_con <- file(file.path(log_dir, sprintf("exp1b_%s.log", mode)), open = "wt")
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_con)
}

d <- 9L
q <- 0.6
a_smooth <- 0.5
n_cores <- max(1L, as.integer(Sys.getenv("GTC_EXP1B_CORES", unset = as.character(max(1, parallel::detectCores() - 1L)))))

make_equicorr <- function(d, rho) { S <- matrix(rho, d, d); diag(S) <- 1; S }
make_ar1 <- function(d, rho) rho^abs(outer(seq_len(d), seq_len(d), "-"))
s0_signed <- c(1, -1, 1, 1, -1, 1, -1, -1, 1)
make_signed_factor <- function(d, s, w = 0.5) w * diag(d) + (1 - w) * outer(s, s)

gen_dataset <- function(N, Sigma, family, nu, d) {
  if (family == "gaussian") {
    L <- chol(Sigma)
    Z <- matrix(rnorm(N * d), N, d) %*% L
    pnorm(Z)
  } else {
    nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu, scale = Sigma)
  }
}

# --- canonical calibration model (same as Exp1 Stage 1A) -------------------
canon_family <- "t"; canon_nu <- 5
canon_Sigma <- make_equicorr(d, 0.7)

# --- stress null cells (subset of Exp1's grid, the identified failure modes)
stress_cells <- list(
  list(name = "t_nu2_equicorr_0.9",      family = "t", nu = 2,   Sigma = make_equicorr(d, 0.9)),
  list(name = "t_nu2_ar1_075",           family = "t", nu = 2,   Sigma = make_ar1(d, 0.75)),
  list(name = "gaussian_equicorr_0.9",   family = "gaussian", nu = Inf, Sigma = make_equicorr(d, 0.9)),
  list(name = "gaussian_ar1_075",        family = "gaussian", nu = Inf, Sigma = make_ar1(d, 0.75)),
  list(name = "t_nu2_equicorr_-0.12",    family = "t", nu = 2,   Sigma = make_equicorr(d, -0.12)),
  list(name = "t_nu15_signed_factor_050", family = "t", nu = 15, Sigma = make_signed_factor(d, s0_signed, 0.5))
)

if (mode == "smoke") {
  N_values <- c(200L)
  B_values <- c(200L)
  M_cal <- 50L
  R_check <- 20L
  stress_cells <- stress_cells[1:2]
} else {
  N_values <- c(200L, 500L, 1000L)
  B_values <- c(100L, 200L)
  M_cal <- 1000L
  R_check <- 300L
}
alphas <- c(0.05, 0.10)

log_msg("Mode=%s N=%s B=%s M_cal=%d R_check=%d stress_cells=%d cores=%d",
        mode, paste(N_values, collapse = ","), paste(B_values, collapse = ","),
        M_cal, R_check, length(stress_cells), n_cores)

# --- calibration: pivotal reference per (N, B) ------------------------------
calib_rows <- list()
tau_lookup <- list()  # tau_lookup[[paste(N,B)]][[paste0("alpha_",alpha)]]

for (N in N_values) {
  for (B in B_values) {
    t0 <- Sys.time()
    vals <- unlist(mclapply(seq_len(M_cal), function(m) {
      U <- gen_dataset(N, canon_Sigma, canon_family, canon_nu, d)
      gtc_T_zsum(U, q = q, a = a_smooth, B = B)
    }, mc.cores = n_cores, mc.preschedule = FALSE))
    stopifnot(all(is.finite(vals)))
    elapsed <- as.numeric(Sys.time() - t0, units = "secs")
    key <- paste(N, B)
    thr <- sapply(alphas, function(al) stats::quantile(vals, probs = 1 - al, names = FALSE))
    names(thr) <- paste0("alpha_", alphas)
    tau_lookup[[key]] <- thr
    for (al in alphas) {
      calib_rows[[length(calib_rows) + 1]] <- data.frame(
        N = N, B = B, alpha = al, tau_alpha = unname(thr[paste0("alpha_", al)]),
        M = M_cal, sec_per_dataset = elapsed / M_cal, sec_per_calibration = elapsed
      )
    }
    log_msg("Calib N=%d B=%d: M=%d elapsed=%.1fs (%.4f s/dataset)", N, B, M_cal, elapsed, elapsed / M_cal)
  }
}
calib_df <- do.call(rbind, calib_rows)
calib_df <- gtc_add_region_metadata(calib_df)
calib_path <- file.path(out_dir, sprintf("exp1b_tzsum_calibration%s.csv", if (mode == "smoke") "_smoke" else ""))
write.csv(calib_df, calib_path, row.names = FALSE)
log_msg("Wrote %s (%d rows)", calib_path, nrow(calib_df))

# --- size spot-check on stress cells -----------------------------------------
check_grid <- expand.grid(N = N_values, B = B_values, cell = seq_along(stress_cells), stringsAsFactors = FALSE)
t0 <- Sys.time()
check_results <- mclapply(seq_len(nrow(check_grid)), function(idx) {
  g <- check_grid[idx, ]
  sc <- stress_cells[[g$cell]]
  vals <- vapply(seq_len(R_check), function(r) {
    U <- gen_dataset(g$N, sc$Sigma, sc$family, sc$nu, d)
    gtc_T_zsum(U, q = q, a = a_smooth, B = g$B)
  }, numeric(1))
  thr <- tau_lookup[[paste(g$N, g$B)]]
  out <- lapply(alphas, function(al) {
    tau <- thr[paste0("alpha_", al)]
    data.frame(cell = sc$name, family = sc$family, nu = ifelse(is.infinite(sc$nu), NA_real_, sc$nu),
               N = g$N, B = g$B, alpha = al, tau_alpha = unname(tau), R = R_check,
               reject_rate = mean(vals > tau))
  })
  do.call(rbind, out)
}, mc.cores = n_cores, mc.preschedule = FALSE)
elapsed <- as.numeric(Sys.time() - t0, units = "secs")
log_msg("Size spot-check computed in %.1fs", elapsed)

check_df <- do.call(rbind, check_results)
check_df <- gtc_add_region_metadata(check_df)
stopifnot(all(check_df$reject_rate >= 0 & check_df$reject_rate <= 1))
check_path <- file.path(out_dir, sprintf("exp1_size_targeted%s.csv", if (mode == "smoke") "_smoke" else ""))
write.csv(check_df, check_path, row.names = FALSE)
log_msg("Wrote %s (%d rows)", check_path, nrow(check_df))

worst <- do.call(rbind, lapply(split(check_df, list(check_df$B, check_df$alpha), drop = TRUE), function(sub) {
  data.frame(B = sub$B[1], alpha = sub$alpha[1], worst_size = max(sub$reject_rate),
             worst_cell = sub$cell[which.max(sub$reject_rate)], worst_N = sub$N[which.max(sub$reject_rate)])
}))
worst <- worst[order(worst$alpha, worst$B), ]
log_msg("=== T_zsum worst-case size on stress-cell spot-check by (B, alpha) ===")
for (i in seq_len(nrow(worst))) {
  log_msg("  alpha=%.2f B=%d: worst-case size=%.4f at cell=%s N=%d",
          worst$alpha[i], worst$B[i], worst$worst_size[i], worst$worst_cell[i], worst$worst_N[i])
}

close(log_con)
cat("DONE mode=", mode, "\n")
