# Experiment 7: final-statistic shootout (experiment7_final_statistic_contract.md).
#
# Candidates (all scored on identical seed-paired datasets):
#   T_chi2_C02 at q .60/.80 (baseline; .75/.85/.90 as diagnostics),
#   T_max over the guard-surviving q grid (jointly calibrated),
#   CF_LINEAR_prod q .60/.80 and CF_LR_prod q .60 (donor template library),
#   T_EC q .60/.80 (between-pair; all-pair diagnostic),
#   T_lambda with k = ceil(0.2 n) primary / k = ceil(sqrt(n)) sensitivity.
#
# Calibration: pseudo-true nearest-t pivotal null per rho arm
# (O2_tau nu_hat: 3.9369 @ rho .3, 4.3502 @ rho .7), M draws per (arm, N),
# type-8 95th percentile thresholds; independent self-check batch.
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp7_final_statistic.R smoke
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp7_final_statistic.R full   # pilot (MANUAL gate)
# Modes: smoke | calibrate | size | power | full   (calibrate/size/power = pilot stages)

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
exp_dir <- file.path("scripts", "chapter4", "v4_GTCScreening")
source(file.path(exp_dir, "R", "gtc_screening_lib.R"))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "smoke"
stopifnot(mode %in% c("smoke", "calibrate", "size", "power", "full"))
smoke <- mode == "smoke"
stages <- if (mode %in% c("smoke", "full")) c("calibrate", "size", "power") else mode
if (smoke) stages <- c("calibrate", "power")  # E7-S1: no size grid in smoke

out_dir <- file.path(exp_dir, "results")
log_dir <- file.path(out_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(log_dir, sprintf("exp7_%s.log", mode)), open = "wt")
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n"); cat(msg, "\n", file = log_con); flush(log_con)
}
res_path <- function(name) {
  if (smoke) name <- sub("\\.csv$", "_smoke.csv", name)
  file.path(out_dir, name)
}

# --- frozen design -----------------------------------------------------------
d <- 6L
S0 <- c(1, 1, 1, 2, 2, 2)
BASE <- 20260722L
alpha <- 0.05
q_grid <- c(0.60, 0.75, 0.80, 0.85, 0.90)
q_names <- paste0("q", q_grid * 100)
guard_min_median_M <- 5
n_cores <- max(1L, as.integer(Sys.getenv("EXP7_CORES", unset = "4")))

pt <- gtc_pair_types(S0)

# pseudo-true nearest-t nulls (O2_tau); read exact values from the oracle CSV
pseudo_path <- file.path(exp_dir, "oracle_azure_results_20260713", "final",
                         "oracle_pseudotrue_parameters.csv")
nu_arm <- c(`0.3` = 3.9369, `0.7` = 4.3502)
if (file.exists(pseudo_path)) {
  ps <- read.csv(pseudo_path, stringsAsFactors = FALSE)
  ps <- ps[ps$comparison == "O2_tau" & ps$nu1 == 2 & ps$nu2 == 8, ]
  for (r in seq_len(nrow(ps))) nu_arm[[as.character(ps$rho[r])]] <- ps$nu_hat[r]
}
log_msg("pseudo-true nulls: nu(rho=.3)=%.6f nu(rho=.7)=%.6f", nu_arm[["0.3"]], nu_arm[["0.7"]])

# CF template library (donor arm = the OTHER rho)
tpl <- read.csv(file.path(out_dir, "exp7_templates.csv"), stringsAsFactors = FALSE)
stopifnot(all(tpl$reconciled))
theta_vec <- function(donor_rho, q) {
  sub <- tpl[abs(tpl$donor_rho - donor_rho) < 1e-9 & abs(tpl$q - q) < 1e-9, ]
  stopifnot(nrow(sub) == 3)
  th <- setNames(sub$theta, sub$pair_type)
  unname(th[pt$type])
}
donor_of <- c(`0.3` = 0.7, `0.7` = 0.3)
thetas <- list()
for (arm in c("0.3", "0.7")) {
  thetas[[arm]] <- list(q60 = theta_vec(donor_of[[arm]], 0.60),
                        q80 = theta_vec(donor_of[[arm]], 0.80))
}

# --- generators --------------------------------------------------------------
make_equicorr <- function(rho) { S <- matrix(rho, d, d); diag(S) <- 1; S }
make_ar1 <- function(rho) rho^abs(outer(seq_len(d), seq_len(d), "-"))
make_signed_factor <- function(w = 0.5) {
  s <- c(1, -1, 1, 1, -1, 1)
  S <- w * diag(d) + (1 - w) * outer(s, s); diag(S) <- 1; S
}
gen_null_t <- function(N, Sigma, nu) nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu, scale = Sigma)
gen_gaussian <- function(N, Sigma) {
  L <- chol(Sigma)
  pnorm(matrix(rnorm(N * d), N, d) %*% L)
}
gen_gtc <- function(N, Sigma) nvmix::rgStudentcopula(N, groupings = S0, df = c(2, 8), scale = Sigma)

# --- one-pass scoring of every candidate on a dataset ------------------------
score_dataset <- function(U, arm) {
  th <- thetas[[arm]]
  timing <- c()

  t0 <- proc.time()[["elapsed"]]
  cnt60 <- gtc_counts_profile(U, q_grid = 0.60)
  timing["counts_q60_only"] <- proc.time()[["elapsed"]] - t0

  t0 <- proc.time()[["elapsed"]]
  prof <- gtc_counts_profile(U, q_grid = q_grid)
  timing["counts_profile_5q"] <- proc.time()[["elapsed"]] - t0

  scores <- setNames(vapply(prof, function(p) p$T_chi2, numeric(1)),
                     paste0("T_chi2_", q_names))
  med_M <- setNames(vapply(prof, function(p) p$median_M, numeric(1)), q_names)

  cf60 <- gtc_cf_scores(prof[["q60"]]$A, prof[["q60"]]$B, th$q60)
  cf80 <- gtc_cf_scores(prof[["q80"]]$A, prof[["q80"]]$B, th$q80)
  scores["CF_LINEAR_q60"] <- cf60[["CF_LINEAR"]]
  scores["CF_LR_q60"] <- cf60[["CF_LR"]]
  scores["CF_LINEAR_q80"] <- cf80[["CF_LINEAR"]]

  t0 <- proc.time()[["elapsed"]]
  ec60 <- gtc_T_EC(U, q = 0.60, S0 = S0)
  timing["T_EC_q60"] <- proc.time()[["elapsed"]] - t0
  t0 <- proc.time()[["elapsed"]]
  ec80 <- gtc_T_EC(U, q = 0.80, S0 = S0)
  timing["T_EC_q80"] <- proc.time()[["elapsed"]] - t0
  scores["T_EC_q60"] <- ec60[["T_EC_between"]]
  scores["T_EC_all_q60"] <- ec60[["T_EC_allpair"]]
  scores["T_EC_q80"] <- ec80[["T_EC_between"]]
  scores["T_EC_all_q80"] <- ec80[["T_EC_allpair"]]

  t0 <- proc.time()[["elapsed"]]
  scores["T_lambda_k02"] <- gtc_T_lambda(U, k = ceiling(0.2 * nrow(U)), S0 = S0)
  scores["T_lambda_ksqrt"] <- gtc_T_lambda(U, k = ceiling(sqrt(nrow(U))), S0 = S0)
  timing["T_lambda_both_k"] <- proc.time()[["elapsed"]] - t0

  list(scores = scores, med_M = med_M, timing = timing)
}

# statistic names that get thresholds (T_max added after the guard)
stat_names <- c(paste0("T_chi2_", q_names), "CF_LINEAR_q60", "CF_LINEAR_q80",
                "CF_LR_q60", "T_EC_q60", "T_EC_q80", "T_EC_all_q60", "T_EC_all_q80",
                "T_lambda_k02", "T_lambda_ksqrt")

# --- mode sizes --------------------------------------------------------------
if (smoke) {
  N_values <- c(500L)
  M_cal <- 200L
  R_check <- 200L
  R_power <- 25L
  R_size <- 0L
} else {
  N_values <- c(500L, 1000L)
  M_cal <- 2000L
  R_check <- 1000L
  R_power <- 1000L
  R_size <- 1000L
}
kN_of <- setNames(seq_along(N_values), as.character(N_values))
arms <- c("0.3", "0.7")
arm_idx <- setNames(seq_along(arms), arms)

type8_q95 <- function(x) as.numeric(stats::quantile(x, probs = 1 - alpha, type = 8))

score_batch <- function(seeds, gen_fun, arm) {
  res <- mclapply(seeds, function(s) {
    set.seed(s)
    U <- gen_fun()
    score_dataset(U, arm)
  }, mc.cores = n_cores)
  bad <- vapply(res, function(x) is.null(x$scores) || any(!is.finite(x$scores)), logical(1))
  if (any(bad)) stop("Non-finite scores in batch (", sum(bad), " dataset(s))")
  res
}

timing_rows <- list()
collect_timing <- function(res, N, label) {
  tm <- do.call(rbind, lapply(res, function(x) x$timing))
  for (blk in colnames(tm)) {
    timing_rows[[length(timing_rows) + 1L]] <<- data.frame(
      batch = label, N = N, block = blk, n_datasets = nrow(tm),
      mean_sec = mean(tm[, blk]), median_sec = stats::median(tm[, blk]),
      stringsAsFactors = FALSE
    )
  }
}

## ==== stage: calibrate =======================================================
thresholds <- list(); guard <- list(); selfcheck <- list(); null_ref <- list()
if ("calibrate" %in% stages) {
  for (arm in arms) {
    rho <- as.numeric(arm); nu0 <- nu_arm[[arm]]
    Sigma <- make_equicorr(rho)
    for (N in N_values) {
      kN <- kN_of[[as.character(N)]]
      seeds_cal <- BASE + 90000000 + arm_idx[[arm]] * 10000000 + kN * 1000000 + seq_len(M_cal)
      log_msg("calibrate arm rho=%s N=%d (M=%d) ...", arm, N, M_cal)
      res <- score_batch(seeds_cal, function() gen_null_t(N, Sigma, nu0), arm)
      collect_timing(res, N, sprintf("calibration_arm%s", arm))
      S <- do.call(rbind, lapply(res, function(x) x$scores))

      # sparse-count guard -> active q set for T_max
      medM <- colMeans(do.call(rbind, lapply(res, function(x) x$med_M)))
      active <- q_names[medM >= guard_min_median_M]
      for (qi in seq_along(q_names)) {
        guard[[length(guard) + 1L]] <- data.frame(
          arm_rho = rho, N = N, q = q_grid[qi], mean_median_M = medM[qi],
          active_in_T_max = q_names[qi] %in% active, stringsAsFactors = FALSE
        )
      }
      Tmax_cal <- apply(S[, paste0("T_chi2_", active), drop = FALSE], 1, max)
      S <- cbind(S, T_max = Tmax_cal)

      thr <- vapply(colnames(S), function(nm) type8_q95(S[, nm]), numeric(1))
      for (nm in names(thr)) {
        thresholds[[length(thresholds) + 1L]] <- data.frame(
          arm_rho = rho, N = N, statistic = nm, threshold = thr[[nm]],
          active_q = paste(active, collapse = "+"), M = M_cal, stringsAsFactors = FALSE
        )
      }
      for (nm in colnames(S)) {
        null_ref[[length(null_ref) + 1L]] <- data.frame(
          arm_rho = rho, N = N, statistic = nm, draw = seq_len(nrow(S)),
          score = S[, nm], stringsAsFactors = FALSE
        )
      }

      # independent self-check batch
      seeds_chk <- BASE + 90000000 + arm_idx[[arm]] * 10000000 + kN * 1000000 + 500000 + seq_len(R_check)
      res_chk <- score_batch(seeds_chk, function() gen_null_t(N, Sigma, nu0), arm)
      Sc <- do.call(rbind, lapply(res_chk, function(x) x$scores))
      Sc <- cbind(Sc, T_max = apply(Sc[, paste0("T_chi2_", active), drop = FALSE], 1, max))
      se_band <- 3 * sqrt(alpha * (1 - alpha) / R_check)
      for (nm in colnames(Sc)) {
        achieved <- mean(Sc[, nm] > thr[[nm]])
        selfcheck[[length(selfcheck) + 1L]] <- data.frame(
          arm_rho = rho, N = N, statistic = nm, achieved = achieved,
          n_draws = R_check, band = se_band, pass = abs(achieved - alpha) <= se_band,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  write.csv(do.call(rbind, thresholds), res_path("exp7_thresholds.csv"), row.names = FALSE)
  write.csv(do.call(rbind, guard), res_path("exp7_q_guard.csv"), row.names = FALSE)
  write.csv(do.call(rbind, selfcheck), res_path("exp7_selfcheck.csv"), row.names = FALSE)
  write.csv(do.call(rbind, null_ref), res_path("exp7_null_reference.csv"), row.names = FALSE)
}

thr_df <- read.csv(res_path("exp7_thresholds.csv"), stringsAsFactors = FALSE)
get_thr <- function(arm, N) {
  sub <- thr_df[abs(thr_df$arm_rho - as.numeric(arm)) < 1e-9 & thr_df$N == N, ]
  setNames(sub$threshold, sub$statistic)
}
get_active <- function(arm, N) {
  sub <- thr_df[abs(thr_df$arm_rho - as.numeric(arm)) < 1e-9 & thr_df$N == N & thr_df$statistic == "T_max", ]
  strsplit(sub$active_q[1], "+", fixed = TRUE)[[1]]
}
add_T_max <- function(S, arm, N) {
  cbind(S, T_max = apply(S[, paste0("T_chi2_", get_active(arm, N)), drop = FALSE], 1, max))
}

## ==== stage: size ============================================================
if ("size" %in% stages && R_size > 0) {
  size_scales <- list(
    equi_030 = list(Sigma = make_equicorr(0.3), arm = "0.3"),
    equi_070 = list(Sigma = make_equicorr(0.7), arm = "0.7"),
    equi_090 = list(Sigma = make_equicorr(0.9), arm = "0.7"),
    ar1_075 = list(Sigma = make_ar1(0.75), arm = "0.7"),
    signed_factor_050 = list(Sigma = make_signed_factor(0.5), arm = "0.7")
  )
  size_families <- list(
    gaussian = list(family = "gaussian", nu = Inf),
    t_nu2 = list(family = "t", nu = 2),
    t_nu5 = list(family = "t", nu = 5),
    t_nu15 = list(family = "t", nu = 15)
  )
  size_rows <- list()
  g <- 0L
  for (sc_name in names(size_scales)) {
    for (fam_name in names(size_families)) {
      g <- g + 1L
      sc <- size_scales[[sc_name]]; fam <- size_families[[fam_name]]
      for (N in N_values) {
        kN <- kN_of[[as.character(N)]]
        seeds <- BASE + 50000000 + g * 100000 + kN * 50000 + seq_len(R_size)
        gen <- if (fam$family == "gaussian") function() gen_gaussian(N, sc$Sigma) else function() gen_null_t(N, sc$Sigma, fam$nu)
        log_msg("size cell %s x %s N=%d ...", sc_name, fam_name, N)
        res <- score_batch(seeds, gen, sc$arm)
        S <- add_T_max(do.call(rbind, lapply(res, function(x) x$scores)), sc$arm, N)
        thr <- get_thr(sc$arm, N)
        for (nm in colnames(S)) {
          rej <- mean(S[, nm] > thr[[nm]])
          size_rows[[length(size_rows) + 1L]] <- data.frame(
            scale = sc_name, family = fam_name, arm_rho = as.numeric(sc$arm), N = N,
            statistic = nm, size = rej, R = R_size,
            mc_se = sqrt(rej * (1 - rej) / R_size), stringsAsFactors = FALSE
          )
        }
      }
    }
  }
  write.csv(do.call(rbind, size_rows), res_path("exp7_size_pivotal.csv"), row.names = FALSE)
}

## ==== stage: power ===========================================================
if ("power" %in% stages) {
  power_rows <- list(); gain_rows <- list(); raw_rej <- list()
  cell_id <- 0L
  for (arm in arms) {
    rho <- as.numeric(arm); Sigma <- make_equicorr(rho)
    for (N in N_values) {
      cell_id <- cell_id + 1L
      seeds <- BASE + cell_id * 100000 + seq_len(R_power)
      log_msg("power cell rho=%s N=%d (R=%d) ...", arm, N, R_power)
      res <- score_batch(seeds, function() gen_gtc(N, Sigma), arm)
      collect_timing(res, N, sprintf("power_arm%s", arm))
      S <- add_T_max(do.call(rbind, lapply(res, function(x) x$scores)), arm, N)
      thr <- get_thr(arm, N)
      rej <- sapply(colnames(S), function(nm) as.numeric(S[, nm] > thr[[nm]]))
      raw_rej[[sprintf("%s_%d", arm, N)]] <- rej
      for (nm in colnames(S)) {
        p <- mean(rej[, nm])
        power_rows[[length(power_rows) + 1L]] <- data.frame(
          rho = rho, N = N, statistic = nm, power = p, R = R_power,
          mc_se = sqrt(p * (1 - p) / R_power), stringsAsFactors = FALSE
        )
      }
      # paired gain vs baseline T_chi2_q60 (deterministic bootstrap)
      base <- rej[, "T_chi2_q60"]
      set.seed(BASE)
      n_boot <- if (smoke) 1000L else 10000L
      bidx <- matrix(sample.int(R_power, R_power * n_boot, replace = TRUE), R_power, n_boot)
      for (nm in setdiff(colnames(rej), "T_chi2_q60")) {
        diffs <- rej[, nm] - base
        boot <- colMeans(matrix(diffs[bidx], R_power, n_boot))
        ci <- stats::quantile(boot, c(0.025, 0.975), type = 8)
        gain_rows[[length(gain_rows) + 1L]] <- data.frame(
          rho = rho, N = N, statistic = nm, gain = mean(diffs),
          ci_lo = ci[[1]], ci_hi = ci[[2]], n_boot = n_boot, stringsAsFactors = FALSE
        )
      }
    }
  }
  write.csv(do.call(rbind, power_rows), res_path("exp7_power.csv"), row.names = FALSE)
  write.csv(do.call(rbind, gain_rows), res_path("exp7_paired_gain.csv"), row.names = FALSE)
}

if (length(timing_rows)) {
  write.csv(do.call(rbind, timing_rows), res_path("exp7_timing.csv"), row.names = FALSE)
}

## ==== smoke summary ==========================================================
if (smoke) {
  cat("\n== E7-S1 smoke summary ==\n")
  sc <- read.csv(res_path("exp7_selfcheck.csv"), stringsAsFactors = FALSE)
  cat(sprintf("self-check: %d/%d statistics within 3*SE band of alpha=0.05\n",
              sum(sc$pass), nrow(sc)))
  if (any(!sc$pass)) print(sc[!sc$pass, ], row.names = FALSE)
  gu <- read.csv(res_path("exp7_q_guard.csv"), stringsAsFactors = FALSE)
  cat("\nsparse-count guard verdicts:\n"); print(gu, row.names = FALSE)
  pw <- read.csv(res_path("exp7_power.csv"), stringsAsFactors = FALSE)
  keep <- c("T_chi2_q60", "T_chi2_q80", "T_max", "CF_LINEAR_q60", "CF_LINEAR_q80",
            "CF_LR_q60", "T_EC_q60", "T_EC_q80", "T_lambda_k02")
  cat("\npower (R=25, descriptive only):\n")
  print(pw[pw$statistic %in% keep, ], row.names = FALSE)
  tm <- read.csv(res_path("exp7_timing.csv"), stringsAsFactors = FALSE)
  cat("\nper-block pure evaluation time (sec/dataset):\n")
  agg <- aggregate(cbind(mean_sec, median_sec) ~ block + N, data = tm, FUN = mean)
  print(agg, row.names = FALSE)
}

log_msg("done (%s)", mode)
