# Experiment 3: aggregation-statistic shootout (experiment3_contract.md).
# Stage 1: matched H0/H1 AUC ranking of candidate scalarizations of the C02
#          per-pair scores (T_chi2 baseline, top-K, rowsum, |rho|-weighted,
#          Mahalanobis with canonical-null moments).
# Stage 2: pivotal calibration (M per N, FULL null sample persisted) + full
#          Experiment-1 null grid for the Stage-1 survivors (gate G3-A).
# Stage 3: power at the calibrated operating thresholds, reusing the Stage-1
#          raw per-dataset statistics (no new simulation).
#
# All datasets are seed-pinned as a deterministic function of
# (stage, cell, rep) -- see experiment3_contract.md "Seed scheme".
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp3_stats_shootout.R smoke
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp3_stats_shootout.R stage1
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp3_stats_shootout.R stage2
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp3_stats_shootout.R stage3
#   Rscript scripts/chapter4/v4_GTCScreening/run_exp3_stats_shootout.R full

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
stopifnot(mode %in% c("smoke", "stage1", "stage2", "stage3", "full"))
stages <- switch(mode,
  smoke  = c("stage1", "stage2", "stage3"),
  full   = c("stage1", "stage2", "stage3"),
  mode
)
smoke <- mode == "smoke"

out_dir <- file.path("scripts", "chapter4", "v4_GTCScreening", "results")
log_dir <- file.path(out_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(log_dir, sprintf("exp3_%s.log", mode)), open = "wt")
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_con)
  flush(log_con)
}
res_path <- function(name) {
  if (smoke) name <- sub("\\.csv$", "_smoke.csv", name)
  file.path(out_dir, name)
}

d <- 9L
q <- 0.6
a_smooth <- 0.5
S0 <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)
BASE <- 20260709L
alphas <- c(0.05, 0.10)
stat_names <- c("T_chi2_C02", "T_top1", "T_top4", "T_top8", "T_top16",
                "T_rowsum", "T_wchi2", "T_mahal")
n_cores <- max(1L, as.integer(Sys.getenv("GTC_EXP3_CORES", unset = as.character(max(1, parallel::detectCores() - 1L)))))

# --- mode-specific sizes -----------------------------------------------------
if (smoke) {
  N_values <- c(200L)
  R_auc    <- 20L    # stage 1 reps per hypothesis per cell
  M_sigma  <- 100L   # canonical-null z-draws for T_mahal moments
  M_cal    <- 100L   # pivotal calibration reference size
  R_check  <- 100L   # self-consistency batch
  R_size   <- 20L    # stage 2 null-grid reps per cell
  B_boot   <- 200L   # paired bootstrap resamples for delta-AUC SE
} else {
  N_values <- c(200L, 500L, 1000L)
  R_auc    <- 500L
  M_sigma  <- 2000L
  M_cal    <- 2000L
  R_check  <- 500L
  R_size   <- 1000L
  B_boot   <- 1000L
}
kN_of <- setNames(seq_along(N_values), as.character(N_values))

# --- designs (identical to run_exp1_size.R / run_exp2_power.R) ---------------
make_equicorr <- function(d, rho) { S <- matrix(rho, d, d); diag(S) <- 1; S }
make_ar1 <- function(d, rho) rho^abs(outer(seq_len(d), seq_len(d), "-"))
s0_sign <- c(1, -1, 1, 1, -1, 1, -1, -1, 1)
make_signed_factor <- function(d, s, w = 0.5) w * diag(d) + (1 - w) * outer(s, s)

equicorr_rhos <- c(-0.12, 0.1, 0.3, 0.5, 0.7, 0.9)
scale_designs <- list()
for (rho in equicorr_rhos) {
  nm <- paste0("equicorr_", formatC(rho, format = "f", digits = 2))
  scale_designs[[nm]] <- list(Sigma = make_equicorr(d, rho), type = "equicorr", rho_equicorr = rho)
}
scale_designs[["signed_factor_050"]] <- list(Sigma = make_signed_factor(d, s0_sign, 0.5), type = "signed_factor", rho_equicorr = NA_real_)
scale_designs[["ar1_075"]] <- list(Sigma = make_ar1(d, 0.75), type = "ar1", rho_equicorr = NA_real_)

df_settings <- list(
  gaussian = list(family = "gaussian", nu = Inf),
  t_nu2  = list(family = "t", nu = 2),
  t_nu3  = list(family = "t", nu = 3),
  t_nu5  = list(family = "t", nu = 5),
  t_nu8  = list(family = "t", nu = 8),
  t_nu15 = list(family = "t", nu = 15)
)

gen_gtc <- function(N, Sigma, nu0) nvmix::rgStudentcopula(N, groupings = S0, df = nu0, scale = Sigma)
gen_null_t <- function(N, Sigma, nu) nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu, scale = Sigma)
gen_dataset <- function(N, Sigma, family, nu) {
  if (family == "gaussian") {
    L <- chol(Sigma)
    pnorm(matrix(rnorm(N * d), N, d) %*% L)
  } else {
    gen_null_t(N, Sigma, nu)
  }
}

canon_Sigma <- scale_designs[["equicorr_0.70"]]$Sigma  # canonical H0: t, nu=5, rho=0.7
canon_nu <- 5

# --- T_mahal null moments per N (persisted, reused across stages) ------------
zmoments_path <- function(N) res_path(sprintf("exp3_null_zmoments_N%d.csv", N))

save_zmoments <- function(mm, N) {
  np <- length(mm$mu)
  rows <- rbind(
    data.frame(kind = "mu", i = seq_len(np), j = NA_integer_, value = mm$mu),
    data.frame(kind = "sigma", i = rep(seq_len(np), np), j = rep(seq_len(np), each = np),
               value = as.vector(mm$Sigma))
  )
  rows <- gtc_add_region_metadata(rows)
  write.csv(rows, zmoments_path(N), row.names = FALSE)
}

load_zmoments <- function(N) {
  rows <- read.csv(zmoments_path(N), stringsAsFactors = FALSE)
  mu <- rows$value[rows$kind == "mu"][order(rows$i[rows$kind == "mu"])]
  np <- length(mu)
  Sigma <- matrix(0, np, np)
  sg <- rows[rows$kind == "sigma", ]
  Sigma[cbind(sg$i, sg$j)] <- sg$value
  Sigma_reg <- Sigma + 1e-6 * mean(diag(Sigma)) * diag(np)
  list(mu = mu, Sigma = Sigma, Sigma_inv = solve(Sigma_reg))
}

get_mahal <- function(N) {
  if (file.exists(zmoments_path(N))) return(load_zmoments(N))
  kN <- kN_of[[as.character(N)]]
  log_msg("Estimating T_mahal null z-moments: N=%d, M_sigma=%d (canonical t nu=5 rho=0.7)", N, M_sigma)
  t0 <- Sys.time()
  Z <- mclapply(seq_len(M_sigma), function(m) {
    set.seed(BASE + 80000000L + kN * 100000L + m)
    U <- gen_null_t(N, canon_Sigma, canon_nu)
    gtc_pairwise(U, q = q, a = a_smooth)$z
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  Z <- do.call(rbind, Z)
  stopifnot(all(is.finite(Z)))
  mm <- gtc_null_z_moments(Z)
  save_zmoments(mm, N)
  log_msg("  z-moments N=%d done in %.1fs -> %s", N,
          as.numeric(Sys.time() - t0, units = "secs"), zmoments_path(N))
  load_zmoments(N)  # round-trip through the persisted file for reproducibility
}

one_dataset_stats <- function(U, mahal) {
  pw <- gtc_pairwise(U, q = q, a = a_smooth)
  gtc_aggregate_stats_v2(pw, mahal = mahal)
}

auc_of <- function(x1, x0) {
  rk <- rank(c(x1, x0))
  n1 <- length(x1); n0 <- length(x0)
  (sum(rk[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# --- stage 1 cell grid (deterministic order shared by stages 1 and 3) --------
alt_defs <- list(
  alt_reference = list(nu0 = c(2, 5, 8, 15), rhos = if (smoke) c(0.7) else c(0.3, 0.5, 0.7)),
  alt_no_low_nu = list(nu0 = c(8, 8, 12, 15), rhos = if (smoke) numeric(0) else c(0.7)),
  alt_small_gap = list(nu0 = c(5, 6, 7, 8),  rhos = if (smoke) numeric(0) else c(0.7))
)
s1_cells <- list()
for (alt_name in names(alt_defs)) {
  ad <- alt_defs[[alt_name]]
  for (rho in ad$rhos) for (N in N_values) {
    s1_cells[[length(s1_cells) + 1]] <- list(
      c = length(s1_cells) + 1L, alt = alt_name, nu0 = ad$nu0, rho = rho, N = N)
  }
}

# =============================== Stage 1 =====================================
run_stage1 <- function() {
  log_msg("=== Stage 1: AUC ranking, %d cells, R=%d/hypothesis, cores=%d ===",
          length(s1_cells), R_auc, n_cores)
  mahal_by_N <- setNames(lapply(N_values, get_mahal), as.character(N_values))

  t0 <- Sys.time()
  raw_rows <- mclapply(s1_cells, function(cl) {
    mahal <- mahal_by_N[[as.character(cl$N)]]
    Sigma <- make_equicorr(d, cl$rho)
    nu_null <- round(mean(cl$nu0))
    one_rep <- function(r, hyp) {
      offset <- if (hyp == "H1") 0L else 50000L
      set.seed(BASE + cl$c * 100000L + offset + r)
      U <- if (hyp == "H1") gen_gtc(cl$N, Sigma, cl$nu0) else gen_null_t(cl$N, Sigma, nu_null)
      one_dataset_stats(U, mahal)
    }
    mat_h1 <- t(vapply(seq_len(R_auc), one_rep, numeric(length(stat_names)), hyp = "H1"))
    mat_h0 <- t(vapply(seq_len(R_auc), one_rep, numeric(length(stat_names)), hyp = "H0"))
    rbind(
      data.frame(alt = cl$alt, rho = cl$rho, N = cl$N, nu0 = paste(cl$nu0, collapse = "_"),
                 nu_null = nu_null, hypothesis = "H1", rep = seq_len(R_auc), mat_h1),
      data.frame(alt = cl$alt, rho = cl$rho, N = cl$N, nu0 = paste(cl$nu0, collapse = "_"),
                 nu_null = nu_null, hypothesis = "H0", rep = seq_len(R_auc), mat_h0)
    )
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  log_msg("Stage 1 simulation done in %.1fs", as.numeric(Sys.time() - t0, units = "secs"))

  raw <- do.call(rbind, raw_rows)
  raw <- gtc_add_region_metadata(raw)
  stopifnot(all(is.finite(as.matrix(raw[, stat_names]))))
  write.csv(raw, res_path("exp3_shootout_raw.csv"), row.names = FALSE)
  log_msg("Wrote %s (%d rows)", res_path("exp3_shootout_raw.csv"), nrow(raw))

  # AUC per cell per statistic + paired bootstrap SE of delta-AUC vs T_chi2_C02
  auc_out <- list()
  for (cl in s1_cells) {
    sub <- raw[raw$alt == cl$alt & raw$rho == cl$rho & raw$N == cl$N, ]
    m1 <- as.matrix(sub[sub$hypothesis == "H1", stat_names])
    m0 <- as.matrix(sub[sub$hypothesis == "H0", stat_names])
    set.seed(BASE + 60000000L + cl$c)
    idx1 <- matrix(sample.int(nrow(m1), nrow(m1) * B_boot, replace = TRUE), ncol = B_boot)
    idx0 <- matrix(sample.int(nrow(m0), nrow(m0) * B_boot, replace = TRUE), ncol = B_boot)
    auc_chi2_b <- vapply(seq_len(B_boot), function(b)
      auc_of(m1[idx1[, b], "T_chi2_C02"], m0[idx0[, b], "T_chi2_C02"]), numeric(1))
    for (s in stat_names) {
      auc_s <- auc_of(m1[, s], m0[, s])
      if (s == "T_chi2_C02") {
        delta <- 0; se_delta <- 0
      } else {
        delta_b <- vapply(seq_len(B_boot), function(b)
          auc_of(m1[idx1[, b], s], m0[idx0[, b], s]), numeric(1)) - auc_chi2_b
        delta <- auc_s - auc_of(m1[, "T_chi2_C02"], m0[, "T_chi2_C02"])
        se_delta <- stats::sd(delta_b)
      }
      auc_out[[length(auc_out) + 1]] <- data.frame(
        alt = cl$alt, rho = cl$rho, N = cl$N, nu0 = paste(cl$nu0, collapse = "_"),
        statistic = s, R = R_auc, auc = auc_s,
        delta_auc_vs_chi2 = delta, se_delta_boot = se_delta
      )
    }
  }
  auc_df <- do.call(rbind, auc_out)
  auc_df <- gtc_add_region_metadata(auc_df)
  write.csv(auc_df, res_path("exp3_shootout_auc.csv"), row.names = FALSE)
  log_msg("Wrote %s (%d rows)", res_path("exp3_shootout_auc.csv"), nrow(auc_df))

  log_msg("--- Stage 1 AUC summary (alt_reference) ---")
  ref <- auc_df[auc_df$alt == "alt_reference", ]
  for (i in seq_len(nrow(ref))) {
    r <- ref[i, ]
    log_msg("  rho=%.1f N=%4d %-11s auc=%.3f delta=%+.3f (se %.3f)",
            r$rho, r$N, r$statistic, r$auc, r$delta_auc_vs_chi2, r$se_delta_boot)
  }
  invisible(auc_df)
}

# --- Gate G3-A: survivors from the Stage-1 AUC table -------------------------
gate_g3a_survivors <- function() {
  auc_df <- read.csv(res_path("exp3_shootout_auc.csv"), stringsAsFactors = FALSE)
  if (smoke) {
    log_msg("Gate G3-A skipped in smoke mode: all statistics advance")
    return(stat_names)
  }
  ref <- auc_df[auc_df$alt == "alt_reference", ]
  primary <- ref[ref$rho %in% c(0.5, 0.7) & ref$N %in% c(500L, 1000L), ]
  survivors <- c("T_chi2_C02")
  for (s in setdiff(stat_names, "T_chi2_C02")) {
    p <- primary[primary$statistic == s, ]
    win <- any(p$delta_auc_vs_chi2 > 2 * p$se_delta_boot)
    a <- ref[ref$statistic == s, ]
    no_regress <- all(a$delta_auc_vs_chi2 > -2 * a$se_delta_boot)
    log_msg("G3-A %-11s: win-primary=%s no-regression=%s -> %s",
            s, win, no_regress, if (win && no_regress) "ADVANCE" else "stop")
    if (win && no_regress) survivors <- c(survivors, s)
  }
  survivors
}

# =============================== Stage 2 =====================================
run_stage2 <- function() {
  survivors <- gate_g3a_survivors()
  log_msg("=== Stage 2: calibration + size grid for: %s ===", paste(survivors, collapse = ", "))
  if (identical(survivors, "T_chi2_C02")) {
    log_msg("G3-A: no candidate advanced; aggregation is not the binding constraint. Stopping after baseline cross-check.")
  }
  mahal_by_N <- setNames(lapply(N_values, get_mahal), as.character(N_values))

  # --- pivotal calibration, full null sample persisted -----------------------
  null_ref_rows <- list()
  thresholds <- list()  # [[N]][[stat]][alpha label]
  for (N in N_values) {
    kN <- kN_of[[as.character(N)]]
    mahal <- mahal_by_N[[as.character(N)]]
    t0 <- Sys.time()
    reps <- mclapply(seq_len(M_cal), function(m) {
      set.seed(BASE + 90000000L + kN * 100000L + m)
      U <- gen_null_t(N, canon_Sigma, canon_nu)
      one_dataset_stats(U, mahal)
    }, mc.cores = n_cores, mc.preschedule = FALSE)
    mat <- do.call(rbind, reps)
    stopifnot(all(is.finite(mat)))
    log_msg("Calibration N=%d: M=%d in %.1fs", N, M_cal, as.numeric(Sys.time() - t0, units = "secs"))

    thr <- list()
    for (s in stat_names) {
      thr[[s]] <- sapply(alphas, function(al) stats::quantile(mat[, s], probs = 1 - al, names = FALSE))
      names(thr[[s]]) <- paste0("alpha_", alphas)
      null_ref_rows[[length(null_ref_rows) + 1]] <- data.frame(
        N = N, statistic = s, draw = seq_len(M_cal), T = mat[, s])
    }
    thresholds[[as.character(N)]] <- thr

    # self-consistency: fresh canonical-null batch must reject at ~alpha
    chk <- mclapply(seq_len(R_check), function(r) {
      set.seed(BASE + 70000000L + kN * 100000L + r)
      U <- gen_null_t(N, canon_Sigma, canon_nu)
      one_dataset_stats(U, mahal)
    }, mc.cores = n_cores, mc.preschedule = FALSE)
    chk <- do.call(rbind, chk)
    for (s in survivors) {
      for (al in alphas) {
        rr <- mean(chk[, s] > thr[[s]][paste0("alpha_", al)])
        # binomial noise of the fresh batch + quantile noise of the M_cal reference
        tol <- 4 * sqrt(al * (1 - al) * (1 / R_check + 1 / M_cal))
        log_msg("  self-consistency N=%d %-11s alpha=%.2f: reject=%.3f (tol +/-%.3f)", N, s, al, rr, tol)
        stopifnot(abs(rr - al) <= tol)
      }
    }
  }
  null_ref <- do.call(rbind, null_ref_rows)
  null_ref <- gtc_add_region_metadata(null_ref)
  write.csv(null_ref, res_path("exp3_null_reference.csv"), row.names = FALSE)
  log_msg("Wrote %s (%d rows)", res_path("exp3_null_reference.csv"), nrow(null_ref))

  # cross-check vs Exp 1 thresholds for T_chi2_C02 (full mode only)
  if (!smoke) {
    exp1 <- read.csv(file.path(out_dir, "exp1_size_pivotal.csv"), stringsAsFactors = FALSE)
    for (N in N_values) {
      old <- unique(exp1$tau_alpha[exp1$N == N & exp1$statistic == "T_chi2_C02" & exp1$alpha == 0.05])
      new <- thresholds[[as.character(N)]][["T_chi2_C02"]]["alpha_0.05"]
      log_msg("Cross-check tau_0.05(T_chi2_C02) N=%d: exp1=%.2f exp3=%.2f", N, old, new)
    }
  }

  # --- full null grid ---------------------------------------------------------
  if (smoke) {
    df_names <- c("t_nu5", "gaussian")
    scale_names <- c("equicorr_0.70", "equicorr_0.90")
  } else {
    df_names <- names(df_settings)
    scale_names <- names(scale_designs)
  }
  cells <- expand.grid(N = N_values, df_name = df_names, scale_name = scale_names,
                       stringsAsFactors = FALSE)
  log_msg("Size grid: %d cells x R=%d", nrow(cells), R_size)
  t0 <- Sys.time()
  cell_results <- mclapply(seq_len(nrow(cells)), function(g) {
    cl <- cells[g, ]
    N <- cl$N; dfs <- df_settings[[cl$df_name]]; sd_ <- scale_designs[[cl$scale_name]]
    mahal <- mahal_by_N[[as.character(N)]]
    mat <- t(vapply(seq_len(R_size), function(r) {
      set.seed(BASE + 50000000L + g * 10000L + r)
      U <- gen_dataset(N, sd_$Sigma, dfs$family, dfs$nu)
      one_dataset_stats(U, mahal)
    }, numeric(length(stat_names))))
    thr <- thresholds[[as.character(N)]]
    out <- list()
    for (s in survivors) {
      for (al in alphas) {
        tau <- thr[[s]][paste0("alpha_", al)]
        out[[length(out) + 1]] <- data.frame(
          N = N, family = dfs$family, nu = ifelse(is.infinite(dfs$nu), NA_real_, dfs$nu),
          df_name = cl$df_name, scale_name = cl$scale_name, scale_type = sd_$type,
          rho_equicorr = sd_$rho_equicorr, statistic = s, distance = "C02",
          alpha = al, tau_alpha = unname(tau), R = R_size,
          reject_rate = mean(mat[, s] > tau)
        )
      }
    }
    do.call(rbind, out)
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  log_msg("Size grid done in %.1fs", as.numeric(Sys.time() - t0, units = "secs"))

  res <- do.call(rbind, cell_results)
  res <- gtc_add_region_metadata(res)
  stopifnot(all(res$reject_rate >= 0 & res$reject_rate <= 1), all(is.finite(res$tau_alpha)))
  write.csv(res, res_path("exp3_size_pivotal.csv"), row.names = FALSE)
  log_msg("Wrote %s (%d rows)", res_path("exp3_size_pivotal.csv"), nrow(res))

  # --- Gate G3-B: worst-case size and operating threshold per survivor -------
  log_msg("--- Gate G3-B: worst-case size ---")
  for (s in survivors) {
    for (al in alphas) {
      w <- max(res$reject_rate[res$statistic == s & res$alpha == al])
      log_msg("  %-11s nominal alpha=%.2f: worst-case size=%.3f -> %s",
              s, al, w, if (w <= 0.10) "PASS (<=0.10)" else "fail")
    }
  }
  invisible(res)
}

# =============================== Stage 3 =====================================
# Operating threshold per statistic: among nominal alphas whose ACHIEVED
# worst-case size over the full grid is <= 0.10, take the most liberal
# (smallest tau); Exp-1 precedent shows the nominal label cannot be trusted.
run_stage3 <- function() {
  raw <- read.csv(res_path("exp3_shootout_raw.csv"), stringsAsFactors = FALSE)
  size <- read.csv(res_path("exp3_size_pivotal.csv"), stringsAsFactors = FALSE)
  survivors <- unique(size$statistic)
  log_msg("=== Stage 3: power at operating thresholds for: %s ===", paste(survivors, collapse = ", "))

  out <- list()
  for (s in survivors) {
    ssub <- size[size$statistic == s, ]
    worst <- aggregate(reject_rate ~ alpha, data = ssub, FUN = max)
    ok <- worst$alpha[worst$reject_rate <= 0.10]
    if (length(ok) == 0) {
      log_msg("  %-11s: NO size-valid operating threshold (worst %.3f/%.3f) -- excluded from power",
              s, worst$reject_rate[worst$alpha == 0.05], worst$reject_rate[worst$alpha == 0.10])
      next
    }
    # per-N tau for each valid alpha; most liberal valid alpha = largest nominal
    al_op <- max(ok)
    log_msg("  %-11s: operating threshold = nominal alpha=%.2f (achieved worst-case %.3f)",
            s, al_op, worst$reject_rate[worst$alpha == al_op])
    for (cl in s1_cells) {
      sub <- raw[raw$alt == cl$alt & raw$rho == cl$rho & raw$N == cl$N, ]
      if (nrow(sub) == 0) next
      tau_rows <- unique(ssub[ssub$alpha == al_op & ssub$N == cl$N, "tau_alpha"])
      stopifnot(length(tau_rows) == 1)
      x1 <- sub[sub$hypothesis == "H1", s]
      x0 <- sub[sub$hypothesis == "H0", s]
      out[[length(out) + 1]] <- data.frame(
        alt = cl$alt, rho = cl$rho, N = cl$N, nu0 = paste(cl$nu0, collapse = "_"),
        statistic = s, distance = "C02", alpha_operating = al_op,
        tau_alpha = tau_rows, R = length(x1),
        power = mean(x1 > tau_rows), auc = auc_of(x1, x0)
      )
    }
  }
  res <- do.call(rbind, out)
  res <- gtc_add_region_metadata(res)
  write.csv(res, res_path("exp3_power.csv"), row.names = FALSE)
  log_msg("Wrote %s (%d rows)", res_path("exp3_power.csv"), nrow(res))

  # --- Gate G3-C: headline verdict -------------------------------------------
  hl <- res[res$alt == "alt_reference" & res$N == 500 & res$rho %in% c(0.5, 0.7), ]
  log_msg("--- Gate G3-C: beta at N=500, alt_reference, rho in {0.5, 0.7} (target >= 0.90) ---")
  for (i in seq_len(nrow(hl))) {
    r <- hl[i, ]
    log_msg("  %-11s rho=%.1f: power=%.3f %s", r$statistic, r$rho, r$power,
            if (r$power >= 0.90) "** TARGET MET **" else "")
  }
  best <- if (nrow(hl)) max(hl$power) else NA_real_
  verdict <- if (!is.finite(best)) "no data" else if (best >= 0.90) "MET" else if (best >= 0.80) "PARTIAL (0.80-0.90): tier-2 escalation" else "NOT MET (<0.80): (C02, T_chi2) stays frozen"
  log_msg("G3-C verdict: best beta at N=500 primary cells = %.3f -> %s", best, verdict)
  invisible(res)
}

for (st in stages) {
  if (st == "stage1") run_stage1()
  if (st == "stage2") run_stage2()
  if (st == "stage3") run_stage3()
}

close(log_con)
cat("DONE mode=", mode, "\n")
