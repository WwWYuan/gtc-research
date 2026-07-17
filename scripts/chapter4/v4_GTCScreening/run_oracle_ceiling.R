#!/usr/bin/env Rscript
# Oracle-ceiling experiment runner (oracle_ceiling_contract.md).
#
# Usage:
#   Rscript scripts/chapter4/v4_GTCScreening/run_oracle_ceiling.R smoke
#   Rscript scripts/chapter4/v4_GTCScreening/run_oracle_ceiling.R o0
#   Rscript scripts/chapter4/v4_GTCScreening/run_oracle_ceiling.R o1
#   Rscript scripts/chapter4/v4_GTCScreening/run_oracle_ceiling.R o2
#   Rscript scripts/chapter4/v4_GTCScreening/run_oracle_ceiling.R full
#
# `smoke` is deliberately tiny and writes *_smoke.csv files.  `o1` runs the
# 12-cell O2-tau/O3 sentinel panel; `o2` additionally evaluates the four
# predeclared KL-scale anchors.  `full` is o1 + o2.  No fitted GLRT is run here:
# it remains gated by the reviewed O2-tau versus C02 result.

suppressPackageStartupMessages({
  library(nvmix)
  library(Matrix)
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
mode <- if (length(args)) args[[1]] else "smoke"
stopifnot(mode %in% c("smoke", "o0", "o1", "o2", "full"))

smoke <- identical(mode, "smoke")
run_o2kl <- mode %in% c("smoke", "o0", "o2", "full")
out_dir <- file.path("scripts", "chapter4", "v4_GTCScreening", "results")
log_dir <- file.path(out_dir, "logs")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(log_dir, sprintf("oracle_ceiling_%s.log", mode)), open = "wt")
on.exit(close(log_con), add = TRUE)
log_msg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  cat(msg, "\n", file = log_con)
  flush(log_con)
}
res_path <- function(name) {
  if (smoke) name <- sub("\\.csv$", "_smoke.csv", name)
  if (identical(mode, "o0")) name <- sub("\\.csv$", "_o0.csv", name)
  file.path(out_dir, name)
}

# All seeds are derived from one fixed base and a non-overlapping stage/cell/rep
# index.  The output stores the actual seed so a scalar score can be regenerated.
BASE <- 20260712L
d <- 6L
S0 <- c(1L, 1L, 1L, 2L, 2L, 2L)
q_values <- c(0.60, 0.75, 0.80, 0.95)
alphas <- c(0.05, 0.10)
# Tighter than nvmix's default relative tolerance so O0 can compare RQMC noise
# against the neighbouring pseudo-true KL grid point.
density_control <- list(method = "sobol", dnvmix.reltol = 0.001, dnvmix.doAdapt = TRUE)

if (smoke) {
  # Implementation check only; this is not the contract's O0 numerical gate.
  L_KL <- 60L; M0 <- 4L; R0 <- 4L; R1 <- 4L; N_smoke <- 40L
} else if (mode == "o0") {
  # O0 uses the specified N but only checks signs/finite values, not power.
  L_KL <- 1000L; M0 <- 12L; R0 <- 12L; R1 <- 12L; N_smoke <- 500L
} else {
  L_KL <- 50000L; M0 <- 3000L; R0 <- 1000L; R1 <- 1000L; N_smoke <- NA_integer_
}

make_equicorr <- function(rho) {
  Sigma <- matrix(rho, d, d)
  diag(Sigma) <- 1
  Sigma
}
is_anchor <- function(nu1, nu2, rho) {
  (nu1 == 2 && nu2 == 8 || nu1 == 8 && nu2 == 15) && rho %in% c(0.3, 0.7)
}
make_cells <- function() {
  if (smoke || mode == "o0") return(list(list(nu1 = 2, nu2 = 8, rho = 0.7, N = N_smoke)))
  ans <- list()
  for (dfs in list(c(2, 8), c(5, 8), c(8, 15))) {
    for (rho in c(0.3, 0.7)) for (N in c(500L, 1000L)) {
      ans[[length(ans) + 1L]] <- list(nu1 = dfs[[1]], nu2 = dfs[[2]], rho = rho, N = N)
    }
  }
  ans
}
cells <- make_cells()

seed_of <- function(cell_id, stream, rep = 0L) {
  # largest full-run value is below R's integer maximum.
  as.integer(BASE + cell_id * 100000000L + stream * 100000L + rep)
}
gen_gtc <- function(N, Sigma, nu1, nu2) {
  nvmix::rgStudentcopula(N, groupings = S0, df = c(nu1, nu2), scale = Sigma)
}
gen_t <- function(N, Sigma, nu) {
  nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu, scale = Sigma)
}
log_dens <- function(U, grouping, df, Sigma, seed) {
  set.seed(seed)
  out <- nvmix::dgStudentcopula(U, groupings = grouping, df = df, scale = Sigma,
                                control = density_control, verbose = FALSE, log = TRUE)
  if (any(!is.finite(out))) stop("Non-finite copula log density.", call. = FALSE)
  out
}
nearest_corr <- function(x) {
  x <- (x + t(x)) / 2
  diag(x) <- 1
  as.matrix(Matrix::nearPD(x, corr = TRUE, keepDiag = TRUE)$mat)
}
tau_scale <- function(U) {
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  nearest_corr(sin(pi * tau / 2))
}
ci_exact <- function(k, n) {
  x <- stats::binom.test(k, n)$conf.int
  c(lwr = unname(x[[1]]), upr = unname(x[[2]]))
}
auc_of <- function(x1, x0) {
  r <- rank(c(x1, x0))
  n1 <- length(x1); n0 <- length(x0)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# The declared O3 object is a composite likelihood: pair counts share rows, so
# this score is calibrated empirically rather than treated as a joint LR.
count_probabilities <- function(U, q) {
  pairs <- utils::combn(d, 2)
  out <- matrix(NA_real_, ncol(pairs), 3,
                dimnames = list(NULL, c("pA", "pB", "pC")))
  for (k in seq_len(ncol(pairs))) {
    ab <- folded_pair_counts(U[, pairs[1, k]], U[, pairs[2, k]], q = q)
    # Jeffreys half-cell smoothing makes the finite-MC probability table usable
    # at q=.95; at contract L_KL=50,000 its effect is negligible and avoids an
    # artificial -Inf pseudo-LR when a genuinely rare cell is unobserved.
    out[k, ] <- (c(ab[["A"]], ab[["B"]], nrow(U) - sum(ab)) + 0.5) / (nrow(U) + 1.5)
  }
  out
}
dataset_count_scores <- function(U, count_p1, count_p0) {
  pairs <- utils::combn(d, 2)
  ans <- numeric(length(q_values)); sparse <- numeric(length(q_values))
  names(ans) <- names(sparse) <- format(q_values, nsmall = 2)
  for (qi in seq_along(q_values)) {
    q <- q_values[[qi]]
    counts <- matrix(0, ncol(pairs), 3)
    for (k in seq_len(ncol(pairs))) {
      ab <- folded_pair_counts(U[, pairs[1, k]], U[, pairs[2, k]], q = q)
      counts[k, ] <- c(ab[["A"]], ab[["B"]], nrow(U) - sum(ab))
    }
    ans[[qi]] <- sum(counts * log(count_p1[[qi]] / count_p0[[qi]]))
    sparse[[qi]] <- mean(apply(counts[, 1:2, drop = FALSE], 1, min) < 5)
  }
  list(score = ans, sparse = sparse)
}
c02_scores <- function(U) {
  pw <- gtc_pairwise(U, q = 0.6, a = 0.5)
  pairs <- utils::combn(d, 2)
  between <- S0[pairs[1, ]] != S0[pairs[2, ]]
  stopifnot(sum(between) == 9L)
  list(T_chi2_C02 = sum(pw$z^2), T_between_C02 = sum(pw$z[between]^2),
       sparse = mean(vapply(seq_len(ncol(pairs)), function(k) {
         ab <- folded_pair_counts(U[, pairs[1, k]], U[, pairs[2, k]], q = 0.6)
         min(ab) < 5
       }, logical(1))))
}

one_dim_pseudotrue <- function(U, gtc_grouping, gtc_df, gtc_sigma, null_sigma,
                                cell_id, label) {
  t0 <- Sys.time()
  lg <- log_dens(U, gtc_grouping, gtc_df, gtc_sigma, seed_of(cell_id, 10L))
  reproducibility_error <- max(abs(lg - log_dens(U, gtc_grouping, gtc_df, gtc_sigma, seed_of(cell_id, 10L))))
  if (reproducibility_error > 1e-12) stop("Pinned density seed was not reproducible.", call. = FALSE)
  objective <- function(log_nu) {
    nu <- exp(log_nu)
    lt <- log_dens(U, rep(1L, d), nu, null_sigma, seed_of(cell_id, 11L))
    mean(lg - lt)
  }
  fit <- stats::optimize(objective, interval = log(c(1.5, 15)), tol = 0.002)
  extended <- FALSE
  if (exp(fit$minimum) >= 14.9) {
    fit <- stats::optimize(objective, interval = log(c(1.5, 60)), tol = 0.002)
    extended <- TRUE
  }
  nu_hat <- exp(fit$minimum)
  # Fixed 25% log-scale neighbour: a meaningful local grid spacing for the
  # contract's numerical-QC comparison, rather than optimizer-scale jitter.
  delta <- log(1.25)
  neighbours <- vapply(c(-delta, delta), function(z) objective(log(nu_hat) + z), numeric(1))
  gap <- min(abs(neighbours - fit$objective))
  # Changing the seed probes RQMC variation only; the data stay fixed.
  lg_b <- log_dens(U, gtc_grouping, gtc_df, gtc_sigma, seed_of(cell_id, 12L))
  lt_a <- log_dens(U, rep(1L, d), nu_hat, null_sigma, seed_of(cell_id, 11L))
  lt_b <- log_dens(U, rep(1L, d), nu_hat, null_sigma, seed_of(cell_id, 13L))
  noise <- mean(abs((lg - lt_a) - (lg_b - lt_b)))
  list(nu = nu_hat, kl = fit$objective, runtime = as.numeric(Sys.time() - t0, units = "secs"),
       noise = noise, gap = gap, extended = extended, reproducibility_error = reproducibility_error, label = label)
}

kl_scale_pseudotrue <- function(U, Sigma_true, nu1, nu2, cell_id) {
  t0 <- Sys.time()
  lg <- log_dens(U, S0, c(nu1, nu2), Sigma_true, seed_of(cell_id, 20L))
  reproducibility_error <- max(abs(lg - log_dens(U, S0, c(nu1, nu2), Sigma_true, seed_of(cell_id, 20L))))
  if (reproducibility_error > 1e-12) stop("Pinned density seed was not reproducible.", call. = FALSE)
  objective <- function(par) {
    rho <- par[[1]]; nu <- exp(par[[2]])
    lt <- log_dens(U, rep(1L, d), nu, make_equicorr(rho), seed_of(cell_id, 21L))
    mean(lg - lt)
  }
  # d=6 equicorrelation is PD for rho > -0.2.  This is intentionally not a
  # free 15-parameter correlation optimization.
  fit <- stats::optim(c(0.5, log(6)), objective, method = "L-BFGS-B",
                      lower = c(-0.19, log(1.5)), upper = c(0.99, log(60)),
                      control = list(factr = 1e7))
  if (fit$convergence != 0 || !is.finite(fit$value)) stop("O2-KL optimization failed.", call. = FALSE)
  rho_hat <- fit$par[[1]]; nu_hat <- exp(fit$par[[2]])
  delta <- log(1.25)
  gap <- min(abs(c(objective(c(rho_hat, log(nu_hat) - delta)),
                   objective(c(rho_hat, log(nu_hat) + delta))) - fit$value))
  lg_b <- log_dens(U, S0, c(nu1, nu2), Sigma_true, seed_of(cell_id, 22L))
  lt_a <- log_dens(U, rep(1L, d), nu_hat, make_equicorr(rho_hat), seed_of(cell_id, 21L))
  lt_b <- log_dens(U, rep(1L, d), nu_hat, make_equicorr(rho_hat), seed_of(cell_id, 23L))
  list(nu = nu_hat, rho = rho_hat, kl = fit$value,
       runtime = as.numeric(Sys.time() - t0, units = "secs"),
       noise = mean(abs((lg - lt_a) - (lg_b - lt_b))), gap = gap,
       extended = FALSE, reproducibility_error = reproducibility_error)
}

raw_row <- function(cell, hypothesis, replicate, seed, statistic, q, score, sparse, runtime) {
  data.frame(nu1 = cell$nu1, nu2 = cell$nu2, rho = cell$rho, N = cell$N,
             hypothesis = hypothesis, replicate = replicate, seed = seed,
             statistic = statistic, q = q, score = score, sparse_bin_rate = sparse,
             threshold_version = "independent_null_q95_M0", reject = NA,
             runtime_sec = runtime, software = paste0("R-", getRversion()),
             nvmix_version = as.character(utils::packageVersion("nvmix")),
             stringsAsFactors = FALSE)
}
append_scores <- function(rows, cell, hypothesis, replicate, seed, U, scores) {
  # `scores` has named scalar O1/O2 entries; O3/C02 are appended below.
  t0 <- Sys.time()
  c02 <- c02_scores(U)
  rows[[length(rows) + 1L]] <- raw_row(cell, hypothesis, replicate, seed, "T_chi2_C02", 0.60,
                                        c02[["T_chi2_C02"]], c02$sparse,
                                        as.numeric(Sys.time() - t0, units = "secs"))
  rows[[length(rows) + 1L]] <- raw_row(cell, hypothesis, replicate, seed, "T_between_C02", 0.60,
                                        c02[["T_between_C02"]], c02$sparse, 0)
  for (s in names(scores$likelihood)) {
    rows[[length(rows) + 1L]] <- raw_row(cell, hypothesis, replicate, seed, s, NA_real_,
                                          scores$likelihood[[s]], NA_real_, scores$runtime[[s]])
  }
  for (qi in seq_along(q_values)) {
    q_name <- format(q_values[[qi]], nsmall = 2)
    rows[[length(rows) + 1L]] <- raw_row(cell, hypothesis, replicate, seed, "O3_count_pseudo_lr",
                                          q_values[[qi]], scores$o3$score[[q_name]],
                                          scores$o3$sparse[[q_name]], 0)
  }
  rows
}

summarise_stat <- function(raw, cell, statistic, q, o3_role, threshold_stable,
                           calibration_hypothesis, validation_hypothesis) {
  x <- raw[raw$statistic == statistic & (is.na(raw$q) & is.na(q) | !is.na(raw$q) & raw$q == q), ]
  cal <- x$score[x$hypothesis == calibration_hypothesis]
  val <- x$score[x$hypothesis == validation_hypothesis]
  alt <- x$score[x$hypothesis == "H1"]
  out <- list()
  for (alpha in alphas) {
    threshold <- unname(stats::quantile(cal, 1 - alpha, names = FALSE, type = 8))
    size_k <- sum(val > threshold); power_k <- sum(alt > threshold)
    size_ci <- ci_exact(size_k, length(val)); power_ci <- ci_exact(power_k, length(alt))
    out[[length(out) + 1L]] <- data.frame(
      statistic = statistic, q = q, o3_role = o3_role,
      sparse_bin_rate = mean(x$sparse_bin_rate[x$hypothesis == validation_hypothesis], na.rm = TRUE),
      threshold_stable = threshold_stable, nu1 = cell$nu1, nu2 = cell$nu2, rho = cell$rho, N = cell$N,
      alpha = alpha, threshold = threshold, size = size_k / length(val),
      size_lwr = size_ci[["lwr"]], size_upr = size_ci[["upr"]],
      power = power_k / length(alt), power_lwr = power_ci[["lwr"]], power_upr = power_ci[["upr"]],
      auc = auc_of(alt, cal), runtime_sec = sum(x$runtime_sec), stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

all_raw <- list(); all_ceiling <- list(); all_params <- list(); all_qc <- list(); all_scale <- list(); all_qc_detail <- list()
pseudo_cache <- list()
log_msg("=== Oracle ceiling: mode=%s, cells=%d, L_KL=%d, M0/R0/R1=%d/%d/%d ===",
        mode, length(cells), L_KL, M0, R0, R1)

for (cell_id in seq_along(cells)) {
  cell <- cells[[cell_id]]
  cell_t0 <- Sys.time()
  log_msg("[%d/%d] nu=(%g,%g), rho=%.2f, N=%d: pseudo-true parameters", cell_id, length(cells),
          cell$nu1, cell$nu2, cell$rho, cell$N)
  Sigma_true <- make_equicorr(cell$rho)
  pseudo_key <- paste(cell$nu1, cell$nu2, cell$rho, sep = "_")
  if (is.null(pseudo_cache[[pseudo_key]])) {
    set.seed(seed_of(cell_id, 1L)); U_kl <- gen_gtc(L_KL, Sigma_true, cell$nu1, cell$nu2)
    Sigma_tau <- tau_scale(U_kl)
    o1 <- one_dim_pseudotrue(U_kl, S0, c(cell$nu1, cell$nu2), Sigma_true, Sigma_true, cell_id, "O1_fixed")
    o2 <- one_dim_pseudotrue(U_kl, S0, c(cell$nu1, cell$nu2), Sigma_tau, Sigma_tau, cell_id, "O2_tau")
    o2kl <- if (run_o2kl && is_anchor(cell$nu1, cell$nu2, cell$rho)) {
      kl_scale_pseudotrue(U_kl, Sigma_true, cell$nu1, cell$nu2, cell_id)
    } else NULL
    qc_pass <- o1$noise < 0.1 * o1$gap && o2$noise < 0.1 * o2$gap &&
      (is.null(o2kl) || o2kl$noise < 0.1 * o2kl$gap)
    log_msg("  numerical QC: O1 noise/gap=%.3g/%.3g; O2-tau=%.3g/%.3g%s",
            o1$noise, o1$gap, o2$noise, o2$gap,
            if (is.null(o2kl)) "" else sprintf("; O2-KL=%.3g/%.3g", o2kl$noise, o2kl$gap))
    if (!qc_pass && !smoke) {
      stop("O0 numerical gate failed: density noise is not below 10% of the neighbour KL gap.", call. = FALSE)
    }
    if (!qc_pass && smoke) log_msg("  smoke note: numerical QC is not interpretable at L_KL=%d; O0/full enforces the gate.", L_KL)
    log_msg("[%d/%d] estimating frozen O3 count probabilities", cell_id, length(cells))
    set.seed(seed_of(cell_id, 2L)); U_count_null <- gen_t(L_KL, Sigma_tau, o2$nu)
    pseudo_cache[[pseudo_key]] <- list(U_kl = U_kl, Sigma_tau = Sigma_tau, o1 = o1, o2 = o2, o2kl = o2kl,
                                       count_p1 = lapply(q_values, function(q) count_probabilities(U_kl, q)),
                                       count_p0 = lapply(q_values, function(q) count_probabilities(U_count_null, q)))
    for (z in list(o1, o2)) {
      all_params[[length(all_params) + 1L]] <- data.frame(comparison = z$label, nu1 = cell$nu1, nu2 = cell$nu2,
        rho = cell$rho, nu_hat = z$nu, kl = z$kl, runtime_sec = z$runtime)
      all_qc[[length(all_qc) + 1L]] <- data.frame(comparison = z$label, nu1 = cell$nu1, nu2 = cell$nu2,
        rho = cell$rho, density_noise = z$noise, kl_neighbour_gap = z$gap)
      all_qc_detail[[length(all_qc_detail) + 1L]] <- data.frame(comparison = z$label, nu1 = cell$nu1, nu2 = cell$nu2,
        rho = cell$rho, upper_bound_extended = z$extended, reproducibility_error = z$reproducibility_error,
        density_noise = z$noise, kl_neighbour_gap = z$gap)
    }
    if (!is.null(o2kl)) {
      all_params[[length(all_params) + 1L]] <- data.frame(comparison = "O2_KL", nu1 = cell$nu1, nu2 = cell$nu2,
        rho = cell$rho, nu_hat = o2kl$nu, kl = o2kl$kl, runtime_sec = o2kl$runtime)
      all_qc[[length(all_qc) + 1L]] <- data.frame(comparison = "O2_KL", nu1 = cell$nu1, nu2 = cell$nu2,
        rho = cell$rho, density_noise = o2kl$noise, kl_neighbour_gap = o2kl$gap)
      all_qc_detail[[length(all_qc_detail) + 1L]] <- data.frame(comparison = "O2_KL", nu1 = cell$nu1, nu2 = cell$nu2,
        rho = cell$rho, upper_bound_extended = o2kl$extended, reproducibility_error = o2kl$reproducibility_error,
        density_noise = o2kl$noise, kl_neighbour_gap = o2kl$gap)
      all_scale[[length(all_scale) + 1L]] <- data.frame(comparison = "O2_KL", nu1 = cell$nu1, nu2 = cell$nu2,
        rho = cell$rho, parameter = "rho_hat", i = NA_integer_, j = NA_integer_, value = o2kl$rho)
    }
    tau_rows <- expand.grid(i = seq_len(d), j = seq_len(d))
    all_scale[[length(all_scale) + 1L]] <- data.frame(comparison = "O2_tau", nu1 = cell$nu1, nu2 = cell$nu2,
      rho = cell$rho, parameter = "Sigma_tau", i = tau_rows$i, j = tau_rows$j,
      value = as.vector(Sigma_tau))
  }
  cached <- pseudo_cache[[pseudo_key]]
  U_kl <- cached$U_kl; Sigma_tau <- cached$Sigma_tau; o1 <- cached$o1; o2 <- cached$o2; o2kl <- cached$o2kl
  count_p1 <- cached$count_p1; count_p0 <- cached$count_p0

  score_dataset <- function(U, need_o2kl = !is.null(o2kl)) {
    started <- Sys.time()
    likelihood <- c(
      O1_fixed = sum(log_dens(U, S0, c(cell$nu1, cell$nu2), Sigma_true, seed_of(cell_id, 30L)) -
                       log_dens(U, rep(1L, d), o1$nu, Sigma_true, seed_of(cell_id, 31L))),
      O2_tau = sum(log_dens(U, S0, c(cell$nu1, cell$nu2), Sigma_tau, seed_of(cell_id, 32L)) -
                   log_dens(U, rep(1L, d), o2$nu, Sigma_tau, seed_of(cell_id, 33L)))
    )
    runtime <- c(O1_fixed = 0, O2_tau = as.numeric(Sys.time() - started, units = "secs"))
    if (need_o2kl) {
      t_kl <- Sys.time()
      likelihood <- c(likelihood, O2_KL = sum(log_dens(U, S0, c(cell$nu1, cell$nu2), Sigma_true, seed_of(cell_id, 34L)) -
                                             log_dens(U, rep(1L, d), o2kl$nu, make_equicorr(o2kl$rho), seed_of(cell_id, 35L))))
      runtime <- c(runtime, O2_KL = as.numeric(Sys.time() - t_kl, units = "secs"))
    }
    list(likelihood = likelihood, runtime = runtime,
         o3 = dataset_count_scores(U, count_p1, count_p0))
  }
  run_batch <- function(hypothesis, R, stream, generator) {
    log_msg("[%d/%d] %s: %d datasets", cell_id, length(cells), hypothesis, R)
    for (r in seq_len(R)) {
      seed <- seed_of(cell_id, stream, r); set.seed(seed)
      U <- generator()
      scores <- score_dataset(U)
      all_raw <<- append_scores(all_raw, cell, hypothesis, r, seed, U, scores)
      if (r == 1L || r == R || r %% max(1L, floor(R / 10L)) == 0L) {
        log_msg("  %s %d/%d", hypothesis, r, R)
      }
    }
  }
  # Each statistic's null must follow its own declared approximation.  O2-tau,
  # O3, and C02 share the tau-null data; O1 and O2-KL scores are evaluated on
  # the same data only for a compact raw-score file, but their thresholds use
  # their own dedicated null batches below.
  run_batch("H0_tau_calibration", M0, 40L, function() gen_t(cell$N, Sigma_tau, o2$nu))
  run_batch("H0_tau_validation", R0, 50L, function() gen_t(cell$N, Sigma_tau, o2$nu))
  run_batch("H0_O1_calibration", M0, 70L, function() gen_t(cell$N, Sigma_true, o1$nu))
  run_batch("H0_O1_validation", R0, 80L, function() gen_t(cell$N, Sigma_true, o1$nu))
  if (!is.null(o2kl)) {
    Sigma_kl <- make_equicorr(o2kl$rho)
    run_batch("H0_O2_KL_calibration", M0, 90L, function() gen_t(cell$N, Sigma_kl, o2kl$nu))
    run_batch("H0_O2_KL_validation", R0, 91L, function() gen_t(cell$N, Sigma_kl, o2kl$nu))
  }
  run_batch("H1", R1, 60L, function() gen_gtc(cell$N, Sigma_true, cell$nu1, cell$nu2))

  cell_raw <- do.call(rbind, all_raw[vapply(all_raw, function(z) z$nu1 == cell$nu1 && z$nu2 == cell$nu2 && z$rho == cell$rho && z$N == cell$N, logical(1))])
  if (any(!is.finite(cell_raw$score))) stop("Non-finite scalar score.", call. = FALSE)
  if (mode == "o0") {
    for (stat in c("O1_fixed", "O2_tau", "O2_KL")) {
      if (stat == "O2_KL" && is.null(o2kl)) next
      prefix <- if (stat == "O1_fixed") "H0_O1" else if (stat == "O2_KL") "H0_O2_KL" else "H0_tau"
      null_mean <- mean(cell_raw$score[cell_raw$statistic == stat & cell_raw$hypothesis == paste0(prefix, "_validation")])
      alt_mean <- mean(cell_raw$score[cell_raw$statistic == stat & cell_raw$hypothesis == "H1"])
      if (null_mean >= 0 || alt_mean <= 0) stop(sprintf("O0 sign gate failed for %s (null=%.4g, alt=%.4g).", stat, null_mean, alt_mean), call. = FALSE)
    }
  }
  # q=.95 promotion is based on its independent O2-tau null validation and a
  # predeclared split-calibration threshold check (15% relative tolerance).
  for (stat in c("O1_fixed", "O2_tau", "O2_KL", "T_chi2_C02", "T_between_C02", "O3_count_pseudo_lr")) {
    if (stat == "O2_KL" && is.null(o2kl)) next
    qs <- if (stat == "O3_count_pseudo_lr") q_values else if (stat %in% c("T_chi2_C02", "T_between_C02")) 0.60 else NA_real_
    for (q in qs) {
      q_index <- is.na(cell_raw$q) & is.na(q) | !is.na(cell_raw$q) & cell_raw$q == q
      null_prefix <- if (stat == "O1_fixed") "H0_O1" else if (stat == "O2_KL") "H0_O2_KL" else "H0_tau"
      cal <- cell_raw$score[cell_raw$statistic == stat & q_index & cell_raw$hypothesis == paste0(null_prefix, "_calibration")]
      stable <- TRUE
      role <- NA_character_
      if (stat == "O3_count_pseudo_lr") {
        h <- floor(length(cal) / 2)
        t1 <- stats::quantile(cal[seq_len(h)], .95, names = FALSE, type = 8)
        t2 <- stats::quantile(cal[(h + 1):length(cal)], .95, names = FALSE, type = 8)
        stable <- is.finite(t1) && is.finite(t2) && abs(t1 - t2) / max(1, abs(mean(c(t1, t2)))) <= 0.15
        sparse <- mean(cell_raw$sparse_bin_rate[cell_raw$statistic == stat & q_index & cell_raw$hypothesis == "H0_tau_validation"])
        role <- if (q == .60) "frozen_primary" else if (q %in% c(.75, .80)) "formal_secondary" else if (stable && sparse < .10) "formal_secondary" else "diagnostic_extreme"
      }
      all_ceiling[[length(all_ceiling) + 1L]] <- summarise_stat(
        cell_raw, cell, stat, q, role, stable,
        paste0(null_prefix, "_calibration"), paste0(null_prefix, "_validation"))
    }
  }
  log_msg("[%d/%d] complete in %.1f sec", cell_id, length(cells), as.numeric(Sys.time() - cell_t0, units = "secs"))
}

raw <- do.call(rbind, all_raw)
raw <- gtc_add_region_metadata(raw)
ceilings <- do.call(rbind, all_ceiling)
params <- unique(do.call(rbind, all_params))
qc <- unique(do.call(rbind, all_qc))
qc_detail <- unique(do.call(rbind, all_qc_detail))
write.csv(params[, c("comparison", "nu1", "nu2", "rho", "nu_hat", "kl", "runtime_sec")],
          res_path("oracle_pseudotrue_parameters.csv"), row.names = FALSE)
write.csv(ceilings[, c("statistic", "q", "o3_role", "sparse_bin_rate", "threshold_stable", "nu1", "nu2", "rho", "N", "alpha", "threshold", "size", "size_lwr", "size_upr", "power", "power_lwr", "power_upr", "auc", "runtime_sec")],
          res_path("oracle_ceilings.csv"), row.names = FALSE)
write.csv(raw, res_path("oracle_raw_scores.csv"), row.names = FALSE)
write.csv(qc[, c("comparison", "nu1", "nu2", "rho", "density_noise", "kl_neighbour_gap")],
          res_path("oracle_numerical_qc.csv"), row.names = FALSE)
write.csv(qc_detail, res_path("oracle_numerical_qc_details.csv"), row.names = FALSE)
if (length(all_scale)) write.csv(unique(do.call(rbind, all_scale)), res_path("oracle_pseudotrue_scale_details.csv"), row.names = FALSE)

log_msg("Wrote %s", res_path("oracle_pseudotrue_parameters.csv"))
log_msg("Wrote %s", res_path("oracle_ceilings.csv"))
log_msg("Wrote %s", res_path("oracle_raw_scores.csv"))
log_msg("Wrote %s", res_path("oracle_numerical_qc.csv"))
log_msg("Wrote %s", res_path("oracle_numerical_qc_details.csv"))
if (identical(mode, "full")) {
  if (!requireNamespace("rmarkdown", quietly = TRUE)) stop("full mode needs the rmarkdown package to render the contract report.", call. = FALSE)
  report <- file.path("scripts", "chapter4", "v4_GTCScreening", "report", "oracle_ceiling_report.Rmd")
  log_msg("Rendering %s", report)
  rmarkdown::render(report, quiet = TRUE)
  log_msg("Rendered %s", sub("\\.Rmd$", ".html", report))
}
log_msg("DONE mode=%s", mode)
