# Feasibility smoke for the REPOSITIONED goal:
#   Use the cheap pairwise C02 asymmetry distance (NO bootstrap, NO MLE) as a
#   SCREENING / DIAGNOSTIC statistic to detect the PRESENCE of grouped-t
#   structure -- i.e. separate grouped-t copula (gtc) OUT from ordinary-t and
#   Gaussian copulas.
#
# This is a smoke (feasibility) run, not the final method. It only asks: do the
# detection-statistic distributions separate enough that F1>=90% with
# gtc-vs-t error <=10% is plausibly reachable? Metric reported as BINARY with
# gtc-vs-t and gtc-vs-Gaussian rates kept SEPARATE (per user decision).
#
# Reference design: d=9, equicorr rho=0.7, gtc nu0=(2,5,8,15) via
# S0=(1,1,2,2,3,3,4,4,4). Nulls: ordinary-t at nu in {5,8}, and Gaussian.

suppressPackageStartupMessages({
  library(nvmix)
})

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur)
    cur <- dirname(cur)
  cur
}
root <- find_root(getwd())
setwd(root)
source(file.path("scripts", "chapter4", "AR_Codex", "R", "ar_counts.R"))

# --- the real C02_V07_V04 pairwise distance, copied verbatim from
#     run_pilot_consensus_entropy.R (one call = one 9x9 distance, no bootstrap) ---
c02_v07_v04_distance_once <- function(U, q = 0.5, a = 0.5, epsilon = 1e-8) {
  d <- ncol(U)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho <- sin(pi * tau / 2)
  D <- matrix(0, d, d)
  ell <- se <- matrix(NA_real_, d, d)
  for (i in seq_len(d - 1L)) {
    for (j in (i + 1L):d) {
      reg <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
      cnt <- ar_codex_pair_counts(U[, i], U[, j], q = max(q, 0.6), region = reg)
      e <- ar_codex_safe_log_ratio(cnt["A"], cnt["B"], a = a)
      s <- ar_codex_safe_se(cnt["A"], cnt["B"], a = a)
      val <- max(0, abs(e) - s)
      ell[i, j] <- e; ell[j, i] <- -e
      se[i, j] <- se[j, i] <- s
      D[i, j] <- D[j, i] <- val
    }
  }
  diag(ell) <- diag(D) <- 0
  list(D = ar_codex_symmetrise_distance(D), ell = ell, se = se, tau = tau)
}

# --- detection statistics from ONE distance object (all cheap) ---
detection_stats <- function(U) {
  obj <- c02_v07_v04_distance_once(U)
  ut <- upper.tri(obj$D)
  Dv <- obj$D[ut]
  ellv <- abs(obj$ell[ut])
  tauv <- obj$tau[ut]
  z <- obj$ell[ut] / obj$se[ut]        # per-pair standardized log-ratio
  c(
    T_sum   = sum(Dv),                 # total significant asymmetry
    T_max   = max(Dv),                 # strongest asymmetric pair
    T_count = sum(Dv > 0),             # how many pairs cross the SE threshold
    T_ellsd = sd(ellv),                # dispersion of raw |log-ratio|
    T_ellmax = max(ellv),              # strongest raw asymmetry
    T_chi2  = sum(z^2),                # SE-weighted pooled test (chi-square-type)
    T_zmax  = max(abs(z)),             # strongest standardized pair
    T_zcount = sum(abs(z) > 2),        # # pairs with |z|>2
    B_tausd = sd(tauv)                 # BASELINE: correlation-only spread (exchangeability-style)
  )
}

# --- generators (reference design) ---
d <- 9
S0 <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)
nu0 <- c(2, 5, 8, 15)
Sigma <- matrix(0.7, d, d); diag(Sigma) <- 1
L <- chol(Sigma)

gen_gtc <- function(N) nvmix::rgStudentcopula(N, groupings = S0, df = nu0, scale = Sigma)
gen_t   <- function(N, nu) nvmix::rgStudentcopula(N, groupings = rep(1L, d), df = nu, scale = Sigma)
gen_gauss <- function(N) {
  Z <- matrix(rnorm(N * d), N, d) %*% L
  pnorm(Z)
}

# --- run grid ---
args <- commandArgs(trailingOnly = TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 100L
N_values <- c(200L, 500L, 1000L, 2000L)
generators <- list(
  gtc      = function(N) gen_gtc(N),
  t_nu5    = function(N) gen_t(N, 5),
  t_nu8    = function(N) gen_t(N, 8),
  gaussian = function(N) gen_gauss(N)
)

set.seed(20260704)
rows <- list()
t0 <- Sys.time()
for (N in N_values) {
  for (gname in names(generators)) {
    for (r in seq_len(R)) {
      U <- generators[[gname]](N)
      st <- detection_stats(U)
      rows[[length(rows) + 1]] <- data.frame(
        N = N, generator = gname, rep = r, t(st), check.names = FALSE
      )
    }
    cat(sprintf("done N=%d %-9s R=%d  elapsed=%.1fs\n",
                N, gname, R, as.numeric(Sys.time() - t0, units = "secs")))
  }
}
df <- do.call(rbind, rows)
df$region_definition <- AR_CODEX_C02_REGION_DEFINITION
write.csv(df, "scripts/chapter4/v4_GTCScreening/results/smoke_detection_raw.csv", row.names = FALSE)

# --- evaluate: separability of gtc vs each null, per statistic, per N ---
stat_cols <- c("T_sum", "T_max", "T_count", "T_ellsd", "T_ellmax", "B_tausd")

auc <- function(pos, neg) {
  # prob a random gtc value exceeds a random null value (Mann-Whitney)
  r <- rank(c(pos, neg))
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) /
    (length(pos) * length(neg))
}

cat("\n=== AUC (gtc as positive) by statistic, N, and null ===\n")
ev <- list()
for (N in N_values) {
  gtc_vals <- df[df$N == N & df$generator == "gtc", ]
  for (nullg in c("t_nu5", "t_nu8", "gaussian")) {
    null_vals <- df[df$N == N & df$generator == nullg, ]
    for (s in stat_cols) {
      a <- auc(gtc_vals[[s]], null_vals[[s]])
      ev[[length(ev) + 1]] <- data.frame(N = N, null = nullg, stat = s, AUC = round(a, 3))
    }
  }
}
ev <- do.call(rbind, ev)
write.csv(ev, "scripts/chapter4/v4_GTCScreening/results/smoke_detection_auc.csv", row.names = FALSE)
print(ev[order(ev$N, ev$null, -ev$AUC), ], row.names = FALSE)

cat("\n=== group means of each statistic (N=500) ===\n")
agg <- aggregate(. ~ generator, data = df[df$N == 500, c("generator", stat_cols)],
                 FUN = function(x) round(mean(x), 3))
print(agg, row.names = FALSE)

# --- achievable error rates at the ORACLE-balanced threshold (upper bound on
#     a real, threshold-must-be-learned method). gtc = positive.
#     "ordinary-t null" = pooled t_nu5 + t_nu8. Report Type I (call a null a
#     gtc) and Type II (miss a gtc) SEPARATELY for the t-null and Gaussian-null.
best_threshold <- function(pos, neg) {
  cand <- sort(unique(c(pos, neg)))
  mids <- (head(cand, -1) + tail(cand, -1)) / 2
  best <- NULL
  for (thr in mids) {
    typeII <- mean(pos < thr)   # miss a gtc (predict negative when positive)
    typeI  <- mean(neg >= thr)  # call a null a gtc (predict positive when negative)
    score <- max(typeI, typeII) # minimise the worse of the two errors
    if (is.null(best) || score < best$score)
      best <- list(thr = thr, typeI = typeI, typeII = typeII, score = score)
  }
  best
}

cat("\n=== achievable error rates at oracle-balanced threshold (gtc=positive) ===\n")
cat("    (Type I = null mislabeled gtc; Type II = gtc missed; target both <= 0.10)\n")
er <- list()
for (N in N_values) {
  pos <- df[df$N == N & df$generator == "gtc", ]
  t_null <- df[df$N == N & df$generator %in% c("t_nu5", "t_nu8"), ]
  g_null <- df[df$N == N & df$generator == "gaussian", ]
  for (s in stat_cols) {
    bt <- best_threshold(pos[[s]], t_null[[s]])
    bg <- best_threshold(pos[[s]], g_null[[s]])
    er[[length(er) + 1]] <- data.frame(
      N = N, stat = s,
      t_typeI = round(bt$typeI, 3), t_typeII = round(bt$typeII, 3),
      gauss_typeI = round(bg$typeI, 3), gauss_typeII = round(bg$typeII, 3)
    )
  }
}
er <- do.call(rbind, er)
write.csv(er, "scripts/chapter4/v4_GTCScreening/results/smoke_detection_error_rates.csv", row.names = FALSE)
# show only the strongest statistic per N (min of worst t-error) for readability
for (N in N_values) {
  sub <- er[er$N == N, ]
  sub$worst_t <- pmax(sub$t_typeI, sub$t_typeII)
  sub <- sub[order(sub$worst_t), ]
  cat(sprintf("\n-- N=%d (best statistic first; worst gtc-vs-t error in last col) --\n", N))
  print(sub[, c("stat", "t_typeI", "t_typeII", "gauss_typeI", "gauss_typeII", "worst_t")], row.names = FALSE)
}
