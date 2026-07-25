# Unit tests for the Experiment-7 candidate statistics
# (experiment7_final_statistic_contract.md, gate E7-S0).
# Run: Rscript scripts/chapter4/v4_GTCScreening/tests/test_exp7_stats.R

find_root <- function(start) {
  cur <- normalizePath(start, mustWork = FALSE)
  while (!file.exists(file.path(cur, "THESIS_STATE.md")) && dirname(cur) != cur) cur <- dirname(cur)
  cur
}
root <- find_root(getwd())
setwd(root)
source(file.path("scripts", "chapter4", "v4_GTCScreening", "R", "gtc_screening_lib.R"))

fails <- 0L
check <- function(cond, label) {
  status <- if (isTRUE(cond)) "PASS" else "FAIL"
  if (!isTRUE(cond)) fails <<- fails + 1L
  cat(sprintf("[%s] %s\n", status, label))
}

set.seed(20260722)

## 1. pair bookkeeping ---------------------------------------------------------
pt <- gtc_pair_types(c(1, 1, 1, 2, 2, 2))
check(sum(pt$between) == 9 && sum(pt$type == "within_low") == 3 &&
        sum(pt$type == "within_high") == 3,
      "gtc_pair_types: 9 between / 3 within_low / 3 within_high for S0")

## 2. T_EC hand-computed micro-case -------------------------------------------
u <- c(0.10, 0.30, 0.70, 0.65)
v <- c(0.20, 0.35, 0.90, 0.62)
# q = 0.6: all four points lie in D_q; each squared transpose contrast is 0.0625
check(abs(gtc_T_EC_pair(u, v, q = 0.6) - 0.25) < 1e-12,
      "gtc_T_EC_pair: hand-computed micro-case equals 0.25")

## 3. T_EC reference (double loop) vs vectorized -------------------------------
n <- 200
x <- runif(n); y <- pmin(pmax(0.6 * x + 0.4 * runif(n), 0), 1)
ref_T_EC <- function(u, v, q) {
  lo <- 1 - q; tot <- 0
  for (r in seq_along(u)) {
    inreg <- (u[r] <= lo && v[r] <= lo) || (u[r] >= q && v[r] >= q)
    if (!inreg) next
    Cuv <- mean(u <= u[r] & v <= v[r])
    Cvu <- mean(u <= v[r] & v <= u[r])
    tot <- tot + (Cuv - Cvu)^2
  }
  tot
}
check(abs(gtc_T_EC_pair(x, y, 0.6) - ref_T_EC(x, y, 0.6)) < 1e-12,
      "gtc_T_EC_pair: vectorized equals double-loop reference")

## 4. exact zero on a swap-augmented (exactly exchangeable) sample -------------
xs <- c(x, y); ys <- c(y, x)
check(gtc_T_EC_pair(xs, ys, 0.6) < 1e-24,
      "gtc_T_EC_pair: exactly zero on swap-augmented sample")
check(gtc_T_lambda_pair(xs, ys, k = ceiling(0.2 * length(xs))) < 1e-24,
      "gtc_T_lambda_pair: exactly zero on swap-augmented sample")

## 5. T_lambda transpose invariance (Delta antisymmetry, squared) --------------
k <- ceiling(0.2 * n)
check(abs(gtc_T_lambda_pair(x, y, k) - gtc_T_lambda_pair(y, x, k)) < 1e-15,
      "gtc_T_lambda_pair: invariant under column swap (Delta^2 symmetric)")

## 6. CF orientation sign ------------------------------------------------------
theta <- rep(0.2, 4)
A <- c(30, 28, 31, 29); B <- c(20, 22, 19, 21)   # A-heavy: positive evidence
cf_pos <- gtc_cf_scores(A, B, theta)
cf_neg <- gtc_cf_scores(B, A, theta)
check(cf_pos[["CF_LINEAR"]] > 0 && abs(cf_pos[["CF_LINEAR"]] + cf_neg[["CF_LINEAR"]]) < 1e-12,
      "gtc_cf_scores: CF_LINEAR positive for A-heavy counts, antisymmetric under A/B swap")

## 7. CF consistency with run_crossfit_directional.R candidate_scores ----------
logit <- stats::qlogis; expit <- stats::plogis
conditional_params <- function(prob) {
  s <- prob[, 1L] + prob[, 2L]
  list(s = s, r = prob[, 1L] / s)
}
candidate_scores_ref <- function(A, B, target_p0, donor_p0, donor_p1) {
  target0 <- conditional_params(target_p0)
  donor0 <- conditional_params(donor_p0)
  donor1 <- conditional_params(donor_p1)
  theta_donor <- logit(donor1$r) - logit(donor0$r)
  M <- A + B
  residual <- A - M * target0$r
  r_cf <- expit(logit(target0$r) + theta_donor)
  c(CF_LINEAR = sum(theta_donor * residual),
    CF_LR = sum(A * log(r_cf / target0$r) + B * log((1 - r_cf) / (1 - target0$r))))
}
r1 <- c(0.55, 0.52, 0.50, 0.58)
s_tail <- rep(0.4, 4)
p_at <- function(r) cbind(s_tail * r, s_tail * (1 - r), 1 - s_tail)
ref <- candidate_scores_ref(A, B, target_p0 = p_at(rep(0.5, 4)),
                            donor_p0 = p_at(rep(0.5, 4)), donor_p1 = p_at(r1))
lib <- gtc_cf_scores(A, B, theta = logit(r1) - logit(0.5))
check(max(abs(ref - lib[names(ref)])) < 1e-10,
      "gtc_cf_scores: identical to crossfit candidate_scores at r0 = 1/2")

## 8. counts profile vs gtc_pairwise at q = 0.6 --------------------------------
set.seed(42)
U <- matrix(runif(6 * 300), 300, 6)
prof <- gtc_counts_profile(U, q_grid = c(0.6, 0.8))
pw <- gtc_pairwise(U, q = 0.6)
check(max(abs(prof[[1]]$z - pw$z)) < 1e-12 &&
        abs(prof[[1]]$T_chi2 - sum(pw$z^2)) < 1e-12,
      "gtc_counts_profile: q=0.6 slice reproduces gtc_pairwise z and T_chi2")

## 9. T_max monotonicity and single-q identity ---------------------------------
prof5 <- gtc_counts_profile(U, q_grid = c(0.60, 0.75, 0.80, 0.85, 0.90))
check(gtc_T_max(prof5) >= gtc_T_max(prof5, active = names(prof5)[1:2]) &&
        abs(gtc_T_max(prof5, active = names(prof5)[1]) - prof5[[1]]$T_chi2) < 1e-12,
      "gtc_T_max: monotone in active set; single-q equals that q's T_chi2")

## 10. T_EC between/allpair split ----------------------------------------------
tec <- gtc_T_EC(U, q = 0.6)
check(tec[["T_EC_allpair"]] >= tec[["T_EC_between"]] && all(is.finite(tec)),
      "gtc_T_EC: finite; allpair >= between")

cat(sprintf("\n%s\n", if (fails == 0L) "ALL TESTS PASSED" else sprintf("%d TEST(S) FAILED", fails)))
if (fails > 0L) quit(status = 1L)
