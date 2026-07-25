# Shared library for the grouped-t screening test (Experiment 1).
# Implements: nwse_new / folded pairwise counts (formal_test_goal.md §2),
# C01_V07_V01 and C02_V07_V04 pairwise distances (§3), and the analytic
# aggregate statistics T_sum / T_chi2 (§5).

if (!exists("ar_codex_pair_counts", mode = "function")) {
  canonical_counts_path <- file.path(
    "scripts", "chapter4", "AR_Codex", "R", "ar_counts.R"
  )
  if (!file.exists(canonical_counts_path)) {
    stop("Canonical C02 count helper not found: ", canonical_counts_path, call. = FALSE)
  }
  source(canonical_counts_path)
}

GTC_C02_REGION_DEFINITION <- AR_CODEX_C02_REGION_DEFINITION

gtc_add_region_metadata <- function(x) {
  x$region_definition <- GTC_C02_REGION_DEFINITION
  x
}

nwse_new_pair_counts <- function(x, y, q = 0.6) {
  ar_codex_pair_counts(x, y, q = q, region = "nwse_new")
}

folded_pair_counts <- function(x, y, q = 0.6) {
  ar_codex_pair_counts(x, y, q = q, region = "folded")
}

gtc_pair_counts <- function(x, y, q = 0.6, region = c("folded", "nwse_new")) {
  region <- match.arg(region)
  if (region == "folded") folded_pair_counts(x, y, q) else nwse_new_pair_counts(x, y, q)
}

gtc_safe_log_ratio <- function(A, B, a = 0.5) log((A + a) / (B + a))
gtc_safe_se <- function(A, B, a = 0.5) sqrt(1 / (A + a) + 1 / (B + a))

# One pass over a d-column pseudo-observation matrix U: for every pair i<j,
# select region from the sign of the sample Kendall tau, compute counts,
# log-ratio, analytic SE, and both pairwise distances (C01, C02).
gtc_pairwise <- function(U, q = 0.6, a = 0.5, eps = 1e-8) {
  d <- ncol(U)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho <- sin(pi * tau / 2)
  pairs <- utils::combn(d, 2)
  np <- ncol(pairs)
  ell <- se <- D_c01 <- D_c02 <- rho_pair <- numeric(np)
  for (k in seq_len(np)) {
    i <- pairs[1, k]; j <- pairs[2, k]
    region <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
    cnt <- gtc_pair_counts(U[, i], U[, j], q = q, region = region)
    ell[k] <- gtc_safe_log_ratio(cnt["A"], cnt["B"], a = a)
    se[k]  <- gtc_safe_se(cnt["A"], cnt["B"], a = a)
    D_c01[k] <- abs(cnt["A"] - cnt["B"]) / max(cnt["A"] + cnt["B"], eps)
    D_c02[k] <- max(0, abs(ell[k]) - se[k])
    rho_pair[k] <- rho[i, j]
  }
  list(ell = ell, se = se, D_c01 = D_c01, D_c02 = D_c02, z = ell / se,
       rho = rho_pair, d = d, region_definition = GTC_C02_REGION_DEFINITION)
}

# T_chi2 is defined only for the C02 (log-ratio + analytic-SE) primitive: C01's
# bounded-ratio distance has no analytic SE, so there is no C01 chi-square
# analogue (see task.md decision log).
gtc_aggregate_stats <- function(pw) {
  c(
    T_sum_C01  = sum(pw$D_c01),
    T_sum_C02  = sum(pw$D_c02),
    T_chi2_C02 = sum(pw$z^2)
  )
}

# --- Experiment 3: alternative scalarizations of the per-pair scores -------
# All operate on the output of gtc_pairwise(); the C02 primitive (counts,
# log-ratio, analytic SE, q, a) is unchanged (experiment3_contract.md).

# Signed variable-level pooling. For pair k = (i, j) with i < j (combn order),
# z_k > 0 means A > B, i.e. variable j tends to be the MORE extreme of the two
# in the joint tail region, so z_k is evidence that j is tail-heavier.
# s_v accumulates, over the d-1 pairs containing v, the signed evidence that
# variable v is the tail-heavier one; under H0 (tail-exchangeable) all signs
# are noise and s_v stays null-like, while a genuinely heavy variable collects
# d-1 coherent contributions.
gtc_rowsum_scores <- function(z, d) {
  pairs <- utils::combn(d, 2)
  s <- numeric(d)
  for (k in seq_len(ncol(pairs))) {
    i <- pairs[1, k]; j <- pairs[2, k]
    s[j] <- s[j] + z[k]
    s[i] <- s[i] - z[k]
  }
  s
}

# Null moments of the pair-score vector z, estimated from an M x np matrix of
# z-draws simulated at the canonical H0 model (pivotal route). Used only by
# T_mahal; the moments are a fixed calibration input, never re-estimated from
# the data under test (np x np covariance at n = 200 would be unstable).
gtc_null_z_moments <- function(Z_null, ridge = 1e-6) {
  mu <- colMeans(Z_null)
  Sigma <- stats::cov(Z_null)
  Sigma_reg <- Sigma + ridge * mean(diag(Sigma)) * diag(ncol(Sigma))
  list(mu = mu, Sigma = Sigma, Sigma_inv = solve(Sigma_reg))
}

# Candidate aggregate statistics (experiment3_contract.md). `mahal` is the
# list returned by gtc_null_z_moments(); when NULL, T_mahal is omitted.
gtc_aggregate_stats_v2 <- function(pw, mahal = NULL) {
  z2 <- pw$z^2
  np <- length(z2)
  z2_sorted <- sort(z2, decreasing = TRUE)
  topk <- function(K) sum(z2_sorted[seq_len(min(K, np))])
  s <- gtc_rowsum_scores(pw$z, pw$d)
  out <- c(
    T_chi2_C02 = sum(z2),
    T_top1     = topk(1),
    T_top4     = topk(4),
    T_top8     = topk(8),
    T_top16    = topk(16),
    T_rowsum   = sum(s^2),
    T_wchi2    = sum(abs(pw$rho) * z2)
  )
  if (!is.null(mahal)) {
    zc <- pw$z - mahal$mu
    out <- c(out, T_mahal = drop(t(zc) %*% mahal$Sigma_inv %*% zc))
  }
  out
}

# --- T_zsum (bootstrap-studentized, formal_test_goal.md §5) ----------------
# Region per pair is fixed from the ORIGINAL sample's Kendall-tau sign (not
# re-selected per bootstrap draw) -- region is a nuisance choice, not the
# target parameter, and re-selecting it per resample would let boundary-case
# pairs flip region and destabilize the bootstrap SE.
folded_pair_counts_boot <- function(x, y, q, idx) {
  n <- length(x); B <- ncol(idx)
  xb <- matrix(x[idx], n, B); yb <- matrix(y[idx], n, B)
  lo <- 1 - q
  A <- colSums(q < xb & xb < yb) + colSums(lo > xb & xb > yb)
  Bc <- colSums(q < yb & yb < xb) + colSums(lo > yb & yb > xb)
  list(A = A, B = Bc)
}

nwse_new_pair_counts_boot <- function(x, y, q, idx) {
  n <- length(x); B <- ncol(idx)
  xb <- matrix(x[idx], n, B); yb <- matrix(y[idx], n, B)
  lo <- 1 - q
  A <- colSums(xb < lo & yb > (1 - xb)) + colSums(xb > q & yb < (1 - xb))
  Bc <- colSums(xb > q & yb > (1 - xb) & yb < lo) + colSums(xb < lo & yb > q & yb < (1 - xb))
  list(A = A, B = Bc)
}

# One pass over U producing the T_zsum aggregate. idx is an optional
# precomputed n x B bootstrap-index matrix (shared across all 36 pairs so it
# is drawn once per dataset, not once per pair).
gtc_T_zsum <- function(U, q = 0.6, a = 0.5, B = 200, idx = NULL) {
  n <- nrow(U); d <- ncol(U)
  if (is.null(idx)) idx <- matrix(sample.int(n, n * B, replace = TRUE), n, B)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho <- sin(pi * tau / 2)
  pairs <- utils::combn(d, 2)
  np <- ncol(pairs)
  z2 <- numeric(np)
  for (k in seq_len(np)) {
    i <- pairs[1, k]; j <- pairs[2, k]
    region <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
    cnt <- if (region == "folded") {
      folded_pair_counts_boot(U[, i], U[, j], q, idx)
    } else {
      nwse_new_pair_counts_boot(U[, i], U[, j], q, idx)
    }
    ell_b <- gtc_safe_log_ratio(cnt$A, cnt$B, a = a)  # length B, vectorized
    ellbar <- mean(ell_b)
    sboot <- stats::sd(ell_b)
    z2[k] <- if (sboot > 0) (ellbar / sboot)^2 else 0
  }
  sum(z2)
}

# --- Experiment 7: final-statistic shootout candidates ----------------------
# (experiment7_final_statistic_contract.md).  Additive only; nothing above
# this line may change.

# Pair bookkeeping for the balanced d=6 layout S0 = (1,1,1,2,2,2): combn order,
# a between/within mask, and the pair type used by the CF template library.
gtc_pair_types <- function(S0) {
  pairs <- utils::combn(length(S0), 2)
  g1 <- S0[pairs[1, ]]; g2 <- S0[pairs[2, ]]
  type <- ifelse(g1 != g2, "between",
                 ifelse(g1 == min(S0), "within_low", "within_high"))
  list(pairs = pairs, type = type, between = g1 != g2)
}

# Pairwise directional counts (rho-aware V07 regions, as in gtc_pairwise) for a
# vector of q depths in one pass.  Returns per-q lists of A/B count vectors and
# the per-q median tail count M (input to the sparse-count guard).
gtc_counts_profile <- function(U, q_grid, a = 0.5) {
  d <- ncol(U)
  tau <- suppressWarnings(stats::cor(U, method = "kendall"))
  rho <- sin(pi * tau / 2)
  pairs <- utils::combn(d, 2)
  np <- ncol(pairs)
  out <- setNames(vector("list", length(q_grid)), paste0("q", sub("^0\\.", "", sprintf("%.2f", q_grid))))
  for (qi in seq_along(q_grid)) {
    q <- q_grid[qi]
    A <- B <- numeric(np)
    for (k in seq_len(np)) {
      i <- pairs[1, k]; j <- pairs[2, k]
      region <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
      cnt <- gtc_pair_counts(U[, i], U[, j], q = q, region = region)
      A[k] <- cnt[["A"]]; B[k] <- cnt[["B"]]
    }
    z <- gtc_safe_log_ratio(A, B, a = a) / gtc_safe_se(A, B, a = a)
    out[[qi]] <- list(q = q, A = A, B = B, z = z,
                      T_chi2 = sum(z^2), median_M = stats::median(A + B))
  }
  out
}

# Cross-fitted directional scores at analytic null centering r0 = 1/2
# (exchangeable null; contract B0/`SPEC.md`).  theta is the per-pair donor
# template vector aligned with combn pair order.  Reproduces
# candidate_scores() of run_crossfit_directional.R when target r0 = donor
# r0 = 1/2 there.
gtc_cf_scores <- function(A, B, theta) {
  M <- A + B
  r_cf <- stats::plogis(theta)  # logit(1/2) + theta
  cf_lr_terms <- A * log(r_cf / 0.5) + B * log((1 - r_cf) / 0.5)
  c(CF_LINEAR = sum(theta * (A - M / 2)), CF_LR = sum(cf_lr_terms))
}

# Tail-weighted empirical-copula asymmetry (candidate 5).  For one pair with
# pseudo-observations (u, v): T = sum over sample points (u_r, v_r) inside
# D_q = [0, 1-q]^2  U  [q, 1]^2 of {C_hat(u_r, v_r) - C_hat(v_r, u_r)}^2,
# i.e. N * integral over D_q of the squared transpose contrast dC_hat.
gtc_T_EC_pair <- function(u, v, q = 0.6) {
  lo <- 1 - q
  in_reg <- (u <= lo & v <= lo) | (u >= q & v >= q)
  if (!any(in_reg)) return(0)
  ur <- u[in_reg]; vr <- v[in_reg]
  Cuv <- colMeans(outer(u, ur, "<=") & outer(v, vr, "<="))
  Cvu <- colMeans(outer(u, vr, "<=") & outer(v, ur, "<="))
  sum((Cuv - Cvu)^2)
}

gtc_T_EC <- function(U, q = 0.6, S0 = c(1, 1, 1, 2, 2, 2)) {
  pt <- gtc_pair_types(S0)
  vals <- vapply(seq_len(ncol(pt$pairs)), function(k) {
    gtc_T_EC_pair(U[, pt$pairs[1, k]], U[, pt$pairs[2, k]], q = q)
  }, numeric(1))
  c(T_EC_between = sum(vals[pt$between]), T_EC_allpair = sum(vals))
}

# Oriented empirical-tail-copula profile (candidate 6; Koike--Kato--Hofert
# Delta_Lambda).  Lambda_hat(x, y) = (n/k) C_hat(kx/n, ky/n); the b-grid uses
# only b > 1 because Delta(1/b) = -Delta(b) and Delta(1) = 0.
gtc_T_lambda_pair <- function(u, v, k, b_grid = c(1.5, 2, 3)) {
  n <- length(u)
  vals <- vapply(b_grid, function(b) {
    x1 <- k * b / n; y1 <- k / (b * n)
    l1 <- (n / k) * mean(u <= x1 & v <= y1)
    l2 <- (n / k) * mean(u <= y1 & v <= x1)
    (l1 - l2)^2
  }, numeric(1))
  sum(vals)
}

gtc_T_lambda <- function(U, k = ceiling(0.2 * nrow(U)), b_grid = c(1.5, 2, 3),
                         S0 = c(1, 1, 1, 2, 2, 2)) {
  pt <- gtc_pair_types(S0)
  vals <- vapply(seq_len(ncol(pt$pairs)), function(kk) {
    gtc_T_lambda_pair(U[, pt$pairs[1, kk]], U[, pt$pairs[2, kk]], k = k, b_grid = b_grid)
  }, numeric(1))
  sum(vals[pt$between])
}

# T_max over the active (guard-surviving) subset of a T_chi2(q) profile.
gtc_T_max <- function(profile, active = names(profile)) {
  max(vapply(profile[active], function(p) p$T_chi2, numeric(1)))
}
