# Shared library for the grouped-t screening test (Experiment 1).
# Implements: nwse_new / folded pairwise counts (formal_test_goal.md §2),
# C01_V07_V01 and C02_V07_V04 pairwise distances (§3), and the analytic
# aggregate statistics T_sum / T_chi2 (§5).

# Vendored snapshot of the canonical AR_Codex count definition. Keep this
# standalone for Azure bundles and verify it with test_c02_region_definition.R.
GTC_C02_REGION_DEFINITION <- "nwse_new_antidiagonal_v1"

gtc_add_region_metadata <- function(x) {
  x$region_definition <- GTC_C02_REGION_DEFINITION
  x
}

nwse_new_pair_counts <- function(x, y, q = 0.6) {
  lo <- 1 - q
  A <- sum(x < lo & y > (1 - x)) + sum(x > q & y < (1 - x))
  B <- sum(x > q & y > (1 - x) & y < lo) + sum(x < lo & y > q & y < (1 - x))
  c(A = as.numeric(A), B = as.numeric(B))
}

folded_pair_counts <- function(x, y, q = 0.6) {
  lo <- 1 - q
  A_up <- sum(q < x & x < y)
  B_up <- sum(q < y & y < x)
  A_lo <- sum(lo > x & x > y)
  B_lo <- sum(lo > y & y > x)
  c(A = as.numeric(A_up + A_lo), B = as.numeric(B_up + B_lo))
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
