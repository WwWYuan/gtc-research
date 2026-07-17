# Pairwise asymmetry count helpers.

AR_CODEX_C02_REGION_DEFINITION <- "nwse_new_antidiagonal_v1"

ar_codex_nwse_new_pair_counts <- function(x, y, q = 0.6) {
  lo <- 1 - q
  A <- sum(x < lo & y > (1 - x)) + sum(x > q & y < (1 - x))
  B <- sum(x > q & y > (1 - x) & y < lo) +
    sum(x < lo & y > q & y < (1 - x))
  c(A = as.numeric(A), B = as.numeric(B))
}

ar_codex_pair_counts <- function(x, y, q = 0.5, region = "existing") {
  if (region == "existing") {
    A <- sum((q < x & x < y)) + sum((q > x & x > y))
    B <- sum((q < y & y < x)) + sum((q > y & y > x))
  } else if (region == "upper") {
    A <- sum(q < x & x < y)
    B <- sum(q < y & y < x)
  } else if (region == "lower") {
    lo <- 1 - q
    A <- sum(lo > x & x > y)
    B <- sum(lo > y & y > x)
  } else if (region == "folded") {
    up <- ar_codex_pair_counts(x, y, q, "upper")
    low <- ar_codex_pair_counts(x, y, q, "lower")
    A <- up["A"] + low["A"]
    B <- up["B"] + low["B"]
  } else if (region %in% c("nwse_new", "nwse")) {
    # "nwse" is retained as a compatibility alias for old callers. Both names
    # now mean the frozen anti-diagonal definition above; the rectangular
    # definition is legacy-only and must not be used for new computations.
    counts <- ar_codex_nwse_new_pair_counts(x, y, q)
    A <- counts["A"]
    B <- counts["B"]
  } else {
    stop("Unknown count region: ", region, call. = FALSE)
  }
  c(A = as.numeric(A), B = as.numeric(B))
}

ar_codex_count_matrices <- function(U, q = 0.5, region = "existing") {
  d <- ncol(U)
  A <- B <- matrix(0, d, d)
  for (i in seq_len(d - 1L)) {
    for (j in (i + 1L):d) {
      cnt <- ar_codex_pair_counts(U[, i], U[, j], q = q, region = region)
      A[i, j] <- cnt["A"]
      B[i, j] <- cnt["B"]
      A[j, i] <- cnt["B"]
      B[j, i] <- cnt["A"]
    }
  }
  diag(A) <- diag(B) <- NA_real_
  list(A = A, B = B)
}

ar_codex_safe_log_ratio <- function(A, B, a = 0.5) {
  log((A + a) / (B + a))
}

ar_codex_safe_se <- function(A, B, a = 0.5) {
  sqrt(1 / (A + a) + 1 / (B + a))
}

ar_codex_symmetrise_distance <- function(D) {
  D <- (D + t(D)) / 2
  D[!is.finite(D)] <- NA_real_
  finite <- D[is.finite(D)]
  replacement <- if (length(finite)) max(finite, na.rm = TRUE) else 0
  D[is.na(D)] <- replacement
  diag(D) <- 0
  D
}

ar_codex_counts_diagnostics <- function(count_objects) {
  A_vals <- unlist(lapply(count_objects, function(x) x$A[lower.tri(x$A)]), use.names = FALSE)
  B_vals <- unlist(lapply(count_objects, function(x) x$B[lower.tri(x$B)]), use.names = FALSE)
  list(
    zero_count = sum((A_vals + B_vals) == 0, na.rm = TRUE),
    nan_count = sum(!is.finite(c(A_vals, B_vals)))
  )
}
