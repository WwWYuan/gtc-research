# Asymmetry-ratio transform helpers.

ar_codex_distance_from_counts <- function(A, B, variant_id, a = 0.5, c_adjust = 1, epsilon = 1e-8) {
  if (variant_id == "V01") {
    D <- abs(A - B) / pmax(A + B, epsilon)
  } else if (variant_id == "V02") {
    zeta <- (A + a) / (B + a)
    D <- abs(zeta - 1)
  } else if (variant_id == "V03") {
    D <- abs(ar_codex_safe_log_ratio(A, B, a = a))
  } else if (variant_id == "V04") {
    ell <- ar_codex_safe_log_ratio(A, B, a = a)
    se <- ar_codex_safe_se(A, B, a = a)
    D <- pmax(0, abs(ell) - c_adjust * se)
  } else if (variant_id == "V09") {
    ell <- ar_codex_safe_log_ratio(A, B, a = a)
    se <- ar_codex_safe_se(A, B, a = a)
    Z <- ell / se
    D <- 1 - exp(-(Z^2))
  } else {
    stop("Unsupported direct count transform: ", variant_id, call. = FALSE)
  }
  dim(D) <- dim(A)
  ar_codex_symmetrise_distance(D)
}

ar_codex_weighted_profile_distance <- function(profile_values, profile_weights, d) {
  D <- matrix(0, d, d)
  for (i in seq_len(d - 1L)) {
    for (j in (i + 1L):d) {
      key <- paste(i, j, sep = "_")
      r <- profile_values[[key]]
      w <- profile_weights[[key]]
      if (is.null(r) || is.null(w) || !sum(w, na.rm = TRUE)) {
        val <- 0
      } else {
        val <- sqrt(sum(w * r^2, na.rm = TRUE) / sum(w, na.rm = TRUE))
      }
      D[i, j] <- D[j, i] <- val
    }
  }
  diag(D) <- 0
  ar_codex_symmetrise_distance(D)
}
