# Pairwise AR distance matrix helpers.

ar_codex_variant_distance_once <- function(U, variant_id, q = 0.5, q_grid = c(0.5),
                                           a = 0.5, epsilon = 1e-8) {
  variant_id <- if (identical(variant_id, "V09a")) "V09" else variant_id
  d <- ncol(U)
  count_objects <- list()
  extra <- list()

  if (variant_id %in% c("V01", "V02", "V03", "V04", "V09")) {
    cnt <- ar_codex_count_matrices(U, q = q, region = "existing")
    count_objects <- list(cnt)
    D <- ar_codex_distance_from_counts(cnt$A, cnt$B, variant_id, a = a, epsilon = epsilon)
  } else if (variant_id == "V05") {
    values <- weights <- list()
    for (qq in q_grid) {
      cnt <- ar_codex_count_matrices(U, q = qq, region = "existing")
      count_objects[[length(count_objects) + 1L]] <- cnt
      for (i in seq_len(d - 1L)) {
        for (j in (i + 1L):d) {
          key <- paste(i, j, sep = "_")
          ell <- ar_codex_safe_log_ratio(cnt$A[i, j], cnt$B[i, j], a = a)
          se <- ar_codex_safe_se(cnt$A[i, j], cnt$B[i, j], a = a)
          values[[key]] <- c(values[[key]], abs(ell))
          weights[[key]] <- c(weights[[key]], 1 / (se^2 + epsilon))
        }
      }
    }
    D <- ar_codex_weighted_profile_distance(values, weights, d)
  } else if (variant_id == "V06") {
    cnt <- ar_codex_count_matrices(U, q = max(q, 0.6), region = "folded")
    count_objects <- list(cnt)
    D <- ar_codex_distance_from_counts(cnt$A, cnt$B, "V03", a = a, epsilon = epsilon)
  } else if (variant_id == "V07") {
    tau <- suppressWarnings(stats::cor(U, method = "kendall"))
    rho <- sin(pi * tau / 2)
    D <- matrix(0, d, d)
    for (i in seq_len(d - 1L)) {
      for (j in (i + 1L):d) {
        region <- if (is.finite(rho[i, j]) && rho[i, j] < 0) "nwse_new" else "folded"
        cnt <- ar_codex_pair_counts(U[, i], U[, j], q = max(q, 0.6), region = region)
        ell <- ar_codex_safe_log_ratio(cnt["A"], cnt["B"], a = a)
        D[i, j] <- D[j, i] <- abs(ell)
      }
    }
    diag(D) <- 0
    count_objects <- list(ar_codex_count_matrices(U, q = max(q, 0.6), region = "folded"))
    D <- ar_codex_symmetrise_distance(D)
  } else if (variant_id == "V08") {
    cnt <- ar_codex_count_matrices(U, q = q, region = "existing")
    count_objects <- list(cnt)
    pair_idx <- which(upper.tri(matrix(FALSE, d, d)), arr.ind = TRUE)
    X <- matrix(0, nrow(pair_idx), d)
    y <- w <- numeric(nrow(pair_idx))
    for (r in seq_len(nrow(pair_idx))) {
      i <- pair_idx[r, 1]
      j <- pair_idx[r, 2]
      X[r, i] <- 1
      X[r, j] <- -1
      y[r] <- ar_codex_safe_log_ratio(cnt$A[i, j], cnt$B[i, j], a = a)
      se <- ar_codex_safe_se(cnt$A[i, j], cnt$B[i, j], a = a)
      w[r] <- 1 / (se^2 + epsilon)
    }
    XtW <- t(X) %*% diag(w, nrow = length(w))
    normal <- XtW %*% X + diag(epsilon, d)
    rhs <- XtW %*% y
    theta <- tryCatch(
      as.numeric(solve(normal, rhs)),
      error = function(e) {
        sv <- svd(normal)
        keep <- sv$d > max(sv$d) * 1e-8
        inv <- sv$v[, keep, drop = FALSE] %*% diag(1 / sv$d[keep], nrow = sum(keep)) %*%
          t(sv$u[, keep, drop = FALSE])
        as.numeric(inv %*% rhs)
      }
    )
    theta <- theta - mean(theta)
    D <- abs(outer(theta, theta, "-"))
    extra$theta <- theta
  } else if (variant_id == "V10") {
    values <- weights <- list()
    for (qq in q_grid) {
      for (region in c("existing", "folded", "nwse_new")) {
        cnt <- ar_codex_count_matrices(U, q = max(qq, 0.5), region = region)
        count_objects[[length(count_objects) + 1L]] <- cnt
        for (i in seq_len(d - 1L)) {
          for (j in (i + 1L):d) {
            key <- paste(i, j, sep = "_")
            ell <- ar_codex_safe_log_ratio(cnt$A[i, j], cnt$B[i, j], a = a)
            se <- ar_codex_safe_se(cnt$A[i, j], cnt$B[i, j], a = a)
            values[[key]] <- c(values[[key]], ell)
            weights[[key]] <- c(weights[[key]], 1 / (se^2 + epsilon))
          }
        }
      }
    }
    D <- ar_codex_weighted_profile_distance(values, weights, d)
  } else {
    stop("Unknown AR_Codex variant: ", variant_id, call. = FALSE)
  }

  diag(D) <- 0
  diag_finite <- sum(!is.finite(D))
  D <- ar_codex_symmetrise_distance(D)
  diagnostics <- ar_codex_counts_diagnostics(count_objects)
  diagnostics$nan_count <- diagnostics$nan_count + diag_finite
  c(list(D = D, diagnostics = diagnostics), extra)
}

ar_codex_log_ratio_matrix_once <- function(U, q = 0.5, a = 0.5, region = "existing") {
  cnt <- ar_codex_count_matrices(U, q = q, region = region)
  ell <- ar_codex_safe_log_ratio(cnt$A, cnt$B, a = a)
  diag(ell) <- 0
  list(ell = ell, counts = cnt)
}

ar_codex_bootstrap_v09b_distance <- function(U, settings, a, epsilon, threshold) {
  n <- nrow(U)
  d <- ncol(U)
  ell_array <- array(NA_real_, dim = c(d, d, settings$B))
  diagnostics <- vector("list", settings$B)

  for (b in seq_len(settings$B)) {
    idx <- sample(seq_len(n), n, replace = TRUE)
    one <- ar_codex_log_ratio_matrix_once(U[idx, , drop = FALSE], q = settings$q, a = a)
    ell_array[, , b] <- one$ell
    diagnostics[[b]] <- ar_codex_counts_diagnostics(list(one$counts))
  }

  S <- apply(abs(ell_array) < threshold, c(1, 2), mean, na.rm = TRUE)
  D <- 1 - S
  diag(S) <- 1
  diag(D) <- 0
  D <- ar_codex_symmetrise_distance(D)

  original <- ar_codex_log_ratio_matrix_once(U, q = settings$q, a = a)
  list(
    D = D,
    S_bootstrap = S,
    ell_bootstrap = ell_array,
    diagnostics = list(
      zero_count = sum(vapply(diagnostics, function(x) x$zero_count, numeric(1))),
      nan_count = sum(vapply(diagnostics, function(x) x$nan_count, numeric(1))) + sum(!is.finite(D))
    ),
    original = list(
      D = D,
      S_bootstrap = S,
      ell = original$ell,
      diagnostics = ar_codex_counts_diagnostics(list(original$counts))
    )
  )
}

ar_codex_bootstrap_variant_distance <- function(U, variant_id, settings, q_grid, a, epsilon,
                                                v09b_threshold = 0.1) {
  if (identical(variant_id, "V09b")) {
    return(ar_codex_bootstrap_v09b_distance(U, settings, a, epsilon, v09b_threshold))
  }
  n <- nrow(U)
  d <- ncol(U)
  D_array <- array(NA_real_, dim = c(d, d, settings$B))
  diagnostics <- list()

  for (b in seq_len(settings$B)) {
    idx <- sample(seq_len(n), n, replace = TRUE)
    one <- ar_codex_variant_distance_once(
      U[idx, , drop = FALSE],
      variant_id = variant_id,
      q = settings$q,
      q_grid = q_grid,
      a = a,
      epsilon = epsilon
    )
    D_array[, , b] <- one$D
    diagnostics[[b]] <- one$diagnostics
  }
  D <- apply(D_array, c(1, 2), stats::median, na.rm = TRUE)
  diag(D) <- 0
  D <- ar_codex_symmetrise_distance(D)
  original <- ar_codex_variant_distance_once(U, variant_id, settings$q, q_grid, a, epsilon)
  list(
    D = D,
    diagnostics = list(
      zero_count = sum(vapply(diagnostics, function(x) x$zero_count, numeric(1))),
      nan_count = sum(vapply(diagnostics, function(x) x$nan_count, numeric(1))) + sum(!is.finite(D))
    ),
    original = original
  )
}
