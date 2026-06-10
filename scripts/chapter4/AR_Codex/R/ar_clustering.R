# Clustering and K-selection wrappers.

ar_codex_select_k <- function(D, hc, U, K_range, run_aic = FALSE) {
  D_vec <- D[lower.tri(D)]
  wcss_vals <- numeric(length(K_range))
  aic_vals <- rep(NA_real_, length(K_range))

  for (idx in seq_along(K_range)) {
    k <- K_range[idx]
    wb <- WCSS_BallHall(D_vec, k, hc)
    wcss_vals[idx] <- wb["Total_WCSS"]
    if (isTRUE(run_aic)) {
      ab <- tryCatch(
        AIC_BIC(U, k, nrow(U), hc),
        error = function(e) c(AIC = NA_real_, BIC = NA_real_)
      )
      aic_vals[idx] <- ab["AIC"]
    }
  }

  knee_res <- find_knee(K_range, wcss_vals)
  K_knee <- knee_res$K_opt
  valid_aic <- !is.na(aic_vals)
  K_aic <- if (any(valid_aic)) K_range[valid_aic][which.min(aic_vals[valid_aic])] else NA_integer_

  list(
    K_knee = K_knee,
    K_aic = K_aic,
    wcss_vals = wcss_vals,
    aic_vals = aic_vals,
    K_range = K_range,
    knee_res = knee_res
  )
}

ar_codex_distance_separation <- function(D, true_labels) {
  idx <- which(lower.tri(D), arr.ind = TRUE)
  within <- true_labels[idx[, 1]] == true_labels[idx[, 2]]
  values <- D[lower.tri(D)]
  data.frame(
    pair_type = ifelse(within, "within", "between"),
    distance = values
  )
}

ar_codex_coclustering_matrix <- function(label_list) {
  if (!length(label_list)) return(NULL)
  d <- length(label_list[[1]])
  M <- matrix(0, d, d)
  used <- 0L
  for (lab in label_list) {
    if (anyNA(lab)) next
    M <- M + outer(lab, lab, "==")
    used <- used + 1L
  }
  if (!used) return(M * NA_real_)
  M / used
}
