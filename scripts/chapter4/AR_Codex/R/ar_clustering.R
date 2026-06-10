# Clustering and K-selection wrappers.

ar_codex_select_k <- function(D, hc, U, K_range, run_bic = TRUE) {
  D_vec <- D[lower.tri(D)]
  wcss_vals <- numeric(length(K_range))
  bic_vals <- rep(NA_real_, length(K_range))

  for (idx in seq_along(K_range)) {
    k <- K_range[idx]
    wb <- WCSS_BallHall(D_vec, k, hc)
    wcss_vals[idx] <- wb["Total_WCSS"]
    if (isTRUE(run_bic)) {
      ab <- tryCatch(
        suppressWarnings(suppressMessages({
          out <- NULL
          utils::capture.output(out <- AIC_BIC(U, k, nrow(U), hc))
          out
        })),
        error = function(e) c(AIC = NA_real_, BIC = NA_real_)
      )
      bic_vals[idx] <- ab["BIC"]
    }
  }

  knee_res <- find_knee(K_range, wcss_vals)
  K_knee <- knee_res$K_opt
  valid_bic <- !is.na(bic_vals)
  K_bic <- if (any(valid_bic)) K_range[valid_bic][which.min(bic_vals[valid_bic])] else NA_integer_

  list(
    K_knee = K_knee,
    K_bic = K_bic,
    wcss_vals = wcss_vals,
    bic_vals = bic_vals,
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

ar_codex_cutree_or_na <- function(hc, k, d) {
  if (length(k) != 1L || is.na(k)) return(rep(NA_integer_, d))
  as.integer(cutree(hc, k = k))
}
