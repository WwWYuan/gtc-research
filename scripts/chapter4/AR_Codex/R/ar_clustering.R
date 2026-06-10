# Clustering and K-selection wrappers.

ar_codex_aic_bic_with_timeout <- function(U, k, hc, timeout_sec) {
  fit_expr <- quote({
    out <- NULL
    utils::capture.output(out <- AIC_BIC(U, k, nrow(U), hc))
    out
  })

  if (is.finite(timeout_sec) && .Platform$OS.type != "windows" &&
      requireNamespace("parallel", quietly = TRUE)) {
    job <- parallel::mcparallel(eval(fit_expr), silent = TRUE)
    start <- Sys.time()
    repeat {
      collected <- parallel::mccollect(job, wait = FALSE)
      if (!is.null(collected)) {
        value <- collected[[1]]
        if (inherits(value, "try-error")) stop(as.character(value), call. = FALSE)
        return(value)
      }
      elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
      if (elapsed >= timeout_sec) {
        tools::pskill(job$pid, signal = 15)
        Sys.sleep(0.2)
        tools::pskill(job$pid, signal = 9)
        parallel::mccollect(job, wait = FALSE)
        stop(sprintf("AIC_BIC timeout after %.1f seconds for K=%s", timeout_sec, k), call. = FALSE)
      }
      Sys.sleep(0.2)
    }
  }

  eval(fit_expr)
}

ar_codex_select_k <- function(D, hc, U, K_range, run_bic = TRUE) {
  D_vec <- D[lower.tri(D)]
  wcss_vals <- numeric(length(K_range))
  bic_vals <- rep(NA_real_, length(K_range))
  bic_errors <- rep(NA_character_, length(K_range))

  for (idx in seq_along(K_range)) {
    k <- K_range[idx]
    wb <- WCSS_BallHall(D_vec, k, hc)
    wcss_vals[idx] <- wb["Total_WCSS"]
    if (isTRUE(run_bic)) {
      ab <- tryCatch(
        suppressWarnings(suppressMessages(
          ar_codex_aic_bic_with_timeout(U, k, hc, AR_CODEX_BIC_TIMEOUT_SEC)
        )),
        error = function(e) {
          bic_errors[idx] <<- conditionMessage(e)
          c(AIC = NA_real_, BIC = NA_real_)
        }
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
    bic_errors = bic_errors,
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
