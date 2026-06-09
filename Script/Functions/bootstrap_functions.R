run_bootstrap_once <- function(seed, N, dof, grp, P, B) {
  
  set.seed(seed)
  dim <- length(grp)
  
  ## ---------- 1. Original Fit ---------- ##
  data <- rgStudentcopula(N, groupings = grp, df = dof, scale = P)
  
  t0_start <- Sys.time()
  t0_fit <- fitgStudentcopula(
    u = data,
    groupings = grp,
    scale = P,
    fit.method = "joint-MLE",
    verbose = FALSE
  )
  t0_time <- as.numeric(Sys.time() - t0_start, units = "secs")
  t0_est  <- t0_fit$df
  
  ## ---------- 2. Bootstrap Fits ---------- ##
  boot_mat  <- matrix(NA, nrow = B, ncol = dim)
  boot_time <- numeric(B)
  
  for (b in seq_len(B)) {
    
    idx   <- sample(seq_len(N), N, replace = TRUE)
    dat_b <- data[idx, , drop = FALSE]
    
    b_start <- Sys.time()
    fitb <- tryCatch(
      fitgStudentcopula(
        u = dat_b,
        groupings = seq_len(dim),
        scale = P,
        fit.method = "joint-MLE",
        verbose = FALSE
      ),
      error = function(e) NULL
    )
    boot_time[b] <- as.numeric(Sys.time() - b_start, units = "secs")
    
    if (!is.null(fitb))
      boot_mat[b, ] <- fitb$df
  }
  
  ## ---------- 3. Summary ---------- ##
  mean_boot   <- colMeans(boot_mat, na.rm = TRUE)
  median_boot <- apply(boot_mat, 2, median, na.rm = TRUE)
  sd_boot     <- apply(boot_mat, 2, sd, na.rm = TRUE)
  bias        <- mean_boot - dof
  
  ## ---------- 4. Output ---------- ##
  list(
    t0 = list(est = t0_est, time = t0_time),
    boot = list(mat = boot_mat, time = boot_time),
    summary = list(
      mean = mean_boot,
      median = median_boot,
      bias = bias,
      sd = sd_boot
    )
  )
}


run_many_reps <- function(R, N, dof, grp, P, B, seed0 = 1009) {
  
  results <- vector("list", R)
  
  for (r in seq_len(R)) {
    cat("Running replication:", r, "/", R, "\n")
    results[[r]] <- run_bootstrap_once(
      seed = seed0 + r,
      N = N, dof = dof, grp = grp, P = P, B = B
    )
  }
  
  results
}