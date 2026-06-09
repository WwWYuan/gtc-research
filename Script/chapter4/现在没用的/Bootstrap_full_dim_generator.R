
library(nvmix)

dim = 9
dof = c(2,5,8,15)
grp = c(1,1,2,2,3,3,4,4,4)
rho = 0.7
N = 200
P <- matrix(rep(rho, dim**2), nrow=dim) 
diag(P) <- 1 

seed = 1009




run_bootstrap_once <- function(seed, N, dof, grp, P, B) {
  
  set.seed(seed)
  dim = length(grp)
  
  ## ---------- 1. Original Fit ---------- ##
  data = rgStudentcopula(N, groupings = grp, df = dof, scale = P)
  t0_start <- Sys.time()
  t0_fit <- fitgStudentcopula( u = data,
                               groupings = grp, scale = P,
                               fit.method = "joint-MLE", verbose = FALSE
  )
  t0_time <- as.numeric(Sys.time() - t0_start, units = "secs")
  t0_est <- t0_fit$df
  
  
  ## ---------- 2. Bootstrap Fits ---------- ##
  boot_mat <- matrix(NA, nrow = B, ncol = dim)
  boot_time <- numeric(B)
  
  for (b in 1:B) {
    idx <- sample(1:N, N, replace = TRUE)
    dat_b <- data[idx, , drop = FALSE]
    
    b_start <- Sys.time()
    fitb <- tryCatch(
      fitgStudentcopula(
        u = dat_b, groupings = 1:dim, scale = P,
        fit.method = "joint-MLE", verbose = FALSE
      ),
      error = function(e) NULL
    )
    boot_time[b] <- as.numeric(Sys.time() - b_start, units = "secs")
    
    if (!is.null(fitb)) 
      boot_mat[b, ] <- fitb$df
  }
  
  
  ## ---------- 3. Summary Statistics ---------- ##
  mean_boot  <- colMeans(boot_mat)
  median_boot <- apply(boot_mat, 2, median)
  sd_boot    <- apply(boot_mat, 2, sd)
  bias       <- mean_boot - dof
  
  
  ## ---------- 4. Store Everything ---------- ##
  list(
    t0 = list(est = t0_est, time = t0_time),
    boot = list(mat = boot_mat, time = boot_time),
    summary = list(mean = mean_boot, median = median_boot,
                   bias = bias, sd = sd_boot)
  )
}

run_many_reps <- function(R, N, dof, grp, P, B) {
  results <- vector("list", R)
  
  for (r in 1:R) {
    cat("Running replication:", r, "/", R, "\n")
    results[[r]] <- run_bootstrap_once(
      seed = 1009 + r,
      N = N, dof = dof, grp = grp, P = P, B = B
    )
  }
  
  results
}


### RUN ######
results <- run_many_reps(R = 1, N = 200, dof, grp, P, B = 200) 

saveRDS(results,
        "(2,2,5,5,8,8,15,15,15)bootstrap_full_dim_N200_B200_joint_results.rds")
