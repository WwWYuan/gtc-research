##########################
# Purpose
# This script simulates grouped-t copula data, applies bootstrap (nonparametric 
# and parametric), and evaluates estimation accuracy of degrees of freedom under 
# different sample sizes, copula structures, and optimization methods.
# 
# Inputs
# •	copula_settings: different grouped-t copula structures (dof, groups)
# •	N_list: sample sizes
# •	B_list: bootstrap sizes
# •	boot_method: "np" (nonparametric), "param" (parametric)
# •	optim_method: "joint", "group" MLE
# •	rho: correlation for scale matrix
# 
# Core Functions
# •	run_one(): simulate one dataset, bootstrap, fit copula, return bootstrap samples + cumulative stats
# •	summarize_boot(): compute mean, median, sd, bias, mse of bootstrap estimates
# 
# Outputs (nested list)
# results[[copula_case]][[N]][[B]][[boot_method]][[optim_method]] contains:
#   •	res: original data, baseline estimate, bootstrap matrix, cumulative means/SDs
#   •	cml: summary statistics (mean, median, sd, bias, mse)
# 
# File
# Results saved in .rds for later analysis.
##########################

library(nvmix)
library(copula)


copula_settings <- list(
  list(name = "case1", dof = c(2,5,8,15),   groups = c(1,1,2,2,3,3,4,4,4))
  # list(name = "case2", dof = c(2,5),        groups = c(1,1,2,2)),
  # list(name = "case3", dof = c(2,15),       groups = c(1,1,2,2)),
  # list(name = "case4", dof = c(2,5,10,30),  groups = c(1,1,2,2,3,3,4,4,4))
)


rho = 0.7
B_list = c(200)
N_list = c(200,500,1000)
R = 100 # repeat time 
# boot_method = c("np", "param")
# optim_method = c("joint","group")
boot_method = "np"
optim_method = "joint"

# For N_list, B_list, boot_method, optim_method 
run_one <- function(seed, N, P, groups_structure,true_dof, B, boot_type, mode){
  
  set.seed(seed)
  data <- rgStudentcopula(N, groupings = groups_structure, df = true_dof, scale = P)  # adapt to your sim function
  t0_fit <- fitgStudentcopula(u=data, groupings = groups_structure, scale = P, 
                              fit.method = "joint-MLE", verbose = FALSE)   # joint MLE; adapt accessors
  orig_est <- t0_fit$df
  
  
  # Preallocate
  boot_mat <- matrix(NA, nrow = B, ncol = length(true_dof))
  
  for(b in 1:B){
    # Bootstrap method
    if(boot_type == "np"){
        idx <- sample(1:N, N, replace = TRUE)
        dat_b <- data[idx, , drop = FALSE]
    } else { # parametric
      dat_b <- rgStudentcopula(N, groupings = groups_structure, df = orig_est, scale = P)
    }
    
    # Optimation method 
    if(mode == "joint"){
      fitb <- tryCatch(fitgStudentcopula(u = dat_b, groupings = groups_structure, scale = P, 
                                         fit.method = "joint-MLE", verbose = FALSE), 
                       error = function(e) NULL)
    } else { # group-wise
      fitb <- tryCatch(fitgStudentcopula(u = dat_b, groupings = groups_structure, scale = P, 
                                         fit.method = "groupewise-MLE", verbose = FALSE), 
                       error = function(e) NULL) 
    }
    
    if(!is.null(fitb)) boot_mat[b, ] <- fitb$df
  }
  
  # cumulative
  cum_mean <- t(apply(boot_mat, 2, function(col) cumsum(col) / seq_len(B)))
  cum_sd   <- t(apply(boot_mat, 2, function(col) sqrt(cumsum((col - cumsum(col)/seq_len(B))^2) / seq_len(B))))
  
  list(sample = data, t0 = orig_est, boot_mat = boot_mat, cum_mean = cum_mean, cum_sd = cum_sd)
}

summarize_boot <- function(res, true_dof){
  boot_mat <- res$boot_mat
  mean_boot <- colMeans(boot_mat, na.rm = TRUE)
  median_boot <- apply(boot_mat, 2, median, na.rm = TRUE)
  sd_boot <- apply(boot_mat, 2, function(x) sqrt(mean((x - mean(x, na.rm=TRUE))^2, na.rm=TRUE)))
  bias <- mean_boot - true_dof
  mse_boot <- apply(boot_mat, 2, function(x) mean((x - true_dof)^2, na.rm=TRUE))
  
  list(mean_boot = mean_boot, median_boot = median_boot, sd_boot = sd_boot, bias = bias, mse = mse_boot)
}


####### Main LOOP ##########
results <- list()
i = 1
for (cop in copula_settings) {
  
  dim = length(cop$groups)
  P <- matrix(rep(rho, dim**2), nrow=dim)  # Scale matrix
  diag(P) <- 1 
  
  for (N in N_list) {
    for (B in B_list) {
      for (bt in boot_method) {
        for (md in optim_method) {
          
          cat("Running:", cop$name, "N=",N,"B=",B,"boot=",bt,"mode=",md,"\n")
          
          res <- run_one(
            seed = 2025+i,
            N = N,
            groups_structure = cop$groups,
            P = P,
            true_dof = cop$dof,
            B = B,
            boot_type = bt,
            mode = md
            
          )
          
          cml <- summarize_boot(res = res, true_dof = cop$dof)
          
          # Store in nested list
          results[[cop$name]][[paste0("N",N)]][[paste0("B",B)]][[bt]][[md]] <- list(res = res, cml = cml)
          
          saveRDS(results, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter3Bootstrap/2,5,8,15_Newseed_Test.rds")
          
          i = i+1
        }
      }
    }
  }
}




# Time is not taken down
# case 1 N = 200 40min 




########################################
# # simulate gtc data 
# set.seed(1009)
# data <- rgStudentcopula(n, groupings = grp, df = dof, scale = P)
# 
# 
# func <- function(data, grouping, indices){
#   d <- data[indices, ]
#   # t <- system.time(
#   #       model <- fitgStudentcopula(u = d, groupings = grouping, scale = P,  
#   #                                 fit.method = 'joint-MLE',
#   #                                 control = list(maxit=1000)
#   #                 )
#   #       )
#   start_time <- Sys.time()
#   model <- fitgStudentcopula(u = d, groupings = grouping, scale = P,  
#                              fit.method = 'joint-MLE',
#                              # df.init = rep(5, length(dof)),
#                              control = list(maxit=1000))
#   end_time <- Sys.time()
#   elapsed_times <- as.numeric(difftime(end_time, start_time, units = "sec"))
#   
#   return(c(model$df,elapsed_times))
# }
# 
# data.boot <- boot(data = data, statistic = func, R = B, grouping = grp)
# # write the full direction!
# saveRDS(data.boot, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter3Bootstrap/2,2,5,5,8,8,15_B200_n200.rds")

