##########################
# Description:
# This script performs a Bootstrap analysis to evaluate the estimation uncertainty of a grouped-t copula model.
# The code simulates data from a grouped-t copula and then uses the 'boot' package to resample the data and re-fit the model.
# This helps in understanding the variability of the degrees of freedom (df) estimates.
#
# Inputs:
#   - Simulation parameters: 'dim' (dimension), 'dof' (degrees of freedom), 'grp' (grouping structure), 'rho' (correlation).
#   - Sample size 'n' and number of Bootstrap replications 'B'.
#   - A simulation from 'nvmix::rgStudentcopula'.
#
# Outcome:
#   - A 'boot' object named 'data.boot' containing the df estimates and computation time from each Bootstrap replication.
#   - This object is saved as an RDS file for later analysis.
#
# What I've got:
#   - The 't0' component of 'data.boot' contains the estimate from the original data.
#   - The 't' component of 'data.boot' contains the estimates from each Bootstrap sample.
#   - The standard error and confidence intervals of the estimates can be computed from 'data.boot'.
#
##########################

library(nvmix)
library(copula)
library(boot)

dim = 7
dof = c(2,5,8,15)
grp = c(1,1,2,2,3,3,4)
rho = 0.7
n = 200
P <- matrix(rep(rho, dim**2), nrow=dim) 
diag(P) <- 1 

B = 100



# simulate gtc data 
set.seed(1009)
data <- rgStudentcopula(n, groupings = grp, df = dof, scale = P)


func <- function(data, grouping, indices){
  d <- data[indices, ]
  # t <- system.time(
  #       model <- fitgStudentcopula(u = d, groupings = grouping, scale = P,  
  #                                 fit.method = 'joint-MLE',
  #                                 control = list(maxit=1000)
  #                 )
  #       )
  start_time <- Sys.time()
  model <- fitgStudentcopula(u = d, groupings = grouping, scale = P,  
                             fit.method = 'joint-MLE',
                             # df.init = rep(5, length(dof)),
                             control = list(maxit=1000))
  end_time <- Sys.time()
  elapsed_times <- as.numeric(difftime(end_time, start_time, units = "sec"))
  
  return(c(model$df,elapsed_times))
}

data.boot <- boot(data = data, statistic = func, R = B, grouping = grp)
# write the full direction!
saveRDS(data.boot, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter3Bootstrap/2,2,5,5,8,8,15_B200_n200.rds")


# data.boot$t0 -- original estimate 
# sd(data.boot$t[,1:4]) 
# boot.ci(data.boot, type = "all")
# Bias-Corrected Estimate:
#   Visualize the Bootstrap Distribution

# Bias_Corrected estimator
# bias_hat <- apply(data.boot$t, 2, mean) -data.boot$t0
# BC_dof <- data.boot$t0 - bias_hat
# BC_dof[1:4]
# BCa_interval


# Bootstrap MSE: 
# Is it smaller than the original one? 

# Parametric Bootstrap


#	Large spread that doesn’t shrink with B: 
# that spread reflects estimator variability under empirical distribution; increasing B won’t reduce it — more data (larger N) is needed.
# If averaging over bootstraps yields lower variability than original MLE across repeated simulated datasets: 
# that indicates bagging helps; confirm by comparing MSE in repeated experiments.
