# ------------------------------------------------------------------------------
# Script Description:
# ------------------------------------------------------------------------------
# Goal:
# Simulate gtc copula data with group-specific and estimate df 
# using different setting in fitgStudent() function: eg joint-MLE and group-wise MLE. 
# Input:
# - Sample sizes (ns), repetitions (reps), dimension (d), correlation (rho)
# - Group assignments (grp) and true degrees of freedom (df)
#
# Output:
# - res.q2: Array of estimated df and computation time for each sample size, 
#   repetition, group, and method. 
# - Saved RDS file for later analysis 
#   eg："chapter3_df.init" "chapter3_fitMethod"
#
# Note:
# - Only joint-MLE is active; groupwise-MLE is commented out
# ------------------------------------------------------------------------------

library(nvmix) 
library(copula)
# ns <- c(50, 200, 500, 750, 1000, 1500,2000,2500,3000) # sample sizes
ns <- c(2000,2500,3000) # sample sizes
reps <- 10; d <- 9 ; rho <- 0.7
P <- matrix(rho, ncol = d, nrow = d); diag(P) <- 1
grp <- c(1,1,2,2,3,3,4,4,4); df <- c(2, 5, 8, 15) # grouping 

res.q2 <- array(, dim = c(length(ns), reps, length(df)+1, 2), 
                dimnames = list(n = ns, rep = 1:reps, r = c('df1','df2','df3','df4',"t"), 
                                est = c("groupewise","joint")))

for (j in 1:reps) {
  set.seed(j)
  sample <- rgStudentcopula(max(ns), groupings = grp, scale = P, df = df)
  for(i in seq_along(ns)){
    # if (ns[i]>1500){ # joint-MLE bigger than this is too time-consuming
    #   res.q2[i,j,,"joint"] <- NA
    # } else{
      t.fit1 <- system.time(fit1 <- fitgStudentcopula(u = sample[1:ns[i],], groupings = grp,
                                                      scale = P, verbose = T, df.init = NULL,
                                                      fit.method = 'joint-MLE'))
      res.q2[i,j,,"joint"] <- c(fit1$df, t.fit1[3])
    # }
    
    # t.fit2 <- system.time(fit2 <- fitgStudentcopula(u = sample[1:ns[i],], groupings = grp,
    #                                                 scale = P, verbose = T, df.init = NULL, 
    #                                                 fit.method = 'groupewise-MLE' )) 
    # res.q2[i,j,,"groupewise"] <- c(fit2$df,t.fit2[3])
    print(paste0("rep:",j,' ns:',i,' is done.'))
    saveRDS(res.q2, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/chapter3_df.FitMethod_Repeat10_add.rds")
  }
}
