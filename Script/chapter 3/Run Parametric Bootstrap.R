
library(nvmix)
library(copula)

dim = 9
dof = c(2,5,8,15)
grp = c(1,1,2,2,3,3,4,4,4)
rho = 0.7
n = 200
P <- matrix(rep(rho, dim**2), nrow=dim) 
diag(P) <- 1 

data <- rgStudentcopula(n, groupings = grp, df = dof, scale = P)
orig_fit <- fitgStudentcopula(u = data, groupings = grp, scale = P, fit.method = "joint-MLE",control = list(maxit=1000), verbose = FALSE)$df
B <- 50

np_boot <- replicate(B, {
  idx <- sample(1:n, n, replace=TRUE)
  dat_b <- data[idx,]
  fitgStudentcopula(u = dat_b, groupings = grp, scale = P, fit.method = "joint-MLE",control = list(maxit=1000), verbose = FALSE)$df
})

par_boot <- replicate(B, {
  sim <- rgStudentcopula(n, groupings = grp, df = orig_fit, scale = P)
  fitgStudentcopula(u = sim, groupings = grp, scale = P, fit.method = "joint-MLE",control = list(maxit=1000), verbose = FALSE)$df
})

res <- cbind(
  np_mean  = rowMeans(np_boot),
  par_mean = rowMeans(par_boot),
  orig_est = orig_fit,
  true_dof = dof
)
print(res)

save(res, file = "/Users/wei/Documents/Projects/Grouped_t_copula//Output/Data/Chapter3Bootstrap/param_bootstrap_res1.RData")