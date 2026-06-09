library(nvmix)
library(copula)


Asymmetry.Ratio <- function(n, dof,rho,alpha){
  # n = 10000000 # number of MC
  
  Sigma <- matrix(rep(rho, 4), nrow=2) 
  diag(Sigma) <- 1 
  
  data <- rgStudentcopula(n, grouping=c(1,2), df = dof, scale = Sigma)
  df1 <- data[data[,1]>alpha,]
  numerator <- NROW(df1[df1[,2]>df1[,1],]) 
  df2 <- data[data[,2]>alpha,]
  denominator <- NROW(df2[df2[,1]>df2[,2],])
  ar <- numerator/denominator
  
  return(ar)
  
}