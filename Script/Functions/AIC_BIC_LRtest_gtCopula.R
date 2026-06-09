### functions: AIC, BIC, likelihood ratio ##########
AIC.fitgStudentcopula <- function(fit){
  lnL <- fit$max.ll
  est.df <- length(fit$df)
  # est.rho <- (length(model.grouping1$scale)-dim)/2
  nparam <- est.df
  
  v <- 2*nparam-2*lnL
  
  return(v)
}


BIC.fitgStudentcopula <- function(fit){
  lnL <- fit$max.ll
  est.df <- length(fit$df)
  # est.rho <- (length(model.grouping1$scale)-dim)/2
  nparam <- est.df
  nobs <- fit$n
  
  v <- log(nobs)*nparam-2*lnL
  
  return(v)
}

lrtest.fitgStudentcopula <- function(fit1, fit2,nparam){
  lnL1 <- fit1$max.ll
  lnL2 <- fit2$max.ll
  
  lambda <- -2*(lnL1-lnL2)
  
  nu = nparam
  
  p <- 1-pchisq(lambda, df = nu)
  
  return(p)
}