library(nvmix)
library(copula)
library(MASS) 

library(foreach)
library(ellipticalsymmetry)

### functions: AIC, likelihood ratio ##########
AIC.fitgStudentcopula <- function(fit){
  lnL <- fit$max.ll
  est.df <- fit$df
  est.rho <- fit$scale[1,2]
  nparam <- length(c(est.df,est.rho))
  
  v <- 2*nparam-2*lnL
  
  return(v)
}


BIC.fitgStudentcopula <- function(fit){
  lnL <- fit$max.ll
  est.df <- fit$df
  est.rho <- fit$scale[1,2]
  nparam <- length(c(est.df,est.rho))
  nobs <- fit$n
  
  v <- log(nobs)*nparam-2*lnL
  
  return(v)
}

lrtest.fitgStudentcopula <- function(fit1, fit2){
  lnL1 <- fit1$max.ll
  lnL2 <- fit2$max.ll
  
  lambda <- -2*(lnL1-lnL2)
  
  nparam <- c()
  est.df <- fit1$df
  est.rho <- fit1$scale[1,2]
  nparam <- c(nparam, length(c(est.df,est.rho)))
  est.df <- fit2$df
  est.rho <- fit2$scale[1,2]
  nparam <- c(nparam, length(c(est.df,est.rho)))
  
  nu = 1
  
  p <- 1-pchisq(lambda, df = nu)
  
  return(p)
}


### Begin ##################

dim = 3 
grouping = c(1,2,2)
rho = 0.7 # correlation for scale matrix
Sigma <- matrix(rep(rho, dim*dim), nrow=dim) 
diag(Sigma) <- 1 

a <- 1 # c(1,3,5,8,12,15,20)
add <- 7

Summary <- data.frame()   # In the end we have


for (n in c(  1000)) {# Sample sizes c(100, 5-00, 1000)
  
  
  for (i in a) {
    for (j in add){
      
      
      
      
      dof = c(a,a+add) # dof setting
      
      df.AIC <- data.frame()
      df.BIC <- data.frame()
      RLt <- vector()
      EXch <- vector()
      Ellp <- vector()
      timecomsume <- vector()
      dof.comp <- data.frame()
      
      for (Iter in 1:100) { # Number of samples 100
        
        data.gt <- rgStudentcopula(n, grouping=grouping, df = dof, scale = Sigma)
        
        fit.gt <- fitgStudentcopula(u = data.gt, groupings = grouping, control = list(maxit=1000))
        fit.mt <- fitgStudentcopula(u = data.gt, groupings = seq(1,dim), control = list(maxit=1000))
        fit.t <- fitgStudentcopula(u = data.gt, groupings = rep(1,dim))
        
        ## AIC
        df.AIC <- rbind(df.AIC, c(AIC.fitgStudentcopula(fit.t),
                                  AIC.fitgStudentcopula(fit.gt),
                                  AIC.fitgStudentcopula(fit.mt)) ) 
        ## BIC
        # df.BIC <- rbind(df.BIC, c(BIC.fitgStudentcopula(fit.t),
        #                           BIC.fitgStudentcopula(fit.gt)))  
        ## Likelihood Ratio
        start.RLt <- Sys.time()
        RLt <- append(RLt, lrtest.fitgStudentcopula(fit.t, fit.gt))
        end.RLt <- Sys.time()
        ## bivariate exchangeability
        start.EXch <- Sys.time()
        v <- exchTest(data.gt)$p.value
        EXch <- append(EXch, as.vector(v), after = length(EXch))
        end.EXch <- Sys.time()
        ## Bivariate elliptical test
        start.Ellp <- Sys.time()
        w <- PseudoGaussian(data.gt)$p.value
        Ellp <- append(Ellp, as.vector(w), after = length(Ellp))
        end.Ellp <- Sys.time()
        # ## xv-CIC
        # xvCopula(tCopula(), data.gt, k=10)
        # xvCopula(ellipCopula(), data.gt, k=10)
        
        
        ## take down the record
        dof.comp <- rbind(dof.comp, c(dof[1], dof[2], fit.t$df, fit.gt$df[1],fit.gt$df[2]))
        timecomsume <- append(timecomsume, c(end.RLt-start.RLt, end.EXch-start.EXch, end.Ellp-start.Ellp),after = length(Ellp))
        
      }  # Iter-loop
      cat("Nr of sample :", n,'   dof:(',i,',',i+j, ")   , FINISH" ,'\n')
      
      colnames(df.AIC) <- c("AIC_T", "AIC_gT")
      colnames(df.BIC) <- c("BIC_T", "BIC_gT")
      colnames(dof.comp) <- c("F_dof1","F_dof2","fitT_dof", "fitgT_dof1","fitgT_dof2")
      timecomsume <- matrix(timecomsume,ncol=3,byrow=TRUE)
      colnames(timecomsume) <- c('time_RLt','time_EXch','time_Ellp')
      temp <- cbind(dof.comp,df.AIC,df.BIC,RLt,EXch,Ellp,timecomsume)
      
      total <- nrow(temp)
      Summary <- rbind(Summary,c(dof,n, mean(temp$fitgT_dof1),var(temp$fitgT_dof1),
                                 mean(temp$fitgT_dof2),var(temp$fitgT_dof2),
                                 nrow(temp[temp$AIC_T>temp$AIC_gT,])/total, nrow(temp[temp$BIC_T>temp$BIC_gT,])/total,
                                 mean(temp$RLt),  nrow(temp[temp$RLt<=0.05,])/total, mean(temp$time_RLt),
                                 mean(temp$EXch), nrow(temp[temp$EXch<=0.05,])/total,mean(temp$time_EXch),
                                 mean(temp$Ellp), nrow(temp[temp$Ellp<=0.05,])/total,mean(temp$time_Ellp)))
      colnames(Summary) <- c('d.v1','d.v2','Sample Size','E(fit_v1)','VAR(fit_v1)','E(fit_v2)','VAR(fit_v2)',
                             'RR_AIC','RR_BIC',
                             'E(RLt)','RR_RLt','time_RLt',
                             'E(EXch)','RR_EXch','time_EXch',
                             'E(Ellp)','RR_Ellp','time_Ellp')
      
      # save the file
      file.name <- paste('Summry', 'dof(15,left)', sep='')
      assign( file.name,  Summary )
      write.csv(Summary, paste("E:/Grouped_t_copula/Output/Data/gt v t experiment/new/",file.name,".csv", sep = ""))
      
    }  # j-loop
  }  # i-loop
  
  cat("Nr of sample :", n, ", all dofs FINISH!!!!!", '\n')
  
  
  # # save the file
  # file.name <- paste('gt_v_t_dof(5,left)','_SampleNr', n, sep='')
  # assign( file.name,  Summary )
  # 
  # write.csv(Summary, paste("E:/Grouped_t_copula/Output/Data/gt v t experiment/new/",file.name,".csv", sep = ""))
  
  
} # sample size-loop



