library(nvmix)
library(copula) 
library(MASS) 

library(foreach)
library(ellipticalsymmetry)

source('./Script/Functions/AIC_BIC_LRtest_gtCopula.R')


### Begin ##################

dim = 2 
grouping = seq(1,dim)
rho = 0.7 # correlation for scale matrix
Sigma <- matrix(rep(rho, dim*dim), nrow=dim) 
diag(Sigma) <- 1 

a <- 12 # c(1,3,5,8,12,15,20)
add <- c(8:10,20)

Summary <- data.frame()   # In the end we have


for (n in c(  1000)) {# Sample sizes c(100, 5-00, 1000)
  
   
  for (i in a) {
    for (j in add){
      
      
      
      
      dof = c(i,i+j) # dof setting
      
      df.AIC <- data.frame()
      df.BIC <- data.frame()
      RLt <- vector()
      EXch <- vector()
      Ellp <- vector()
      timecomsume <- vector()
      dof.comp <- data.frame()
      
      for (Iter in 1:100) { # Number of samples 100
        
        data.gt <- rgStudentcopula(n, grouping=c(1,2), df = dof, scale = Sigma)
        
        fit.gt <- fitgStudentcopula(u = data.gt, groupings = grouping, control = list(maxit=1000))
        fit.t <- fitgStudentcopula(u = data.gt, groupings = c(1,1))
        
        ## AIC
        df.AIC <- rbind(df.AIC, c(AIC.fitgStudentcopula(fit.t),
                                  AIC.fitgStudentcopula(fit.gt)) ) 
        ## BIC
        df.BIC <- rbind(df.BIC, c(BIC.fitgStudentcopula(fit.t),
                                  BIC.fitgStudentcopula(fit.gt)))  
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
  

# ### try to give a linear regression ##########
# df <- read.csv("E:/Grouped T-copula/Output/Data/gt v t experiment/gtFitTNrSample=100,000.csv",
#                row.names = 1)
# LRegression = lm(fitT_dof~F_dof1+F_dof2, data = df)
# summary(LRegression)
# 
# coef <- LRegression$coefficients
# 
# # (Intercept)      F_dof1      F_dof2 
# # 0.003311151 0.725188928 0.349237901 
# 
# ### elliptical test ############################################
# 
# # dim=10, rho=0.7, n=3000
# # grouping
# # [1] 1 1 1 2 2 3 3 3 3 3
# dof <- c(2,5,8)
# grouping <- c(rep(1,3),rep(2,2), rep(3,5))
# Sigma <- matrix(rep(rho, 10*10), nrow = 10)
# diag(Sigma) <-1
# 
# data.gt <- rgStudentcopula(n, grouping=grouping, df = dof, scale = Sigma)
# MPQ(data.gt)
# PseudoGaussian(data.gt)
# 
# 
# ## try for distribution not copula
# dim <- 2
# dof <- c(3,10)
# grouping <- c(1,2)
# Sigma <- matrix(rep(rho, dim*dim), nrow = dim)
# diag(Sigma) <-1
# 
# 
# data.gtC <- rgStudentcopula(1000, groupings = grouping, df = dof, scale = Sigma)
# PseudoGaussian(data.gtC)
# 
