library(nvmix)
library(copula)
library(plot3D)
library(ggplot2)
library(MASS) #for fitdistr
library(lmtest) #for lrtest

dim = 40 #2,3,5,10,20,40


for (dim in c(10,20,40)){
  
  for (n in c( 100, 200, 500, 1000)) {
    temp <- data.frame(row.names = c("AIC_G", "AIC_T","BIC_G", "BIC_T","LRtest"))
    
    for (nu in c(3, 5, 10, 20, 40)) {
      
      for (rho in c(0.2, 0.5, 0.8)) { # correlation for scale matrix
        
        # scale matrix 
        Sigma <- matrix(rep(rho, dim*dim), nrow=dim) 
        diag(Sigma) <- 1 
        
        df.AIC <- data.frame()
        df.BIC <- data.frame()
        df.RLt <- data.frame()
        # EXch <- vector()
        
        #repeat trial 100 times, get the mean, save results
        Count.error <-  0
        for (i in 1:100) {      
          tryCatch({
            data.StudentT <- rStudentcopula(n, df=nu, scale = Sigma)
            
            norm.cop <- normalCopula(dim = dim)
            t.cop <- tCopula(dim = dim)
            
            fitG <- fitCopula(norm.cop, data.StudentT, method="ml") 
            fitT <- fitCopula(t.cop, data.StudentT, method="ml")
            
            ## AIC
            df.AIC <- rbind(df.AIC, AIC(fitG, fitT)[,2])  
            ## BIC
            df.BIC <- rbind(df.BIC, BIC(fitG, fitT)[,2])  
            ## Likelihood Ratio
            df.RLt <- rbind(df.RLt, lrtest(fitG, fitT)[2,5])
            ## bivariate exchangeability
            # v <- exchTest(data.StudentT)$p.value
            # EXch <- append(EXch, as.vector(v), after = length(EXch))
            
          }, 
          
          error = function(e){
            cat("ERROR :", conditionMessage(e), "\n")
            Count.error <<- Count.error+1 
          })
          
        }
        
        cat("Nr of sample :", n, "\n",
            "nu :", nu, "\n",
            "Nr of error (in 150 iter) :", Count.error, "\n" )
        
        aic <- c(mean(df.AIC[,1]),mean(df.AIC[,2]))
        bic <- c(mean(df.BIC[,1]),mean(df.BIC[,2]))
        lrt <- mean(df.RLt[,1])
        # exch <- mean(EXch)
        
        
        temp <- cbind(temp, c(aic, bic ,lrt))
        colnames(temp)[length(temp)]<- paste("dof",nu, 'rho', rho, sep = "")
        
        
      }
    }
    
    # save the file
    file.name <- paste('Dim',dim,'_SampleNr', n, sep='')
    assign( file.name,  temp )
    
    write.csv(temp, paste("E:/Grouped T-copula/Output/Data/",file.name,".csv", sep = ""))
    
  }
    
}











