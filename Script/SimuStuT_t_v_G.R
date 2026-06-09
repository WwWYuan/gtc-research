library(nvmix)
library(plot3D)
library(ggplot2)
library(MASS) #for fitdistr
library(lmtest) #for lrtest


rho <- 0.5 # correlation for scale matrix
Sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(Sigma) <- 1 # scale matrix 

#different numbersr of sample
for (n in c(100,200,500,1000,3000)) { 
  
  temp <- data.frame(row.names = c("AIC_G","AIC_T","BIC_G","BIC_T","LRtest"))
  
  #for different dofs
  for (nu in c(3,5,10,20,40,80)){
    df.AIC <- data.frame()
    df.BIC <- data.frame()
    df.RLt <- data.frame()
    
    #repeat trial 100 times, get the mean, save results
    Count.error <-  0
    for (i in 1:100) {      
      tryCatch({
        data <- rt(n, df=nu)
        
        
        fitG <- fitdistr(data, "normal") #fit Gaussian distribution, 2 parameters
        paraG <- fitG$estimate
        
        
        fitTT <- fitdistr(data, "t",lower=c(-1, 0.5,3),start = list(m=mean(data),s=sd(data),df=5) ) #fit t-distribution, 3 parameters
        paraTT <- fitTT$estimate
        
        ##AIC
        df.AIC <- rbind(df.AIC, AIC(fitG, fitTT)[,2])  
        ##BIC
        df.BIC <- rbind(df.BIC, BIC(fitG, fitTT)[,2])  
        ##Likelihood Ratio
        df.RLt <- rbind(df.RLt, lrtest(fitG, fitTT)[2,5])
        
      }, 
      
      error = function(e){
        cat("ERROR :", conditionMessage(e), "\n")
        Count.error <- Count.error+1 
      })
      
    }
    
    cat("Nr of sample :", n, "\n",
        "nu :", nu, "\n",
        "Nr of error (in 150 iter) :",Count.error )
    
    aic <- c(mean(df.AIC[,1]),mean(df.AIC[,2]))
    bic <- c(mean(df.BIC[,1]),mean(df.BIC[,2]))
    lrt <- mean(df.RLt[,1])
    
    
    temp <- cbind(temp, c(aic, bic ,lrt))
    colnames(temp)[length(temp)]<- paste("dof",nu, sep = "")
    file.name <- paste('Dim2_SampleNr', n, sep='')
    assign( file.name,  temp )
    
    write.csv(temp, paste("E:/Grouped T-copula/Output/Data/",file.name,".csv", sep = ""))
    
    
  }
  
}











###plot######
hist(data, prob = TRUE, breaks = 10, ylim = c(0,0.6),
     main = "Simulated t-distribution(v=3) data fit Gaussion vs t-distribution")
x <- seq(from=min(data), to=max(data), length.out=100)
lines(x, dnorm(x, paraG[1], paraG[2]), col = "red", lty=1)
lines(x, dt(x/paraTT[2], ncp=paraTT[1]/paraTT[2], df=paraTT[3]), col = "blue", lty=2)
lines(x, dt(x/paraT[1], ncp=0, df=paraT[2]), col = "green", lty=2)
legend("topleft", legend=c("Fit Gaussian", 'Fit t', 'Fit t, mean=0'),
       col=c("red",  "blue", "green"), lty = c(1,2,2), cex=0.8)


tt <- seq(0, 10, length.out = 21)
ncp <- seq(0, 6, length.out = 31)
ptn <- outer(tt, ncp, function(t, d) pt(t, df = 3, ncp = d))
t.tit <- "Non-central t - Probabilities"
image(tt, ncp, ptn, zlim = c(0,1), main = t.tit)
persp(tt, ncp, ptn, zlim = 0:1, 
      = 2, phi = 20, theta = 200, main = t.tit,
      xlab = "t", ylab = "non-centrality parameter",
      zlab = "Pr(T <= t)")

plot(function(x) dt(x, df = 3, ncp = 2), -3, 11, ylim = c(0, 0.32),
     main = "Non-central t - Density", yaxs = "i")




###Kailun######
fitTResult <- list()
for (i in 1: 100){
  dataSim <- rt(100, df = 3)
  fitT <- fitdistr(dataSim, "t",lower=c(-1, 0.5,3), start = list(m=mean(data),s=sd(data),df=3), method = "Nelder-Mead")
  fitTResult <- c(fitTResult, list(fitT$estimate))
}

count <- 0
for (i in 1:100){
  if (fitTResult[[i]][3] == 3){
    count <- count + 1
  }
}

