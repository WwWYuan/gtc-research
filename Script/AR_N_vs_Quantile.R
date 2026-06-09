library(nvmix)
library(copula)



# import Asymmetry.Ration function
source("./Script/Functions/AsymmetryRatio.R")

dof = c(2,9)
rho = 0.7
Sigma <- matrix(rep(rho, 4), nrow=2) 
diag(Sigma) <- 1 

quantile <- c(0.99, 0.95, 0.9, 0.85, 0.8, 0.75, 0.7, 0.65, 0.6, 0.5)
Nlist <- c(300, 500, 700, 800, 1000, 2000, 3000, 10000000)

AR <- matrix(nrow = length(Nlist),ncol = length(quantile))
colnames(AR) <- quantile
rownames(AR) <- Nlist


for (n in Nlist) {
  
  data <- rgStudentcopula(n, grouping=c(1,2), df = dof, scale = Sigma)
  
  for (q in quantile) {
    

    
    
    df1 <- data[data[,1]>q,]
    numerator <- NROW(df1[df1[,2]>df1[,1],]) 
    df2 <- data[data[,2]>q,]
    denominator <- NROW(df2[df2[,1]>df2[,2],])
    ar <- numerator/denominator

    AR[which(Nlist==n),which(quantile==q)] <- ar
  }
  
}

write.csv(AR, file = './Output/Data/AR_N_vs_Q.csv',row.names = TRUE, 
          col.names = TRUE)
  




write(paste('###########ff##################',toString(Sys.time()), 'tdc_ar ##############################'), 
      'output.txt', append = TRUE)
write.table(TDC, "output.txt", row.names=FALSE, col.names=FALSE, append = TRUE)
write.table(t(AR), "output.txt", row.names=FALSE, col.names=FALSE, append = TRUE)

