library(nvmix)
library(copula)


dim = 2 
grouping = seq(1,dim)
rho = 0.7 # correlation for scale matrix
Sigma <- matrix(rep(rho, dim*dim), nrow=dim) 
diag(Sigma) <- 1


n = 10000000
# n = 1000
alpha = 0.99
beta = 0.5

# a <- c(2,3)
# b <- c(2,10,50)
a <- c(2,3,4,5,8,10,12,15,20) # c(1,3,5,8,12,15,20)
b <- c(2:10,15,20,30,50)

AsymRatio_0.99 <- data.frame()
AsymRatio_0.50 <- data.frame()

for (i in a) {
  for (j in b){
    
    dof = c(i,j)
    data.gt <- rgStudentcopula(n, grouping=c(1,2), df = dof, scale = Sigma)
    colnames(data.gt) <- c('U1','U2')
    df1 <- data.gt[data.gt[,1]>alpha,]
    numerator <- nrow(df1[df1[,2]>df1[,1],]) 
    df2 <- data.gt[data.gt[,2]>alpha,]
    denominator <- nrow(df2[df2[,1]>df2[,2],])
    ar <- numerator/denominator
    
    AsymRatio_0.99 <- rbind(AsymRatio_0.99,c(dof,ar))
    
    df1 <- data.gt[data.gt[,1]>beta,]
    numerator <- nrow(df1[df1[,2]>df1[,1],]) 
    df2 <- data.gt[data.gt[,2]>beta,]
    denominator <- nrow(df2[df2[,1]>df2[,2],])
    ar <- numerator/denominator
    
    AsymRatio_0.50 <- rbind(AsymRatio_0.50,c(dof,ar))
    cat("Progress at:", format(Sys.time(), "%H:%M:%S"),", v1=", i,',v2=',j, ' done! ' ,'\n')
    
  }
  cat("dof1=", i,'done! ' ,'\n')
}

colnames(AsymRatio_0.99) <- c('dof1','dof2','AR_0.99')
write.csv(AsymRatio_0.99, paste("/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Asymmetry_Ratio_099_10mMC.csv", sep = ""))
colnames(AsymRatio_0.50) <- c('dof1','dof2','AR_0.50')
write.csv(AsymRatio_0.50, paste("/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Asymmetry_Ratio_050_10mMC.csv", sep = ""))