library(nvmix)
library(copula)
library(plot3D)
library(ggplot2)
library(MASS) #for fitdistr
library(lmtest) #for lrtest
library(FRAPO) #for tdc

dim = 2 
grouping = seq(1,dim)
rho = 0.5
Sigma = matrix(rep(rho, dim*dim),nrow=dim)
diag(Sigma) <- 1



a <- seq(1,20,by=0.5)
COR <- matrix(0, nrow = length(a), ncol = length(a))
TDC <- matrix(0, nrow = length(a), ncol = length(a))


for (i in seq(1,length(a)) ) {
  for (j in seq(i, length(a)) ){

      dof = c(a[i], a[j])
      
      tryCatch({
        cor <- corgnvmix(scale = Sigma, qmix = "inverse.gamma", df = dof, 
                         method = "kendall", groupings = c(1,2), verbose = TRUE)
      },
      error = function(e){
        cat(dof, "---ERROR :", conditionMessage(e), "\n")
      }
      )
      
      COR[i,j] <-  cor[2]     # correlation
      
      lambda <- lambda_gStudent(df = dof, scale = rho)
      TDC[i,j] <- lambda      # tail dependence coefficient parameters
      
  }
}



tri <- t(COR)
tri <- tri + COR
diag(tri) <- 1/3
colnames(tri) <- a
rownames(tri) <- a


tt <- t(TDC)
diag(tt) <- 0
tt <- tt + TDC
colnames(tt) <- a
rownames(tt) <- a



write.csv(tri, "E:/Grouped T-copula/Output/Data/COR_gt.csv", row.names = TRUE)
write.csv(tt, "E:/Grouped T-copula/Output/Data/TDC_gt.csv", row.names = TRUE)
tt <- read.csv("E:/Grouped T-copula/Output/Data/TDC_gt.csv",
               row.names = 1)


#plot the function 3d plot
open3d()
persp3d(a,a, tt,
        theta =35, phi = 35,
        col="blue",
        xlab = "U1 dof", 
        ylab = "U2 dof",
        zlab = "TDC",
        front="line",back="fill",alpha=0.9,
        ticktype = "detailed",aspect=c(1.5,1.5,1.3))


box3d()# add a framework


# diff line
# step1, step2, step3, step4, step5, step6, step8, step10
for (n in c(2,4,8,10,14)) {
  step <- n
  list <- c()
  start <- 1
  while (start+step < 40) {
    list <- c(list, tt[start, start+step])
    start <- start+1
  }
  listname <- paste0('step',step)
  assign( listname,  list )
}


# TDC of t copula
Tcopula_lambda = c()
for (dof_T in seq(1,30,0.1)){
  l = lambda_gStudent(df = dof_T, scale = rho)
  Tcopula_lambda = c(Tcopula_lambda, l)
}


plot( a[1:37], step2, pch = 19, col = "red", xlab = "dof1", ylab = "TDC")
lines(a[1:35], step4, pch = 17, col = "yellow", type = "b", lty = 2)
lines(a[1:31], step8, pch = 16, col = "green", type = "b", lty = 3)
lines(a[1:29], step10, pch = 18, col = "blue", type = "b", lty = 4)
lines(a[1:25], step14, pch = 20, col = "darkorange", type = "b", lty = 5)
lines(seq(1,20,0.1), Tcopula_lambda[1:191], pch = 10, col = 1, type = "b", lty = 6)
legend("topright", legend=c( "dof2=dof1+1", "dof2=dof1+2", "dof2=dof1+4", "dof2=dof1+5", 
                             "dof2=dof1+7", "T copula(dof2=dof1)"),
       col=c("red", "yellow", "green", "blue",'darkorange', 1), lty = 1:6, cex=0.8)

### try the function ##########################################
## comparison of kendall's tao
dof = c(3,20)

a <- corgnvmix(scale = Sigma, qmix = "inverse.gamma", df = dof, method = "kendall",
          groupings = c(1,2))
attributes(a) <- NULL
a <- matrix(a, nrow=dim)  # 0.8661640 0.3233131 0.3233131 0.8661640 dof(3,20)
                          # 1.0000000 0.3333333 0.3333333 1.0000000 dof(3,3)

data.gT <- rgStudentcopula(10000, grouping=grouping, df = dof, scale = Sigma)
b <- cor(data.gT, method="kendall")  # 1.0000000 0.3252744 0.3252744 1.0000000 dof(3,20)
                                     # 1.0000000 0.3288157 0.3288157 1.0000000 dof(3,3)

## comparison of TDC
a <- lambda_gStudent(df = dof, scale = rho)
attributes(a) <- NULL 
a   
# 0.3126402 dof(3,3)
# 0.01952093 dof(3,20)

data.gT <- rgStudentcopula(10000, grouping=grouping, df = dof, scale = Sigma)
b <- tdc(data.gT) #method don't matter
as.vector(b)
b 
# 0.3 dof(3,3)
# 0.17 dof(3,20)         

b <- seq(1,20)
c <- tt[b,b]
rownames(c) <- b
colnames(c) <- b
write.csv(c, "E:/Grouped T-copula/Output/Data/TDC_gt_integer.csv", row.names = TRUE)




### Script: SimuGT_gt_v_t: try to give a linear regression 

dof = c(3,10)

int <- coef[1]+dof[1]*coef[2]+dof[2]*coef[3]
int
lambda_gStudent(df = 5.4, scale = rho)
lambda_gStudent(df = dof, scale = rho)

corgnvmix(scale = Sigma, qmix = "inverse.gamma", df = dof, 
          method = "kendall", groupings = c(1,2), verbose = TRUE)



