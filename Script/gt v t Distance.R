library(readr) 
data <- read.csv("./Output/Dim2_SampleNr100.csv") 

library(nvmix)
library(copula)
library(MASS) 



dim = 2 
grouping = seq(1,dim)
rho = 0.7 # correlation for scale matrix
Sigma <- matrix(rep(rho, dim*dim), nrow=dim) 
diag(Sigma) <- 1  # scale matrix 
n = 100000

a <- c(1,3,5,8,12,15,20)
add <- c(1:12,20,50)

dof.comp <- data.frame()

### Simulation ########################################
for (i in a) {
  for (j in add){
    dof = c(i,i+j)
    data.gt <- rgStudentcopula(n, grouping=c(1,2), df = dof, scale = Sigma)
    
    fit.t <- fitStudent(data.gt,)
    
    ## take down the record
    dof.comp <- rbind(dof.comp, c(dof[1], dof[2], fit.t$df, fit.t$scale[1,2]))
    print(paste("dof(",dof[1],",",dof[2],") is done"))
    
  }  
}

cat("Nr of sample :", n, ", FINISH")


colnames(dof.comp) <- c("F_dof1","F_dof2","fitT_dof", "fitT_rho")

# save the file
file.name <- "gtFitTNrSample=100,000"
assign( file.name,  dof.comp )

write.csv(dof.comp, paste("E:/Grouped T-copula/Output/Data/gt v t experiment/",file.name,".csv", sep = ""))



###  Try CVM distance ########################################
library(twosamples) # Cramer-von Mises distance
library(goftest) # distribution of cvm test:: qCvM


gt <- function(upper){
  return(dgStudentcopula(upper, df=dof ,groupings = grouping , scale = Sigma)) 
}

t <- function(upper, dof_T){
  return(dStudentcopula(upper, df = dof_T, scale = Sigma))
}

# Script: "SimuGT_gt_V_t.R"
# From simulation, linear regression coeffients: dof_T ~ gt_dof1+gt_dof2
# (Intercept)      F_dof1      F_dof2 
# 0.003311151 0.725188928 0.349237901 

A <- data.frame() # DO NOT CHANGE
a <- c(8,12,20)
add <- 1:10
evalPoints <- as.matrix(expand.grid(seq(0.01,0.99,by=0.01), seq(0.01,0.99,by=0.01)))

for (i in a) {
  for (j in add){
    df <- data.frame()
    dof = c(i,i+j)
    
    int <- coef[1]+dof[1]*coef[2]+dof[2]*coef[3]
    try.interval <- seq(as.integer(int-1),as.integer(int+1),0.1)
    
    for (row in 1:nrow(evalPoints)){
      list <- gt(evalPoints[row,])
      for (dof_T in try.interval){
        list <- c(list,t(evalPoints[row,],dof_T))
      }
      df <- rbind(df,list)
    }
    
    colname.T <- paste0("t",try.interval)
    colnames(df) <- c(paste0("gt",dof[1],'_',dof[2]), colname.T)
    
    cvm.dis <- c()
    for (irow in 2:ncol(df)){
      test <- cvm_stat(df[,irow],df[,1])
      cvm.dis <- c(cvm.dis,test)
    }
    df <- rbind(cvm.dis,  df)
    
    rownames(df) <- c('cvm_StatValue',seq(1,nrow(df)-1))
    write.csv(df, paste0("E:/Grouped T-copula/Output/Data/gt&t_pdf_cvm",
                         dof[1],"_",dof[2],".csv"), row.names = TRUE)
    
    minT <- which.min(cvm.dis)
    A <- rbind(A,c(dof[1],dof[2],try.interval[minT],cvm.dis[minT],0))
    cat("Nr of sample :", n, "\n",
        "dof :", dof, "\n",
        "Done!" , "\n")
  }
}

colnames(A) <- c('gt_dof1','gt_dof2','t_dof','distance','p_Value')
write.csv(A, "E:/Grouped T-copula/Output/Data/gt&t_min_cvm.csv", row.names = TRUE)
A <- read.csv("E:/Grouped T-copula/Output/Data/gt&t_min_cvm.csv", row.names = 1)

lmModel <- lm(t_dof~gt_dof1+gt_dof2, data=A)
coef <- lmModel$coefficients

## plot as a trend
plot(as.numeric(rownames(A)), A$gt_dof1, col="red", pch=13,
     ylim=c(0,30))
plot(as.numeric(rownames(A)),A$gt_dof2, col="red", pch=13)
plot(as.numeric(rownames(A)),A$t_dof, col="green", pch=13)
# lines(as.numeric(rownames(A)), coef[1]+coef[2]*A$gt_dof1+coef[3]*A$gt_dof2)
title('Grouped-t copula and the closest t copula (CVM distance)')

## the X stick label is wrong 
library(ggplot2)
newX <- c(paste0('0',A$gt_dof1[1:10]),A$gt_dof1[11:80])
B <- data.frame('X'=c(rownames(A),rownames(A),rownames(A)), 'Y'=c(A$gt_dof1,A$gt_dof2,A$t_dof), 
                'group'=c(rep('gt_dof1',nrow(A)),rep('gt_dof2',nrow(A)),rep('t_dof',nrow(A))))
ggplot(B, aes(x=X,y=Y,color=group)) +
  geom_point()

library(scatterplot3d)
with(A, {
  s3d <- scatterplot3d(gt_dof1, gt_dof2, distance,        # x y and z axis
                       color="blue", pch=19,        # filled blue circles
                       type="h",                    # vertical lines to the x-y plane
                       main="Grouped-t copula and its closest t copula" )
                       # xlab="Displacement (cu. in.)",
                       # ylab="Weight (lb/1000)",
                       # zlab="Miles/(US) Gallon")
  s3d.coords <- s3d$xyz.convert(gt_dof1, gt_dof2, distance) # convert 3D coords to 2D projection
  text(s3d.coords$x, s3d.coords$y,             # x and y coordinates
       labels=t_dof,               # text to plot
       cex=.5, pos=4)           # shrink text 50% and place to right of points)
})

### for revise ################################################
dof <- c(1,3)
df <- read.csv(paste0("E:/Grouped T-copula/Output/Data/gt&t_pdf_cvm",
                      dof[1],"_",dof[2],".csv"), row.names = 1)
df <- df[-c(1,2),]
cvm.dis <- c()
cvm.pvalue <- c()
for (irow in 2:ncol(df)){
  test <- cvm_test(df[,irow],df[,1])
  cvm.dis <- c(cvm.dis,test[1])
  cvm.pvalue <- c(cvm.pvalue, test[2])
}
df <- rbind(cvm.dis, cvm.pvalue, df)
rownames(df) <- c('cvm_StatValue','cvm_PValue',seq(1,nrow(df)-2))
write.csv(df, paste0("E:/Grouped T-copula/Output/Data/gt&t_pdf_cvm",
                     dof[1],"_",dof[2],".csv"), row.names = TRUE)

minT <- which.min(cvm.dis)
int <- as.integer((dof[1]+dof[2])/2)
try.interval <- seq(int,int+1,0.1)
A <- rbind(A,c(dof[1],dof[2],try.interval[minT],cvm.dis[minT],cvm.pvalue[minT]))






persp3d(x,y, outer931,
        theta =35, phi = 35,
        col="blue",
        xlab = paste("U1 dof=", toString(dof[1])), 
        ylab = paste("U2 dof=", toString(dof[2])),
        zlab = paste("c(u1, u2) rho=", toString(rho)),
        front="line",back="fill",alpha=0.9,
        ticktype = "detailed",aspect=c(1.5,1.5,1.3))
library(rgl)
open3d()
persp3d(seq(0.01,1,by=0.01), seq(0.01,1,by=0.01), matrix(df$gt,nrow=100,ncol=100),
        theta = -30, phi = 30, shade = 0.1,
        ticktype = "detailed",
        aspect=c(1.5,1.5,1.3),
        col = 'blue',
        clim = c(0,1),  #set colorbar range
        zlim = c(0,1),
        xlab = "U1 ",
        ylab = "U2 ", zlab = "Culmulative density",
        front="line",back="fill",alpha=0.9
)
persp3d(seq(0.01,1,by=0.01), seq(0.01,1,by=0.01), matrix(df[,5],nrow=100,ncol=100), 
        theta = -30, phi = 30, shade = 0.1,
        ticktype = "detailed",
        aspect=c(1.5,1.5,1.3),
        col = 'red', 
        clim = c(0,1),  #set colorbar range
        zlim = c(0,1),
        xlab = "U1 ",  
        ylab = "U2 ", zlab = "Culmulative density",
        front="line",back="fill",alpha=0.9
)
box3d()# add a framework





### Distance ####################################################
# dof_T  WANTED
library(cubature) # For integral
adaptIntegrate()


gt <- function(upper){
  return(pgStudentcopula(upper,df=dof ,groupings = grouping , scale = Sigma)) 
}
  
t <- function(upper, dof_T){
  return(pStudentcopula(upper, df = dof_T, scale = Sigma))
}

diff <- function(upper, dof_T){
  a <- gt(upper)-t(upper, dof_T)
  return(abs(a))
}

Integration <- function(dof_T){
  b <- integrate( function(y){
    sapply(y, function(y){ 
      integrate(function(x) {
        sapply(x, function(x) diff(c(x,y),dof_T = dof_T) ) }, 0,1)$value 
    })
  }, 0,1)
  return(b)
}

o = optimize(Integration, interval=c(dof[1], dof[2]))


### Kullback-Leibler ###########################################################


diff <- function(upper, dof_T){
  dgt <- dgStudentcopula(upper,groupings = grouping ,df=dof , scale = Sigma)
  dt <- dStudentcopula(upper, df = dof_T, scale = Sigma, log = FALSE)
  a <- log(dt)-log(dgt)
  return(a*dt)
}


Integration <- function(dof_T){
  b <- integrate( function(y){
    sapply(y, function(y){ 
      integrate(function(x) {
        sapply(x, function(x) diff(c(x,y),dof_T ) ) }, 0,1, subdivisions = 50, 
        stop.on.error=FALSE)$value 
    })
  }, 0,1, subdivisions = 50)
  return(b)
}

Integration(15)

o = optimize(Integration, interval=c(dof[1], dof[2]))



