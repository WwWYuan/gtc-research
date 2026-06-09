library(copula)
library(nvmix)
library(rgl)
library(RColorBrewer)
library(mvtnorm)
library(plot3D)
library(ggplot2)
library(ggExtra)
library(colorspace)





ng=100 # number of grid
x=seq(0,1,length.out=ng)  # grid elements
y=seq(0,1,length.out=ng)
mycols <- colorRampPalette(c("blue", "green", "yellow", "red")) 
## function for usage in outer function
fhat=function(x,y){
  u=cbind(x,y)
  v=numeric()
  v=dgStudentcopula(u, groupings = grouping, df = dof,
                    scale=Sigma, log = F)
  return(v)
}
fhat.T=function(x,y){
  u=cbind(x,y)
  v=numeric()
  v=dgStudentcopula(u, groupings = c(1,1), df = dof_T,
                    scale=Sigma, log = F)
  return(v)
}




dim <- 2 # dimension 
rho <- 0.5 
Sigma <- matrix(rep(rho, dim*dim), nrow=dim) 
diag(Sigma) <- 1 # scale matrix 
dof <- c(3,10)
dof_T <- 3

### use outer function
# ng=100
outer3.10.05=outer(x,y,fhat)
outer3.3.05=outer(x,y,fhat)

outer3.10.05=outer(x,y,fhat)
outer.T3.05=outer(x,y,fhat.T)



# density difference contour of gt-copula
contour(outer3.40.05-outer3.3.05,  col = hcl.colors(22, "viridis"), 
        vfont=c("sans serif","bold"),
        labcex = 0.8,
        levels = seq(-1,1,by=0.1),
        xlim = c(0,1),
        ylim = c(0,1),
        xlab = paste("U1"), 
        ylab = paste("U2")
)

# density contour of gt-copula
contour(outer3.10.05-outer.T5_8.05,  col = 2, 
        vfont=c("sans serif","bold"),
        labcex = 0.8,
        levels = seq(0.1,6,by=0.1),
        xlim = c(0,1),
        ylim = c(0,1),
        xlab = paste("U1"), 
        ylab = paste("U2")
)


# density contour of gt-copula
 persp3D(x, y, outer3.10.05-outer.T3.05, 
        theta = -30, phi = 30, expand = 0.8, shade = 0.1,
        ticktype = "detailed",
        aspect=c(1.5,1.5,1.3),
        col = mycols(256), 
        clim = c(-5,1),  #set colorbar range
        zlim = c(-5,1),
        xlab = "U1 ",  
        ylab = "U2 ", zlab = "Difference",
        # front="line",back="fill",alpha=0.9,
        main = "Density difference gt(v=(3,10),0.5)-t(v=3,0.5)"
)


 cor <- corgnvmix(scale = Sigma, qmix = "inverse.gamma", df = dof, 
                  method = "kendall", groupings = c(1,2), verbose = TRUE)
 
 lambda <- lambda_gStudent(df = dof, scale = rho)
 
# Kendall's tau gt(3,10,0.5)
 corgnvmix(scale = Sigma, qmix = "inverse.gamma", df = c(3,10), 
           method = "kendall", groupings = c(1,2), verbose = TRUE)
 corgnvmix(scale = Sigma, qmix = "inverse.gamma", df = 5.8, 
           method = "kendall", groupings = c(1,1), verbose = TRUE)
 
 lambda_gStudent(df = c(3,10), scale = rho)


Tcopula_lambda = c()
for (dof_T in seq(1,30,0.1)){
  l = lambda_gStudent(df = dof_T, scale = rho)
  Tcopula_lambda = c(Tcopula_lambda, l)
}

plot( seq(1,30,0.1), Tcopula_lambda, pch = 1, col = "blue", xlab = "T copula dof", ylab = "TDC")
 
 