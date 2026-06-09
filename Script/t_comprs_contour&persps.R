library(copula)
library(nvmix)
library(rgl)
library(RColorBrewer)
library(mvtnorm)
library(plot3D)
library(ggplot2)
library(ggExtra)



d <- 2 # dimension 
mu <- rep(0,d) # location
rho <- 0.5 
Sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(Sigma) <- 1 # scale matrix 
dof <- 8
M <- 10000 # number of sampling


# 3D density plot of t copula

ng=33 # number of grid
x=seq(0,1,length.out=ng)  # grid elements
y=seq(0,1,length.out=ng)



### function for usage in outer function
fhat=function(x,y){
  u=cbind(x,y)
  v=numeric()
  v=dStudentcopula(u, df = dof,
                   scale=Sigma, log = F)
  return(v)
}

### use outer function
outer931=outer(x,y,fhat)

mycols <- colorRampPalette(c("blue", "green", "yellow", "red")) 

persp3D(x, y, outer931, 
        theta = -30, phi = 30, expand = 0.8, shade = 0.1, 
        ticktype = "detailed",
        aspect=c(1.5,1.5,1.3),
        col = mycols(256), clim = c(0,4.5), # set colorbar range
        zlim = c(0,6),
        xlab = "U1 ",  
        ylab = "U2 ", zlab = "C(U1,U2)",
        main = paste("Density plot of t-copula, rho=",toString(rho),", dof=",toString(dof))
)



# density contour of t-copula
x <- seq(0,1,length.out=100)
y <- x

z <- matrix(0,nrow=100,ncol=100)
for (i in 1:100) {             # byrow=False
  for (j in 1:100) {
    z[i,j] <- dStudentcopula(c(x[i],y[j]), df = dof,
                   scale=Sigma, log = F)
  }
}

contour(z,  col=2,
        levels = seq(0.2,6,by=0.1),
        xlim = c(0,1),
        ylim = c(0,1),
        xlab = paste("U1"), 
        ylab = paste("U2"),
        main = "Density contour of t copula rho=0.5, dof=8"
)
