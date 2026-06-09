library(nvmix)
library(mvtnorm)
library(plot3D)
library(ggplot2)
library(ggExtra)
library(RColorBrewer)

##set parameters
d <- 2 # dimension of distribution
mu <- rep(0,d) # location: default at 0
rho <- 0.5 # correlation for scale matrix
sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(sigma) <- 1 # scale matrix 
dof <- 3
M <- 10000 # number of sampling 


### plot elliptical distributions ###########
library(distrEllipse)
x.points <- seq(-4,4,length.out=100)
y.points <- x.points

den.G <- matrix(0,nrow=100,ncol=100)
den.T <- matrix(0,nrow=100,ncol=100)
for (i in 1:100) {
  for (j in 1:100) {
    # den.G[i,j] <- dmvnorm(c(x.points[i],y.points[j]),
    #                       sigma =sigma, log = F)
    den.T[i,j] <- dmvt(c(x.points[i],y.points[j]),
                       sigma =sigma,df=dof, log = F)
  }
}

contour(x.points,y.points,den.G, col=2,lwd = 2, vfont=c("sans serif","bold"),
        labcex = 1.2,
        levels = c(0.01,0.02, 0.04, 0.06, 0.08,0.1,0.14,0.18),
        xlim=c(-2.5,2.5),
        ylim=c(-2.5,2.5),
        xlab = "X1",
        ylab = "X2",
        main = "Gaussian")
contour(x.points,y.points,den.T, col=2, lwd = 2, vfont=c("sans serif","bold"),
        labcex = 1.2,
        levels = c(0.01,0.02,0.04,0.06, 0.08,0.1,0.14,0.18),
        xlim=c(-2.5,2.5),
        ylim=c(-2.5,2.5),
        xlab = "X1",
        ylab = "X2",
        main = "Multi-t df=3")


### function for usage in outer function
fhat=function(x,y){
  u=cbind(x,y)
  v=numeric()
  v=dmvt(u, delta=mu, sigma =sigma*(dof-2)/(dof), df=dof, log = F)
  # v=dmvnorm(u,  sigma = sigma, log = F)
  return(v)
}

### use outer function
outer931=outer(x.points,y.points,fhat)

### 3d PDF plot
open3d()
persp3d(x.points, y.points, outer931,
        theta =35, phi = 35,
        zlim = c(0,0.6), 
        col="blue",
        xlab = "X1", 
        ylab = "X2",
        zlab = "density",
        front="line",back="fill",alpha=0.9,
        ticktype = "detailed",aspect=c(1.5,1.5,1.3))

box3d()# add a framework

