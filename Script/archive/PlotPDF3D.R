library(copula)
library(nvmix)
library(rgl)

###pdf grouped t-copula #############################

dim=2 # dimension 
rho=.5 # correlation matrix of the 2-dimensional Gaussian copula
Sigma <- matrix(c(1,rho,rho,1),ncol = dim)


ng=33 # number of grid
x=seq(0,1,length.out=ng)  # grid elements
y=seq(0,1,length.out=ng)



for (k in c(9,15,20,40)){
  dof = c(3,3)
  
  ### function for usage in outer function
  fhat=function(x,y){
    u=cbind(x,y)
    v=numeric()
    v=dgStudentcopula(u, groupings = rep(1,dim), df=dof, scale = Sigma,
                      verbose = TRUE, log = FALSE)
    return(v)
  }
  
  ### use outer function
  outer931=outer(x,y,fhat)
  
  ### 3d PDF plot
  open3d()
  persp3d(x,y, outer931,
          theta =35, phi = 35,
          col="blue",
          xlab = paste("U1 dof=", toString(dof[1])), 
          ylab = paste("U2 dof=", toString(dof[2])),
          zlab = paste("c(u1, u2) rho=", toString(rho)),
          front="line",back="fill",alpha=0.9,
          ticktype = "detailed",aspect=c(1.5,1.5,1.3))
  
  box3d()# add a framework
  
  
}


persp3D(x, y, outer931, 
        theta = -30, phi = 30, expand = 0.8, shade = 0.1, 
        ticktype = "detailed",
        aspect=c(1.5,1.5,1.3),
        xlab = paste("U1 dof=", toString(dof[1])), 
        ylab = paste("U2 dof=", toString(dof[2])), zlab = "C(U1,U2)",
        main = paste("Density of 2-dim t copula, dof=[",toString(dof),"], rho=",toString(rho))
)



#--------------------------- scatter plot & countour
M=100000 # number of Monte Carlo simulation
rho=.5 # single parameter in correlation matrix of the 3-dimensional Gaussian copula
P <- matrix(c(1,rho,rho,1),ncol = d)
dof=c(1,40)
###simuluation
U <- rgStudentcopula(M, groupings = groupings, df = dof, scale = P)
u1=U[,1]
u2=U[,2]

ng=33 # number of grid
x=seq(0,1,length.out=ng)  # grid elements
y=seq(0,1,length.out=ng)

fhat=function(x,y){
  u=cbind(x,y)
  v=numeric()
  v=dgStudentcopula(u, groupings = 1:d, df=dof, scale = P,
                    verbose = TRUE, log = FALSE)
  return(v)
}

### use outer function
outer931=outer(x,y,fhat)


### scatter plot and contour
plot(u1,u2,
     xlab = paste("U1 dof=", toString(dof[1])), 
     ylab = paste("U2 dof=", toString(dof[2])),
     pch=19, cex=.1,col="white",
     main = paste("Contour of 2-dim grouped T-coupula, dof=(",toString(dof),"), rho=",toString(rho)))
contour(outer931, drawlabels=T, nlevels=33, col=2, 
        add=TRUE,cex=10)

### scatter plot and contour
plot(u1,u2, xlab="u1", ylab="u2", pch=19, cex=.1,col=1)



###pdf t dim=3################
#--------------------------- density

d=3 # dimension of the t copula
groupings=c(1,2,3)
dof=c(1,3,8)
rho12=.5 # single parameter in correlation matrix of the 3-dimensional Gaussian copula
rho13=.5
rho23=.5
P <- matrix(c(1,rho12,rho13,,rho,1),ncol = d)

ng=66 # number of grid
x=seq(0,1,length.out=ng)  # grid elements
y=seq(0,1,length.out=ng)

fhat=function(x,y){
  u=cbind(x,y)
  v=numeric()
  v=dgStudentcopula(u, groupings = groupings, df=dof, scale = P,
                    verbose = TRUE, log = FALSE)
  return(v)
}

### use outer function
outer931=outer(x,y,fhat)

### 3d PDF plot
open3d()
persp3d(x,y, outer931,
        theta =35, phi = 35,
        col="blue",
        xlab = paste("U1 dof=", toString(dof[1])), 
        ylab = paste("U2 dof=", toString(dof[2])),
        zlab = paste("c(u1, u2) rho=", toString(rho)),
        front="line",back="fill",alpha=0.9,
        ticktype = "detailed",aspect=c(1.5,1.5,1.3))

box3d()# add a framework

#--------------------------- scatter plot
M=10000 # number of Monte Carlo simulation
d=3 # dimension of the Gaussian copula
groupings=c(1,2,3)
dof=c(1,3,8)
rho12=.5 # single parameter in correlation matrix of the 3-dimensional Gaussian copula
rho13=.5
rho23=.5
P <- matrix(0.5,ncol = d,nrow=d)
diag(P) <- 1
U <- rgStudentcopula(M, groupings = 1:3, df=dof, scale = P,
                     method="sobol") 
u1=U[,1]
u2=U[,2]
u3=U[,3]

plot3d(u1, u2, u3,col=4, size=.2, type='s',
       xlab = paste("U1 dof=", toString(dof[1])), 
       ylab = paste("U2 dof=", toString(dof[2])),
       zlab = paste("U3 dof=", toString(dof[3]))) # draw plot
