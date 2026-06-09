

M= 10000 # number of Monte Carlo simulation
d = 2
rho=.5 
P <- matrix(rep(rho,d*d), nrow=d) 
diag(P) <- 1
dof=3
# P <- diag(d)
# P[lower.tri(P)] <- rho
# P[upper.tri(P)] <- rho



###simuluation
U <- rmvt(M, delta = rep(0, d), sigma = P, df = dof)
u1=U[,1]
u2=U[,2]
ng=33 # number of grid

x=seq(0,1,length.out=ng)  # grid elements
y=seq(0,1,length.out=ng)

fhat=function(x,y){
  u=cbind(x,y)
  v=numeric()
  v=dmvt(u, delta = rep(0,d), sigma = diag(d), df = dof)
  return(v)
}

### use outer function
outer931=outer(x,y,fhat)

plot(u1,u2,
     # xlab = paste("U1 dof=", toString(dof[1])), 
     # ylab = paste("U2 dof=", toString(dof[2])),
     pch=19, cex=.1,col="white",
     xlim = c(0,1),
     ylim = c(0,1),
     main = paste("Contour of 2-dim grouped T-coupula, dof=(",toString(dof),"), rho=",toString(rho)))
contour(outer931, drawlabels=T, nlevels=33, col=2, 
        add=TRUE,cex=10)


dmvt(c(u[20,]), delta = rep(0, d), sigma = diag(p), df = dof)



library(MASS)
library(rgl)
library(ggplot2)
M = 10000
mu <- c(0,0)                        
Sigma <- matrix(c(1, 0.5, 0.5, 1), 2)
dof = 3
bivn <- rmvt(M, delta = mu, sigma = Sigma, df = dof )  
head(bivn)

# 3D plot
t.kde <- kde2d(U[,1], U[,2], n = 100)   # from MASS package
col2 <- heat.colors(length(t.kde$z))[rank(t.kde$z)]
persp3d(x=t.kde, col = col2)




