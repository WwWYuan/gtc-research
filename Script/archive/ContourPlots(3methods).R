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




###for t-copula################################

plotData <- expand.grid(X1 = x.points, X2 = y.points)
plotData$den <- as.vector(z.log)

m <- ggplot(plotData, aes(X1,X2,z=den))

m + geom_contour_filled(bins = 33) +
   geom_contour(color = "red", bins = 33) +
  xlab(paste("U1 dof=", toString(dof)))+
  ylab(paste("U1 dof=", toString(dof)))

m + geom_contour(bins = 33, aes(colour = after_stat(level)))


# dgnimix Gaussian
z.log.g <- matrix(0,nrow=100,ncol=100)
qmix <- function(u) {rep(1, length(u))} # for Gaussian copula


fhat=function(x,y){
  u=cbind(x,y)
  v=numeric()
  # v=dStudentcopula(u,
  #                  scale =sigma, df=3, log = T)
  v=dnvmixcopula(u, 
          qmix = "constant",
          groupings = c(1,1),
          scale =Sigma,  log = F)
  return(v)
}

fhat_T = function(x,y){
  u=cbind(x,y)
  v=numeric()
  v=dStudentcopula(u,
                   scale =Sigma, df=1, log = F)
  return(v)
}


### use outer function
outer.dgnvmix.copula = outer(x.points,y.points,fhat)
outer.dStudent.copula = outer(x.points,y.points,fhat_T)

contour(outer.dgnvmix.copula, nlevels = 33, col=2,
        xlim = c(0,1),
        ylim = c(0,1),
        xlab = paste("X1"), 
        ylab = paste("X2"),
        main = paste("Log-density contour plot of Gaussian copula, rho=",toString(rho)
        )
        )

contour(outer.dStudent.copula, nlevels = 60, col=2,
        xlim = c(0,1),
        ylim = c(0,1),
        xlab = paste("X1"), 
        ylab = paste("X2"),
        main = paste("Density contour of Student t-copula, rho=",toString(rho)
        )
)











###plot density contour with dmvt #######################
x.points <- seq(-20,20,length.out=100)
y.points <- x.points
z <- matrix(0,nrow=100,ncol=100)
for (i in 1:100) {             # byrow=False
  for (j in 1:100) {
    z[i,j] <- dmvt(c(x.points[i],y.points[j]),
                   delta = mu,sigma=sigma, df=dof, log = F)
  }
}

contour(x.points,y.points,z, nlevels = 33,col=2,
        xlim = c(-20,20),
        ylim = c(-20,20),
        xlab = paste("X1"), 
        ylab = paste("X2"),
        main = paste("Contour plot of multivatiate-t distribution, df=",toString(df),", rho=",toString(rho)
        )
)








### plot elliptical distributions ###########
library(distrEllipse)
x.points <- seq(-4,4,length.out=100)
y.points <- x.points

den.G <- matrix(0,nrow=100,ncol=100)
den.T <- matrix(0,nrow=100,ncol=100)
for (i in 1:100) {
  for (j in 1:100) {
    den.G[i,j] <- dmvnorm(c(x.points[i],y.points[j]),
                                 sigma =sigma, log = F)
    den.T[i,j] <- dmvt(c(x.points[i],y.points[j]),
                          sigma =sigma*(dof-2)/(dof),df=dof, log = F)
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



### archieve: 3 method of plot contour&density ######

library(kdecopula)
library(VineCopula)
library(MASS)
range <- c(-5,5) #range of simulated data
ng <- 33 #number of grids
sigma <- matrix(c(3,1,1,1) ,nrow=2) #scale matrix
df <- 3

##another method
evalPoints1 <- seq(range[1], range[2], length.out = ng)
evalPoints2 <- seq(range[1], range[2], length.out = ng)
evalPoints <- as.matrix(expand.grid(evalPoints1, evalPoints2))

testData <- rmvt(1000, sigma=sigma, df = df, delta = mu)
testData <- rStudentcopula(1000, scale=sigma, df = df)

t.density <- kde2d(testData[,1], testData[,2], n=33)$z
plotData1 <- expand.grid(xobs = evalPoints1, yobs = evalPoints2)
plotData1$zobs <- array(t.density) #* dt(plotData1$xobs, df=df.X1) * dt(plotData1$yobs, df=df.X2)


plotObj <- ggplot() +
  geom_contour(data = plotData1, aes(x = xobs, y = yobs, z = zobs) , color = "black") +
  xlim(c(-3.5,3.5)) + ylim(-3.5,3.5) + 
  xlab(expression(X[3])) + ylab(expression(X[4])) +
  theme(axis.title = element_text(size = 10), plot.title = element_text(size = 15),
        axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8),
        legend.position = "right", legend.justification = "right",
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black"))

plotObj





## a third method
library(MASS)
library(rgl)

d = 2
M = 10000
mu <- rep(0,d)                        
Sigma <- matrix(c(1, 0.5, 0.5, 1), d)
df = 3
bivn <- rStudentcopula(M, scale = Sigma, df = df )  
head(bivn)

# 3D plot
t.kde <- kde2d(bivn[,1], bivn[,2], n = 100)   # from MASS package
col2 <- heat.colors(length(t.kde$z))[rank(t.kde$z)]
persp3d(x=t.kde, col = col2) #3D rotatable plot


# contour bands and contour lines

myPalette <- colorRampPalette(rev(brewer.pal(11, "Spectral"))) #set palette
sc <- scale_colour_gradientn(colours = myPalette(100), limits=c(1, 8)) #fix the range of colors

ggplot(subset(mtcars, am==0), aes(x=wt, y=mpg, colour=carb)) + 
  geom_point(size=6) + sc

dataPlot <- data.frame(bivn)
m <- ggplot(df, aes(x = X1, y = X2)) +
  geom_point(color="white", size=0.01) +
  xlim(0,1) +
  ylim(0,1)

m + geom_density_2d_filled(alpha = 0.5) +
  geom_density_2d(size = 0.25, colour = "black")+
  coord_fixed()

# classic plot :
p <- ggplot(mtcars, aes(x=wt, y=mpg, color=cyl, size=cyl)) +
  geom_point() +
  theme(legend.position="none")


### self construct aligned subplots ###############################
library("cowplot")

# Set up scatterplot
scatterplot <- ggplot(dataPlot, aes(X1, X2)) +
  geom_point(size = 0.01, alpha = 0.6) +
  # guides(color = FALSE) +
  theme(plot.margin = margin())+
  xlim(-5,5) +
  ylim(-5,5)


# Define marginal histogram
marginal_distribution <- function(x, var) {
  ggplot(x, aes(var)) +
    # geom_histogram(bins = 30, alpha = 0.4, position = "identity") +
    geom_density(alpha = 0.4, size = 0.1) +
    # guides(fill = FALSE) +
    theme_void() +
    theme(plot.margin = margin())
}

# Set up marginal histograms
x_hist <- marginal_distribution(dataPlot, "X1")
y_hist <- marginal_distribution(dataPlot, "X2") + coord_flip()

# Align histograms with scatterplot
aligned_x_hist <- align_plots(x_hist, scatterplot, align = "v")[[1]]
aligned_y_hist <- align_plots(y_hist, scatterplot, align = "h")[[1]]

# Set up 2D-density plot
contour_plot <- ggplot(dataPlot, aes(x = X1, y = X2)) +
  stat_density_2d(aes(alpha = ..piece..)) +
  # guides(color = FALSE, alpha = FALSE) +
  theme(plot.margin = margin())

# Arrange plots
plot_grid(
  aligned_x_hist
  , NULL
  , contour_plot
  , aligned_y_hist
  , ncol = 2
  , nrow = 2
  , rel_heights = c(0.2, 1)
  , rel_widths = c(1, 0.2)
)








### plot  density contour with rmvt+contour###############

M=10000 # number of Monte Carlo simulation
rho=.5 # single parameter in correlation matrix of the 3-dimensional Gaussian copula
P <- matrix(c(1,rho,rho,1),ncol = d)
dof=c(1,40)
###simuluation
U <- rmvt(M,
          sigma =sigma*(dof-2)/(dof),df=dof)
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

## scatter plot and contour
plot(u1,u2, xlab="u1", ylab="u2", pch=19, cex=.1,col=1)
### Kailun - Package: kdecop#################
library(ggplot2)
library(gridExtra)

evalPoints1 <- pnorm(seq(range(testData[,1])[1], range(testData[,1])[2], length.out = 30))
evalPoints2 <- pnorm(seq(range(testData[,1])[1], range(testData[,1])[2], length.out = 30))
evalPoints <- as.matrix(expand.grid(evalPoints1, evalPoints2))

empCopObs <- kdecop(pobs(testData[,c(3,4)]))
plotData1 <- expand.grid(xobs = qnorm(evalPoints1), yobs = qnorm(evalPoints2))
plotData1$zobs <- dkdecop(evalPoints, empCopObs) * dnorm(plotData1$xobs) * dnorm(plotData1$yobs)

empCopVine <- bicop(pobsData[,c(3,4)], family_set = "parametric")
plotData2 <- expand.grid(xobs = qnorm(evalPoints1), yobs = qnorm(evalPoints2))
plotData2$zobs <- dbicop(evalPoints, empCopVine) * dnorm(plotData2$xobs) * dnorm(plotData2$yobs)

empCopMice <- kdecop(allMiceData[,c(3,4)])
plotData3 <- expand.grid(xobs = qnorm(evalPoints1), yobs = qnorm(evalPoints2))
plotData3$zobs <- dkdecop(evalPoints, empCopMice) * dnorm(plotData3$xobs) * dnorm(plotData3$yobs)

plotObj <- ggplot() +
  geom_contour(data = plotData1, aes(x = xobs, y = yobs, z = zobs), breaks = c(0.01, 0.025, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5), color = "black") +
  geom_contour(data = plotData2, aes(x = xobs, y = yobs, z = zobs), breaks = c(0.01, 0.025, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5), color = "red") +
  geom_contour(data = plotData3, aes(x = xobs, y = yobs, z = zobs), breaks = c(0.01, 0.025, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5), color = "blue") +
  xlim(c(-4,4)) + ylim(-4,4) + 
  xlab(expression(X[3])) + ylab(expression(X[4])) +
  theme(axis.title = element_text(size = 10), plot.title = element_text(size = 15),
        axis.text.x = element_text(size = 8), axis.text.y = element_text(size = 8),
        legend.position = "right", legend.justification = "right",
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black"))