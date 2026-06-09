'''
In this script, I try to explore the visualization of higher 
dimension, for example 7 dimension.
1. Parraleel coordinates plot 
2. Heatmap for the Kendall tau , TDC, AR 
3. Pairwise scatterplot 
4. 3D surface contour 
'''

library(copula)
library(nvmix)
library(rgl)
library(RColorBrewer)
library(mvtnorm)
library(plot3D)
library(ggplot2)
library(MASS) # Parallel Coordinates PLot


d <- 7 # dimension 
mu <- rep(0,d) # location
rho <- 0.5
Sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(Sigma) <- 1 # scale matrix 
dof <- 7
M <- 1000000 # number of sampling


data <- rgStudentcopula(n=M, df = c(2,5,10,30), grouping = c(1,1,2,2,3,3,4), 
                       scale=Sigma)
colnames(data) 

#############################################
# Draw a parallel coordinates plot##########
#############################################
parcoord(data[1:200,], 
         col = 'blue', # Color by species
         var.label = TRUE,               # Show variable names
         main = "Parallel Coordinates Plot of GTC")
legend("topright", legend = levels(colnames(data)), col = 1:3, lty = 1)



#############################################
### Plot Kendall's tau,TDC,AR heatmap ###########
#############################################




a <- c(2,2,5,5,10,10,30)
COR <- matrix(0, nrow = length(a), ncol = length(a))
TDC <- matrix(0, nrow = length(a), ncol = length(a))

for (i in seq(1,length(a)) ) {
  for (j in seq(i, length(a)) ){
    
    dof = c(a[i], a[j])
    
    cor <- corgnvmix(scale = 0.7, qmix = "inverse.gamma", df = dof, 
                     method = "kendall", groupings = c(1,2), verbose = TRUE)
    COR[i,j] <- cor
    lambda <- lambda_gStudent(df = dof, scale = 0.7)
    TDC[i,j] <- lambda      # tail dependence coefficient parameters
    
  }
}
tt <- t(TDC)
diag(tt) <- 0
TDC <- tt + TDC
rownames(TDC) <- paste("dof", a)
colnames(TDC) <- paste("dof", a)
tt <- t(COR)
diag(tt) <- 0
COR <- tt + COR
rownames(COR) <- paste("dof", a)
colnames(COR) <- paste("dof", a)



COR <- cor(data, method="kendall")
heatmap(TDC, 
        main = "TDC Heatmap",   # Title
        col = topo.colors(256),   # Color palette
        scale = "row",            # Scale rows to have mean 0, sd 1
        margins = c(5, 5)) 

### looks good for theoretical TDC ########3
heatmap(COR, 
        main = "COR Heatmap",   # Title
        col = topo.colors(256),   # Color palette
        scale = "row",            # Scale rows to have mean 0, sd 1
        margins = c(5, 5)) 



#############################################
### 3D density plot of t copula ##########
#############################################


library(plotly)
## copula setting
d <- 3 # dimension 
mu <- rep(0,d) # location
rho <- 0.7
Sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(Sigma) <- 1 # scale matrix 


# ng=33 # number of grid
# x=seq(0,1,length.out=ng)  
# y=seq(0,1,length.out=ng)
# z=seq(0,1,length.out=ng)
# # Generate grid points for the density surface
# grid_points <- expand.grid(x,y,z)
# grid_points <- as.matrix(grid_points)
# density_surface <- dStudentcopula(grid_points, df = 3,
#                                   scale=Sigma, log = F)

data <- rStudentcopula(n=M,  df=3, scale = Sigma)
install.packages("ks")
library(ks)

# Perform kernel density estimation
kde_3d <- kde(x = data)
‘kernlab’, ‘mclust’

# Extract density grid
x_grid <- kde_3d$eval.points[[1]]
y_grid <- kde_3d$eval.points[[2]]
z_grid <- kde_3d$eval.points[[3]]
density_values <- kde_3d$estimate

# Create an interactive surface plot
plot_ly(x = data[,1], 
        y = data[,2], 
        z = data[,3], 
        value = density_surface,  # Density values for coloring
        type = "isosurface",     # 3D contour plot
        colorscale = "Viridis",  # Color gradient (light to dark)
        isomin = min(density_surface), # Minimum density
        isomax = max(density_surface), # Maximum density
        surface = list(count = 15)    # Number of contour surfaces
) %>%
  layout(
    scene = list(
      xaxis = list(title = "X"),
      yaxis = list(title = "Y"),
      zaxis = list(title = "Z")
    ),
    title = "3D Density Contour Plot"
  )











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
    z[i,j] <- dStudentcopula(c(x[i],y[j]), df = c(),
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
