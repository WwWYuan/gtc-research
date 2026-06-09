library(nvmix)
library(mvtnorm)
library(plot3D)
library(ggplot2)
library(RColorBrewer)
library(viridis)

##set parameters
d <- 2 # dimension of distribution
mu <- rep(0,d) # location: default at 0
rho <- 0.7 # correlation for scale matrix
sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(sigma) <- 1 # scale matrix 
dof <- 3


u1 <- seq(0.01, 0.99, length.out = 50)
u2 <- seq(0.01, 0.99, length.out = 50)
grid <- expand.grid(u1 = u1, u2 = u2)


# Define a Gaussian copula with correlation parameter
gauss_copula <- normalCopula(param = rho, dim = 2)
t_copula <- tCopula(param = rho, df = dof, dim = 2)
gumbel <- gumbelCopula(param = 1.5, dim = 2)
clayton <- claytonCopula(param = 1.5, dim = 2)


copula <- clayton  # Choose the copula I'm using 


density <- dCopula(as.matrix(grid), copula)
distri <- pCopula (as.matrix(grid), copula)

# Convert density into a matrix for plotting
z_matrix <- matrix(density, nrow = length(u1), ncol = length(u2))
D_matrix <- matrix(distri, nrow = length(u1), ncol = length(u2))

# Perspective plot
png("./Output/Plots/Intro/Perspective_plot_clayton_theta=1.5_rho=0.7.png", width = 600, height = 600)  # Open PNG device
persp(
  x = u1, y = u2, z = D_matrix,
  theta = -30, phi = 20,           # Viewing angles
  col = "white",              
  xlab = "u1", ylab = "u2", zlab = "C(u1,u2)",  
  shade = 0.001                       # Add shading
  # main = "3D Perspective Plot of Gaussian Copula"
)
dev.off()

# Contour plot of distribution
png("./Output/Plots/Intro/Contour_distri_clayton_theta=1.5_rho=0.7.png", width = 600, height = 600)  # Open PNG device
contour(
  x = u1, y = u2, z = D_matrix,
  levels = seq(min(D_matrix), max(D_matrix), length.out = 15),
  lwd = 2, 
  col = terrain.colors(15),          # Contour line colors
  xlab = "u1", ylab = "u2",       # Axis labels
  # main = "Contour Plot of Gaussian Copula"
)
dev.off()

png("./Output/Plots/Intro/Contour_density_clayton_theta=1.5_rho=0.7.png", width = 600, height = 600)  # Open PNG device
contour(
  x = u1, y = u2, z = z_matrix,
  levels = seq(min(z_matrix), max(z_matrix), length.out = 35),
  lwd = 2, 
  col = heat.colors(10),          # Contour line colors
  xlab = "u1", ylab = "u2",       # Axis labels
  # main = "Contour Plot of t_dof=3 Copula"
)
dev.off()




# Interactive 3D of density
plot_ly(
  x = u1, y = u2, z = D_matrix,
  type = "surface",
  colorscale = "Viridis",
  showscale = TRUE
)



# Finetune the color of surface
customColor <- viridis(20, direction = 1)
plot_ly(
  x = u1, y = u2, z = D_matrix,
  type = "surface",
  colorscale = customColor,  # Retain the Viridis scale
  showscale = TRUE,

)

