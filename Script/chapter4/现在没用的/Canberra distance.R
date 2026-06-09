

library(abdiv)
library(rgl)
library(RColorBrewer)
library(plot3D)
library(ggplot2)


B = 1000
x <- seq(2,15,length.out =14*2)
D <- matrix(nrow =length(x), ncol = length(x))

for (i in x){
  for (j in x){
    
    x1 <- rnorm(B,mean = i,sd=1)
    x2 <- rnorm(B,mean = j,sd=1)
    
    v <- canberra(x1,x2)
    D[which(x==i),which(x==j)] <- v
  }
}

D[D<0]=0
D[D>3000] = 0


persp3D(x, x, D, 
        theta = -10, phi = 20, expand = 1, shade = 0.1, 
        ticktype = "detailed",
        aspect=c(1.5,1.5,1.3),
        col = terrain.colors(10), 
        # clim = c(0,4.5), # set colorbar range
        # zlim = c(0,6),
        xlab = "a",  
        ylab = "b ", zlab = "Canberra distance"
        # main = paste("Density plot of t-copula, rho=",toString(rho),", dof=",toString(dof))
)

# plot_ly(x, 
#         x, 
#         D)
        # type = "isosurface",     # 3D contour plot
        # colorscale = "Viridis",  # Color gradient (light to dark)
        # isomin = min(), # Minimum density
        # isomax = max(), # Maximum density
        # surface = list(count = 15)    # Number of contour surfaces
# ) %>%
#   layout(
#     scene = list(
#       xaxis = list(title = "X"),
#       yaxis = list(title = "Y"),
#       zaxis = list(title = "Z")
#     ),
#     title = "3D Density Contour Plot"
#   )

