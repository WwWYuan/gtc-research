library(nvmix)
library(ggplot2)
library(ggExtra)
library(plot3D)
library(fields)

### Grouped t with d=2 #####################################################
##generate

set.seed(157)
x <- y <- seq(0, 1, length= n)

n <- 100
d <- 2
rho <- 0.5 #correlation of Normal X 0.2/0.5/0.8
P <- matrix(c(1,rho,rho,1),ncol = d) # random scale matrix


for (element in list(c(4,4),c(4,8),c(4,20),c(4,Inf),c(8,8),c(8,20),c(8,Inf))){
  dof <- element # dof for margin i
  groupings <- 1:d

  
  #pdf
  den <- matrix(nrow = n, ncol = n)
  for (i in 1:n) {
    for (j in 1:n) {
      den[i,j] <- dgStudent(c(x[i], y[j]), groupings = groupings, 
                            scale = P, df = dof)
    }
  }
  
  ##plot and save
  #png(file=paste("E:/t-copula/density 2-dim dof[.",toString(dof),",rho=",toString(rho),".png"))
  persp3D(x, y, den, 
          theta = -60, phi = 0, expand = 0.6, shade = 0.1, 
          ticktype = "detailed",
          axes = T,
          xlab = paste("U1 dof=", toString(dof[1])), 
          ylab = paste("U2 dof=", toString(dof[2])), zlab = "Density",
          zlim = c(0.05, 0.185),
          main = paste("Density of 2-dim t copula, dof=[",toString(dof),"], rho=",toString(rho))
  )
  # dev.off()

  ##save density
  save(den, file = paste("density 2dim",toString(dof),
                         "rho=",toString(rho),".Rdata"))


}
     


# read
# density <- get(load("density 2dim 1, Inf rho= 0.5 .Rdata"))



# persp(x, y, 
#       log(den),
#       theta = 30, phi = 30, expand = 0.5, col = "lightblue",
#       ltheta = -60, shade = 0.2, ticktype = "detailed",
#       xlab = paste("U1 dof=", toString(dof[1])), 
#       ylab = paste("U2 dof=", toString(dof[2])), zlab = "Density",
#       main = paste("Density of 2-dim t copula, dof=[",toString(dof),"]") 
# ) -> res
# 
# round(res, 3)

#cdf
# distribution.f <- matrix(nrow = n, ncol = n)
# for (i in 1:n) {
#   for (j in 1:n) {
#     distribution.f[i,j] <- pgStudent(c(x[i], y[j]), groupings = groupings,
#                            scale = P, df = dof)
#   }
# }


# 
# persp(seq(0, 1, length= n), seq(0, 1, length= n), 
#       distribution.f,
#       theta = 30, phi = 30, expand = 0.5, col = "lightblue",
#       ltheta = 120, shade = 0.75, ticktype = "detailed",
#       xlab = paste("X dof=", toString(dof[1])), 
#       ylab = paste("Y dof=", toString(dof[2])), zlab = "Density",
#       main = paste("Distribution of 2-dim t copula, dof=[",toString(dof),"]") 
# ) -> res





scatter3D(x, y, den, phi = 0, bty = "g",
         colkey = FALSE, main ="bty= 'g'",
          pch = 19, cex = 2, ticktype = "detailed")






##########################################################
#goodness of fit tests
#estimate, test, simulate 0.05
#tc, gtc, gaussian


data <- rgStudent(n, groupings = groupings,df = dof, scale = P) 
data <- as.data.frame(data)

x <- matrix(1:n/n, ncol = d)
dt2 <- dnvmix(x, qmix = 'invers.gamma', df = dof, scale = P)



##scatter plot
plot(x=data$V1,y=data$V2,,
     xlab=paste('d1=',toString(dof[1])), ylab=paste('d2=',toString(dof[2])),
     main= paste("Scatterplot of dof [",toString(dof),"]"))

##scatter plot &  marginal density

p <- ggplot(data, aes(x=V1, y=V2)) +
  geom_point() +
  theme(legend.position="none")


p1 <- ggMarginal(p, type="histogram", fill = "slateblue")
p1




# Area + contour
ggplot(data, aes(x=v1, y=v2) ) +
  stat_density_2d(geom = "polygon", colour="white")




### Grouped t with d=4 ##################################################
d <- 4 # dimension
set.seed(42) 


groupings <- c(1,1,2,2) # two groups of size two each
df <- c(1.1,2.2,2.2, 4) # dof for each of the two groups

U <- rgStudentcopula(n, groupings = groupings, df = df, scale = P, 
                     method ="sobol")


fit <- fitgStudentcopula(u = U, groupings = groupings, verbose = FALSE)

