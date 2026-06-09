library(nvmix)
library(NbClust)
library(cluster)
library(plot3D)
library(ggplot2)
library(RColorBrewer)
library(mixtools)

##set parameters
d <- 7 # dimension of distribution
mu <- rep(0,d) # location: default at 0
rho <- 0.7 # correlation for scale matrix
sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(sigma) <- 1 # scale matrix 
dof = c(2,5,10,30)
groupings.orign = c(1,1,2,2,3,3,4)
n <- 7000 # number of sampling 


# simulate gtc data 
data <- rgStudentcopula(n, groupings = groupings.orign, df = dof, scale = Sigma)

# MLE
groupings.now = seq(1,7)
model.MLE <- fitgStudentcopula(u = data, groupings = groupings.now, 
                               fit.method = 'joint-MLE', control = list(maxit=1000))



distance_matrix <- dist(as.matrix(model.MLE$df) , method = "canberra")
hc_canberra <- hclust(distance_matrix, method = "ward.D2")  

distance_matrix <- dist(as.matrix(model.MLE$df) , method = "manhattan")
hc_manhattan <- hclust(distance_matrix, method = "ward.D2")  

distance_matrix <- dist(groupings.orign , method = "canberra")
hc_orign <- hclust(distance_matrix, method = "ward.D2")  

# Plot the dendrogram 
plot(hc_orign, main = "Agglomerative Clustering Dendrogram",
     xlab = "single_MLE", sub = "", cex = 0.8)

# Cophenetic correlation 
cophenetic_origin <- cophenetic(hc_orign)
cophenetic_canberra <- cophenetic(hc_canberra)
cophenetic_manhattan <- cophenetic(hc_manhattan)

cor(cophenetic_origin,cophenetic_canberra)
cor(cophenetic_origin,cophenetic_manhattan)


# ICL- mixtools::multmixmodel.sel	
print(paste0("Mode MLE: ", model.MLE$max.ll  ))

BIC.fitgStudentcopula(model.MLE) # CHANGE?

cutpts <- seq(1,30,3)
t_ <- makemultdata(model.MLE$df, cuts = cutpts)
multmixmodel.sel(t_)
t_





