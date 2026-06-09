library(FRAPO)
library(nvmix)

# empirical lambda_q vs lambda for fixed rho=0.5

# dim = 2
# dof = c(3,6)
# groupings = c(1,2)
# rho = 0.7
# n = 500
# Sigma <- matrix(rep(rho, dim**2), nrow=dim)
# diag(Sigma) <- 1
# 
# 
# # simulate gtc data
# data <- rgStudentcopula(n, groupings = groupings, df = dof, scale = Sigma)

# # Compute the empirical TDC
# q <- seq(0.3, 0.01, by=-0.01) #? assign new name in a loop
# lambda_seq <- c()
# for (i in seq(1,length(q))){
#   
#   a <- dim(data[(data[,1]<q[i]) & (data[,2]<q[i]),])[1]/dim(data[data[,1]<q[i],])[1]
#   lambda_seq <- append(lambda_seq,a)
#   
# }
# 
# lambda_seq_200 
# lambda_seq_500 
# lambda_seq_1000 
# lambda_gStudent(dof, rho)

####################################################
# empirical lambda, GTC(2,2,5,5,10,10,30)_N1000  
####################################################

dim = 7
dof = c(2,5,10,30)
groupings = c(1,1,2,2,3,3,4)
rho = 0.7
n = 7000
Sigma <- matrix(rep(rho, dim**2), nrow=dim) 
diag(Sigma) <- 1 


# simulate gtc data 
data <- rgStudentcopula(n, groupings = groupings, df = dof, scale = Sigma)

# Compute distance matrix TDC_inv
# TDC <- matrix(0, nrow = dim, ncol = dim )
# TDC_inv <- matrix(0, nrow = dim, ncol = dim )
# q = 0.05
# 
# for (i in seq(1,dim)) {
#   for (j in seq(i,dim)){
#     x <- data[,c(i,j)]
#     lambda_ij <- dim(x[(x[,1]<q) & (x[,2]<q),])[1]/dim(x[x[,1]<q,])[1]
#     TDC[i,j] <- lambda_ij
#     TDC_inv[i,j] <- 1/lambda_ij
#   }
# }
# 
# TDC_inv <- t(TDC_inv)+TDC_inv
# diag(TDC_inv) <- 1
# 
# # Compute product matrix M
# M <- matrix(0, nrow = dim, ncol = dim )
# for (i in seq(1,dim)) {
#   for (j in seq(i,dim)){
#     M[i,j] <- (TDC_inv[1,j]^2+TDC_inv[i,1]^2-D[i,j]^2)/2
#   }
# }
# 
# M <- t(M)+M # not symmetric, only use half of it
# diag(M) <- diag(M)/2
# 
# 
# # Check positive semi-definiteness
# if(all(eigen(M)$values>=0)){
#   print("Positive semi-definite checked!")
# }else{
#   M_ <- as.matrix(Matrix::nearPD(M)$mat)
#   print("Positive semi-definite by nearPD!")
# }
# 
# L <- chol(M_)
# 
# dist_L <- dist(t(L),method = 'canberra')
# 
# 
# 
# hc <- hclust(dist_L, method = "average")  
# # Step 3: Plot the dendrogram
# plot(hc, main = "Dendrogram", xlab = "", sub = "", cex = 0.8)
# show(plot)
# print("DONE")
# 
# # try to see TDC pattern 
# lambda <- c()
# for (j in seq(1,15)){
#   l <- lambda_gStudent(df=c(4,j),scale = 0.5)
#   lambda <- append(lambda,l)
# }

####################################################
# Compute distance matrix AR_q, draw dendrogram
####################################################
AR <- matrix(0, nrow = dim, ncol = dim )
q = 0.5


for (i in seq(1,dim)) {
  for (j in seq(1,dim)){
    x <- data[,c(i,j)]
    u1 <- dim(x[(q<x[,1] & x[,1]<x[,2]),])[1] + dim(x[(q>x[,1] & x[,1]>x[,2]),])[1]
    u2 <- dim(x[(q<x[,2] & x[,2]<x[,1]),])[1] + dim(x[(q>x[,2] & x[,2]>x[,1]),])[1]
    AR_ij <- u1/u2
    AR[i,j] <- AR_ij
  }
}

AR <- t(AR)+AR
diag(AR) <- 1

rownames(AR) <- colnames(AR) <- seq(1,dim)


# Convert to "dist" class
dist_object <- as.dist(AR)
hc <- hclust(dist_object, method = "ward.D")  
# Step 3: Plot the dendrogram
plot(hc, main = "Dendrogram for AR_{q=0.5}", xlab = "", sub = "", cex = 0.8)

model <- fitgStudentcopula(u=data, groupings = groupings, 
                           fit.method = 'joint-MLE', control = list(maxit=1000))
model$ll

print("DONE")


# ## Create a plot displaying 'lambda' as a function of the copula parameter
# ## for various choices of the degrees-of-freedom
# df <- c(3, 6, 9)
# df_ <- list( rep(df[1], 2), rep(df[2], 2), rep(df[3], 2), # ungrouped
#              c(df[1], df[2]), c(df[1], df[3]), c(df[2], df[3])) # grouped
# l.df_ <- length(df_)
# scale <- seq(from = -0.99, to = 0.99, length.out = 112) # scale parameters
# set.seed(1) # for reproducibilty
# lambdas <-
#   sapply(seq_len(l.df_), function(i) lambda_gStudent(df_[[i]], scale = scale))
# lgnd <- character(length(df_))
# 
# plot(NA, xlim = range(scale), ylim = range(lambdas), xlab = expression(rho),
#      ylab = expression(lambda))
# for(i in seq_len(l.df_)){
#   lines(scale, lambdas[, i], col = i, lty = i)
#   lgnd[i] <- if(df_[[i]][1] == df_[[i]][2]) paste0("df = ", df_[[i]][1]) else
#     paste0("df1 = ", df_[[i]][1], ", df2 = ", df_[[i]][2])
# }
# legend("topleft", lgnd, col = seq_len(l.df_), lty = seq_len(l.df_),
#        bty = 'n')
# ## If called with 'df' a 1-vector, closed formula for lambda is used => check
# lambda.true <- sapply(1:3, function(i) lambda_gStudent(df_[[i]][1], scale = scale))
# stopifnot(max(abs( lambda.true - lambdas[, 1:3])) < 4e-4)



AR_0.5 <- read.csv("/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Asymmetry_Ratio_050_10mMC.csv", sep = ",")
AR_0.5 <- AR_0.5[,-1]

matrix_AR0.5 <- xtabs(AR_0.5$AR_0.50 ~ AR_0.5$dof1 + AR_0.5$dof2, data = AR_0.5)
max(matrix_AR0.5,t(matrix_AR0.5))
mat<- 1- matrix_AR0.5
 

plot(x = rownames(mat), y = mat[,1], type = 'b',pch = 15, lwd = 1,
     xlim = c(2,15), ylim = c(-0.15,0.15))
lines(rownames(mat) ,mat[,2], type = "b", pch = 15, col = "blue", lwd = 1)
lines(rownames(mat) ,mat[,3], type = "b", pch = 15, col = "yellow", lwd = 1)
lines(rownames(mat) ,mat[,4], type = "b", pch = 15, col = "green", lwd = 1)
lines(rownames(mat) ,rep(0,nrow(mat)), type = "l", col = "red", lwd = 0.5)



