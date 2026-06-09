library(nvmix)
library(copula)

## setting parameters
dim = 4
grouping = c(1,1,2,2)
rho = 0.7 # correlation for scale matrix
Sigma <- matrix(rep(rho, dim*dim), nrow=dim) 
diag(Sigma) <- 1 

a <- 2 
add1 <- 7
add2 <- 7
dof <- c(a, a+add1) # different dof
n = 100000 # Sample size

### density contour of pairwise sampled data ###############################
library(ggplot2)
library(ggpubr)
df.gt <- data.frame(data.gt, check.names = TRUE)

Corr <- round(cor(df.gt,),3)



d12 <- ggplot(df.gt, aes(U1,U2))+
  geom_density_2d(colour='red',size=0.2,binwidth=0.1) +
  geom_abline(slope = 1,intercept = 0)
d13 <- ggplot(df.gt, aes(U1,U3))+
  geom_density_2d(colour='red',size=0.2,binwidth=0.1) +
  geom_abline(slope = 1,intercept = 0)
d23 <- ggplot(df.gt, aes(U2,U3))+
  geom_density_2d(colour='red',size=0.2,binwidth=0.1) +
  geom_abline(slope = 1,intercept = 0)
d14 <- ggplot(df.gt, aes(U1,U4))+
  geom_density_2d(colour='red',size=0.2,binwidth=0.1) +
  geom_abline(slope = 1,intercept = 0)
d24 <- ggplot(df.gt, aes(U2,U4))+
  geom_density_2d(colour='red',size=0.2,binwidth=0.1) +
  geom_abline(slope = 1,intercept = 0)
d34 <- ggplot(df.gt, aes(U3,U4))+
  geom_density_2d(colour='red',size=0.2,binwidth=0.1) +
  geom_abline(slope = 1,intercept = 0)
df <- data.frame()
empty <- ggplot(df) + geom_point() + xlim(0, 10) + ylim(0, 100)



arrange <- ggarrange(d12,empty, empty, 
          d13,d13, empty, 
          d14,d24,d34, 
          widths = c(1,1,1),
          heights = c(1,1,1),
          labels=c(Corr[1,2],rep(' ',2),
                   Corr[1,3],Corr[2,3],rep(' ',1),
                   Corr[1,4],Corr[2,4],Corr[3,4]))
ggsave("N1000_dof2299_rho07.png", arrange, width = 10, height = 10)

write(paste('#########################3',toString(Sys.time()), 'Density contour done.###########################'),
      sep='\n',"output.txt", append = TRUE)

### TDC & AR ##########################################


# import Asymmetry.Ration function
source("./Script/Functions/AsymmetryRatio.R")

TDC <- matrix(nrow = dim,ncol = dim)
AR <- matrix(nrow = dim,ncol = dim)

for (i in seq(dim)) {
  for (j in seq(dim)) {
    dd <- c(dof[grouping[i]],dof[grouping[j]])
    if (i < j) {
      
      ar <- Asymmetry.Ratio(dd, Sigma[i,j], 0.99)
      AR[i,j] <- ar
    }
    else if (i>j) { 
      l <- lambda_gStudent(dd,scale = Sigma[i,j])
      TDC[i,j] <- l
    }
    else {
      foo = function(){
      }
    }
  }
}




write(paste('#############################',toString(Sys.time()), 'tdc_ar ##############################'), 
      'output.txt', append = TRUE)
write.table(TDC, "output.txt", row.names=FALSE, col.names=FALSE, append = TRUE)
write.table(t(AR), "output.txt", row.names=FALSE, col.names=FALSE, append = TRUE)



### Likelihood and Exchangeability test   ########################
source('./Script/Functions/AIC_BIC_LRtest_gtCopula.R')

d1 = combn(1:dim,2)
ex <- c()
for (i in 1:dim(d1)[2]) {
  e <- exchTest(data.gt[,c(d1[1,i],d1[2,i])],N=1000)
  ex <- c(ex, e$p.value)
  
}

EX_ <- matrix(nrow=dim,ncol=dim)
EX_[lower.tri(EX_)] <- ex

write('Exchangeability test', 'output.txt', append = TRUE)
write.table(EX_, "output.txt", row.names=FALSE, col.names=FALSE, append = TRUE)


# T < gt of 2 groups < gt of 3 groups <- gt of 4 groups
fit.fulldim <- fitgStudentcopula(u = data.gt, groupings = 1:dim, control = list(maxit=1000))
fit.t <- fitgStudentcopula(u = data.gt, groupings = rep(1,dim))
fit.gt <- fitgStudentcopula(u = data.gt, groupings = c(1,1,2,2), control = list(maxit=1000))
fit.3g <- fitgStudentcopula(u = data.gt, groupings = c(1,2,2,3), control = list(maxit=1000))


model.list <- list(fit.t, fit.gt, fit.3g, fit.fulldim)
d2 <- combn(length(model.list),2)
lr <- c()
for (i in 1:dim(d2)[2]) {
  l <- lrtest.fitgStudentcopula(fit1 = model.list[d2[1,i]][[1]], 
                                fit2 = model.list[d2[2,i]][[1]], 
                                nparam = d2[2,i]-d2[1,i])
  lr <- c(lr, l)
  
}

LR_ <- matrix(nrow=dim,ncol=dim)
LR_[lower.tri(LR_)] <- lr
LR_ <- t(LR_)



write(paste0(toString(Sys.time()),'Likelihood Ratio test'), 'output.txt', append = TRUE)
write.table(LR_, "output.txt", row.names=FALSE, col.names=FALSE, append = TRUE)




.f = function() {
  ### correlation plot #################################
  library(PerformanceAnalytics)
  chart.Correlation(data.gt,histogram = T)
  
  
  ### compute lambda for different rho, using sapply ###########
  ## Create a plot displaying 'lambda' as a function of the copula parameter
  ## for various choices of the degrees-of-freedom 
  df <- c(3, 6, 9)
  df_ <- list( rep(df[1], 2), rep(df[2], 2), rep(df[3], 2), # ungrouped 
               c(df[1], df[2]), c(df[1], df[3]), c(df[2], df[3])) # grouped  
  l.df_ <- length(df_)
  scale <- seq(from = -0.99, to = 0.99, length.out = 112) # scale parameters
  set.seed(1) # for reproducibilty
  
  lambdas <-
    sapply(seq_len(l.df_), function(i) lambda_gStudent(df_[[i]], scale = scale))
  
  lgnd <- character(length(df_))
  plot(NA, xlim = range(scale), ylim = range(lambdas), xlab = expression(rho), 
       ylab = expression(lambda))
  for(i in seq_len(l.df_)){
    lines(scale, lambdas[, i], col = i, lty = i)
    lgnd[i] <- if(df_[[i]][1] == df_[[i]][2]) paste0("df = ", df_[[i]][1]) else
      paste0("df1 = ", df_[[i]][1], ", df2 = ", df_[[i]][2])
  }
  legend("topleft", lgnd, col = seq_len(l.df_), lty = seq_len(l.df_),
         bty = 'n')  
}

