library(nvmix)
library(copula)

library(ggplot2)


data.boot = readRDS('./BootResult_GTC(2,5,10)dim6n50_Boot200_fitFullGroup.rds')



dof = c(2,5,10,30) 
groupings = c(1,1,2,2,3,3,4) 
dim = length(groupings) # Nr of different dofs to be estimated
rho = 0.7
n = 200
Sigma <- matrix(rep(rho, dim**2), nrow=dim) 
diag(Sigma) <- 1 


# Simulate gtc data 
set.seed(1009)
data <- rgStudentcopula(n, groupings = groupings, df = dof, scale = Sigma)
saveRDS(data, './RandomData_seed1009_GTC(2,5,10,30)dim7n200.rds')

# Estimate dof 4 times, original grouping
# see the randomness comes from MLE estimation and data generation
# result name "dfn"
list.df <- c()
for (k in 1:5) {
  model.MLE <- fitgStudentcopula(u = data, groupings = groupings, fit.method = 'joint-MLE', control = list(maxit=1000))
  e.df <- model.MLE$df
  list.df <- c(list.df, e.df)
}

list.df <- matrix(list.df, ncol=length(unique(groupings)),byrow = TRUE)
list.df.sort <- t(apply(list.df, 1, sort))

nam <- paste("df", n, sep = "") 
assign(nam, list.df.sort)  

model.full.group <- fitgStudentcopula(u = data, groupings = 1:dim, fit.method = 'joint-MLE', control = list(maxit=1000))





# Estimate dof 4 times, full grouping
# 当数据少，fullgroup估计比较好 
# result name "df.fullgroup.n"
list.df <- c()
for (k in 1:4) {
  model.full.group <- fitgStudentcopula(u = data, groupings = 1:dim, fit.method = 'joint-MLE', control = list(maxit=1000))
  e.df <- sort(model.full.group$df)
  list.df <- c(list.df, e.df)
  
}
list.df.sort <- matrix(list.df,ncol=dim,byrow = TRUE)
nam <- paste("df.fullgroup.", n, sep = "") 
assign(nam, list.df.sort)

###### Bootstrap

library(boot)

B = 200 

full.group = 1:dim

func <- function(data, groupings, indices){
  d <- data[indices, ]
  model <- fitgStudentcopula(u = d, groupings = full.group, fit.method = 'joint-MLE', 
                             control = list(maxit=1000))
  return(sort(model$df))
}

data.boot <- boot(data = data, statistic = func, R = B, groupings = full.group) 

# view results
df.BootMedian <- apply(data.boot$t,2, median)

plot(data.boot,index = 1) # histogram&qqplot of 1 dof, index = number of dof







# 95% CI result plot, per dof 
alpha <- 0.05
data.CI <- list()
data.CI.qntl <- list()
for (i in 1:dim) {
  data.sub <- data.boot$t[,i] 
  # BCa from boot.ci
  inteval <- boot.ci(data.boot, index = i, type = 'bca', conf = 1-alpha)$bca[4:5]
  data.ci.bca <- data.sub[data.sub>=inteval[1] & data.sub<=inteval[2]]
  data.CI[[i]] <- data.ci.bca
  # quantile CI from ECDF
  q <- quantile(data.sub, probs = c(alpha/2, 1-alpha/2))
  ind.sub <- which(data.sub > q[1] & data.sub <= q[2])
  data.ci.qntl <- data.sub[ind.sub]
  data.CI.qntl[[i]] <- data.ci.qntl
} 


### 明天来写，把list变成dataframe


data.CI <- matrix(unlist(data.CI), ncol=3, byrow=FALSE)
hist(data.CI[,1], breaks = seq(min(data.CI[,1]),max(data.CI[,1])+1, by=0.2),
     main = 'Histogram of nu_3 CI = 95%', )   




"""
Violin plot of Boot result B=200, full dof estimation 
"""

ggplot(df.hist, aes(x=x, y=group, color=group)) +
  geom_violin(trim=FALSE) +
  coord_flip() +
  stat_summary(fun.y=median, geom="point", size=2, color="red") + 
  stat_summary(fun.y=mean, geom="point", size=2, color="blue")


"""
Intersection area
"""
ggplot(df.hist, aes(x=x, y=group, color=group)) +
  geom_boxplot(trim=FALSE)

library(viridis)
library(hrbrthemes)
ggplot(df.hist, aes(fill=condition, y=value, x=specie)) + 
  geom_bar(position="stack", stat="identity") +
  scale_fill_viridis(discrete = T) +
  ggtitle("Studying 4 species..") +
  theme_ipsum() +
  xlab("")



?

data.CI   
data.CI.qntl
data.boot$t

min(data.CI.qntl[[2]]) - 
# boxplot of Bootstrap median, mean vs true


# Important-sampling 





####### maha plot 
####### 


for (v in nrow(df.list.sort)) {
  hist(df.list.sort[v,])
}


bootsample <- sapply(1:boot.pars$B, function(i) maha2[sort(sample(1:n, 
                                                                  size = n, replace = TRUE))])
apply(bootsample, 1, quantile, probs = c(alpha.2, 1 - 
                                           alpha.2), names = FALSE)


# CI in qqplot_maha
maha2 <- sort(mahalanobis(x, center = loc, cov = scale))

boot_CI <- if (boot.pars$B > 1) { #if Bootstrap sample number, B=500
  alpha.2 <- (1 - boot.pars$level)/2 # half of confidence level
  bootsample <- sapply(1:boot.pars$B, function(i) maha2[sort(sample(1:n, 
                                                                    size = n, replace = TRUE))])
  apply(bootsample, 1, quantile, probs = c(alpha.2, 1 - 
                                             alpha.2), names = FALSE)
}


#####################################################
#####################################################
#####################################################


