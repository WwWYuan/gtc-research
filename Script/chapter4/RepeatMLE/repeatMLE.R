library(nvmix)
library(copula)
library(boot)

dim = 10
dof = c(2,5,10,30)
groupings.orign = c(1,1,2,2,2,3,3,4,4,4)
rho = 0.7
Sigma <- matrix(rep(rho, dim**2), nrow=dim) 
diag(Sigma) <- 1 
n = 200

B = 500
groupings.now <- seq(1,7)



# simulate gtc data 
data <- rgStudentcopula(n, groupings = groupings.orign, df = dof, scale = Sigma)


func <- function(data, groupings){
  model <- fitgStudentcopula(data, groupings = groupings, df.init = rep(5,length(unique(groupings))), 
                             fit.method = "joint-MLE")
  return(sort(model$df))
}

dof.repeatMLE <- data.frame(v1=numeric(),
                            v2=numeric(),
                            v3=numeric(),
                            v4=numeric())
i = 0
while (i < B) {
  dof <- func(data, groupings.orign)
  dof.repeatMLE <- rbind(dof.repeatMLE,dof)
  cat('\n i=',i,'is done.')
  i = i+1
}


# write the full direction!
saveRDS(dof.repeatMLE, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/boot_repeatMLE.orignal_group(1,1,2,2,3,3,4)B400_n200.rds")

