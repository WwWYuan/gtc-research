library(nvmix)

d <- 8
mu <- rep(0,d) 
rho <- 0.7 
sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(sigma) <- 1 
dof = c(2,5,10,30)
groupings.orign = c(1,1,2,2,2,3,3,4,4,4)

nlist <- c(300, 700,1100,1300,1600,2500,3000,4000, 5000)

B <- 50
groupings.now = seq(1,d)

# Define column names dynamically
cols_names <- setNames(lapply(1:d, function(x) numeric()), paste0("v", c(1:d)))
result2 <- data.frame(N = integer(),
                      cols_names,
                      maxll = numeric(),
                      elapsed_T = numeric()
)


func <- function(data, groupings){
  start_time <- Sys.time()
  model.joint <- fitgStudentcopula(data, groupings = groupings, df.init = rep(5,length(unique(groupings))), 
                             fit.method = "joint-MLE")
  model.groupwise <- fitgStudentcopula(data, groupings = groupings, df.init = rep(5,length(unique(groupings))), 
                                      fit.method = "groupewise-MLE")
  end_time <- Sys.time()
  elapsed_times <- as.numeric(difftime(end_time, start_time, units = "sec"))
  return(c(model$df,model$max.ll, elapsed_times))
}



for (n in nlist){
  print(n)
  data <- rgStudentcopula(n, groupings = groupings.orign, df = dof, scale = sigma)
  i <- 0
  while (i < B) {
    result1 <- func(data, groupings.now)
    result2 <- rbind(result2,c(n,result1))
    cat('\n loop_i =',i+1,' is done.')
    i = i+1
  }
  cat(paste('\n ############## N =', n,'is Done. ##################'))
}



write.csv(result2, file = "/Users/wei/Documents/Projects/Grouped_t_copula/Output/10dimGTCv=(2,2,5,5,5,10,10,30,30,30)_repeatMLE_B=50_N=(100,200,300,400,500,700,900,1100,1300,1600,2000).csv", row.names = TRUE)
