library(nvmix)
library(copula)
library(boot)

dim = 7
dof = c(2,5,10,30)
groupings.orign = c(1,1,2,2,3,3,4)
rho = 0.7
Sigma <- matrix(rep(rho, dim**2), nrow=dim) 
diag(Sigma) <- 1 
n = 200

B = 400
groupings.now <- seq(1,7)



# simulate gtc data 
data <- rgStudentcopula(n, groupings = groupings.orign, df = dof, scale = Sigma)


func <- function(data, groupings, indices){
  d <- data[indices, ]
  model <- fitgStudentcopula(d, groupings = groupings, df.init = rep(5,length(unique(groupings))), 
                             fit.method = "joint-MLE")
  return(sort(model$df))
}

data.boot.orign <- boot(data = data, statistic = func, R = B, groupings = groupings.orign)

# write the full direction!
saveRDS(data.boot.orign, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/boot.orignal_group(1,1,2,2,3,3,4)B400_n200.rds")

# 
# Boot.t <- `boot.orignal_group(1,1,2,2,3,3,4)B200_n200`[["t"]]
# 
# summary(Boot.t)
# # choose mean and median 
# 
# results_df <- data.frame(B = integer(), 
#                          groupings = character(), 
#                          mean_v1 = numeric(), 
#                          mean_v2 = numeric(), 
#                          mean_v3 = numeric(), 
#                          mean_v4 = numeric(), 
#                          median_v1 = numeric(), 
#                          median_v2 = numeric(), 
#                          median_v3 = numeric(), 
#                          median_v4 = numeric(), 
#                          stringsAsFactors = FALSE)
# for (b in c(seq(1,200,1),seq(202,400,5))) {
#    m <- apply(Boot.t[1:b, , drop = FALSE], 2, function(x) c(mean(x), median(x)))
#    r <- data.frame(B = b, 
#                    groupings = toString(c(1,2)),
#                    mean_v1 = m[1,1],
#                    mean_v2 = m[1,2],
#                    mean_v3 = m[1,3],
#                    mean_v4 = m[1,4],
#                    median_v1 = m[2,1],
#                    median_v2 = m[2,2],
#                    median_v3 = m[2,3],
#                    median_v4 = m[2,4])
#    results_df <- rbind(results_df, r)
# }
# 
# 
# plot(results_df[,"B"],results_df[,"mean_v1"], type = "l", col = "blue", 
#      ylab = "dof value", xlab = "Bootstrap B", lwd = 1.5,
#      ylim = c(min(results_df[,3:10]),max(results_df[,3:10])),
#      main = 'Dof estimation for grouped t copula v(2,2,5,5,10,10,30),N = 200'
#      )
# # Add other lines
# lines(results_df[,"B"],results_df[,"median_v1"],col = "lightblue", lwd = 1.5)
# lines(results_df[,"B"],results_df[,"mean_v2"],col = "red", lwd = 1.5)
# lines(results_df[,"B"],results_df[,"median_v2"],col = "pink", lwd = 1.5)
# lines(results_df[,"B"],results_df[,"mean_v3"],col = "orange", lwd = 1.5)
# lines(results_df[,"B"],results_df[,"median_v3"],col = "yellow", lwd = 1.5)
# lines(results_df[,"B"],results_df[,"mean_v4"],col = "green", lwd = 1.5)
# lines(results_df[,"B"],results_df[,"median_v4"],col = "lightgreen", lwd = 1.5)
# 
# legend("bottomright", legend = c("Mean v1", "Median v1","Mean v2", "Median v2",
#                               "Mean v3", "Median v3","Mean v4", "Median v4"), 
#        col = c("blue", "lightblue",'red','pink','green','lightgreen'), 
#        lwd = 1.5, cex = 0.7)
# 







