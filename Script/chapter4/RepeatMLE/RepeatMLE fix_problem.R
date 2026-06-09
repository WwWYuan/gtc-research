# Goal: draw confidence interval Band of estimation. 
#       X-axis: N 
#       Y-axis: estimation 
#'       dof = ()
#'       grouping = ()
#'       rho = 0.7







library(nvmix)

d <- 8
mu <- rep(0,d) 
rho <- 0.7 
sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(sigma) <- 1 
dof = c(2,5,10,30)
groupings.orign = c(1,2,2,3,3,4,4,4)

# result1 nlist  c(100,  200,  300,  400,  500,  700,  900, 1100, 1300, 1600, 2000)
nlist <- c(300, 700, 1100, 1300,1600, 2500, 3000,4000, 5000)

# B <- 50
B <- c(50, 20, 10)
groupings.now = seq(1,d)

# Define column names dynamically
cols_names <- setNames(lapply(1:d, function(x) numeric()), paste0("v", c(1:d)))
result2 <- data.frame(N = integer(),
                      fit_method = character(),
                      cols_names,
                      maxll = numeric(),
                      elapsed_T = numeric()
)


func <- function(data, groupings){
  start_time <- Sys.time()
  model.joint <- fitgStudentcopula(data, groupings = groupings, df.init = rep(5,length(unique(groupings))), 
                                   fit.method = "joint-MLE")
  end_time <- Sys.time()
  elapsed_times.joint <- as.numeric(difftime(end_time, start_time, units = "sec"))
  
  # start_time <- Sys.time()
  # model.groupwise <- fitgStudentcopula(data, groupings = groupings, df.init = rep(5,length(unique(groupings))), 
  #                                      fit.method = "groupewise-MLE")
  # end_time <- Sys.time()
  # elapsed_times.groupewise <- as.numeric(difftime(end_time, start_time, units = "sec"))
  # 
  return(c(model.joint$df,model.joint$max.ll, elapsed_times.joint
           # model.groupwise$df, model.groupwise$max.ll, elapsed_times.groupewise
           ))
}



for (n in nlist){
  cat(paste0("Begin N=",n))
  data <- rgStudentcopula(n, groupings = groupings.orign, df = dof, scale = sigma)
  
  b <- ifelse(n <= 2000, B[1], ifelse(n <= 3000, B[2], B[3]))
  
  i <- 0
  while (i < b) {
    result1 <- func(data, groupings.now)
    result2 <- rbind(result2,c(n,"joint",result1))
    # result2 <- rbind(result2,c(n,"groupewise",result1[d+3:length(result1)]))
    cat('\n loop_',i+1,' is done.')
    i = i+1
  }
  write.csv(result2, file = "/Users/wei/Documents/Projects/Grouped_t_copula/Output/10dimGTCv=(2,2,5,5,5,10,10,30,30,30)_repeatMLE_B=50_N=(300, 700,1100,1300,1600,2500,3000,4000, 5000)  joint.csv", row.names = TRUE)
  
  cat(paste0('\n ############## N =', n,'is Done. ##################'))
}


################################################
############ Draw the plot ##################
################################################


# Check the result
result1 <- read.csv("/Users/wei/Documents/Projects/Grouped_t_copula/Output/10dimGTCv=(2,2,5,5,5,10,10,30,30,30)_repeatMLE_B=50_N=(100,200,300,400,500,700,900,1100,1300,1600,2000).csv", row.names = 1)
colnames(result1) <- c('N', paste0("v", c(1:d)), 'max.ll','elapsed_T')
result1["fit.method"] <- "joint"


result2 <- read.csv("/Users/wei/Documents/Projects/Grouped_t_copula/Output/10dimGTCv=(2,2,5,5,5,10,10,30,30,30)_repeatMLE_B=50_N=(300, 700,1100,1300,1600,2500,3000,4000, 5000)  joint.csv"
                    , row.names = 1
                    )
colnames(result2) <- c('N', "fit.method",paste0("v", c(1:d)), 'max.ll','elapsed_T')

df_long <- result1 %>%
  pivot_longer(cols = starts_with("v"), names_to = "Variable", values_to = "Estimate")

# Compute mean and confidence intervals
summary_df <- df_long %>%
  group_by(N, Variable) %>%
  summarise(
    mean_est = mean(Estimate),
    lower_CI = quantile(Estimate, 0.025),  # 2.5% percentile
    upper_CI = quantile(Estimate, 0.975)   # 97.5% percentile
  )

ggplot(summary_df, aes(x = N, y = mean_est, color = Variable, fill = Variable)) +
  geom_line(size = 1) +  # Line for the mean estimation
  geom_ribbon(aes(ymin = lower_CI, ymax = upper_CI), alpha = 0.2) +  # Confidence bands
  labs(title = "Estimation Confidence Bands for GTC with dof (2,5,5,10,10,30,30,30)",
       x = "Sample Size (N)", y = "Estimates") +
  # scale_x_log10() +  # Log scale for better visualization if N varies a lot
  theme_minimal() +
  theme(legend.title = element_blank())  # Remove legend title

################################################
############ Compare sample 1 sample 2 ##################
################################################
result1["sample"] <- 1 
result2["sample"] <- 2 

n <- nlist[4] # nlist <- c(300, 700, 1100,1300,1600)
R <- rbind(result1[result1$N==n,],result2[result2$N==n, ])




# Plot Violin Plot
# R_long[R_long$Variable %in%  c("v1","v2","v3"),]
ggplot(R_long, 
       aes(x = Variable, y = Value, fill = as.factor(sample))) + 
  # geom_violin(position = position_dodge(0.8), alpha = 0.7) +  # Dodging for sample comparison
  geom_boxplot(position = position_dodge(0.8), alpha = 0.7) +
  labs(title = paste0("Comparison of Violin Plots for Two Samples, N=",n),
       x = "Variable", y = "Value", fill = "Sample") + 
  scale_fill_manual(values = c("1" = "skyblue", "2" = "orange")) +  # Custom colors
  theme_minimal()

summary(R[R$N==3000,])[3:4,3:10]
summary(R[R$N==4000,])[3:4,3:10]
# More or less the same, 
# so I take N=3000, compare with N = 500

R <- rbind(result1[result1$N==1100,],result2[result2$N==3000, ])

R_long <- R %>%
  pivot_longer(cols = starts_with("v"),  # Select columns v1 to v8
               names_to = "Variable", 
               values_to = "Value")


ggplot(R_long, 
       aes(x = Variable, y = Value, fill = as.factor(N))) + 
  geom_violin(position = position_dodge(0.8), alpha = 0.7) +  # Dodging for sample comparison
  # geom_boxplot(position = position_dodge(0.8), alpha = 0.7) +
  labs(title = paste0("Comparison of Violin Plots for Two Samples, N=",n),
       x = "Variable", y = "Value", fill = "Sample") + 
  scale_fill_manual(values = c("500" = "skyblue", "3000" = "orange")) +  # Custom colors
  theme_minimal()


