library(nvmix)
library(tidyr)
library(dplyr)

library(NbClust)
library(cluster)
library(ggplot2)


d <- 8
mu <- rep(0,d) 
rho <- 0.7 
sigma <- matrix(rep(rho, d*d), nrow=d) 
diag(sigma) <- 1 
dof = c(2,5,10,30)
groupings.orign = c(1,2,2,3,3,4,4,4)

nlist <- c(100,200,300,400,500,700,900,1100,1300,1600,2000)
B <- 50

# Check the result
result1 <- read.csv("/Users/wei/Documents/Projects/Grouped_t_copula/Output/10dimGTCv=(2,2,5,5,5,10,10,30,30,30)_repeatMLE_B=50_N=(100,200,300,400,500,700,900,1100,1300,1600,2000).csv", row.names = 1)
head(result1)
cols_names <- paste0("v", c(1:d))

colnames(result1) <- c('N', cols_names, 'max.ll','elapsed_T')


# Convert to long format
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


############### Plot single variable dof_i ####################
# ggplot(summary_r1, aes(x = N, y = mean_est)) +
#   geom_line(color = "blue", size = 1) +  # Mean estimation line
#   geom_ribbon(aes(ymin = lower_CI, ymax = upper_CI), alpha = 0.2, fill = "blue") +  # Confidence band
#   labs(title = "Estimation Confidence Band", x = "Sample Size (N)", y = "Estimate") +
#   theme_minimal() +
#   scale_x_log10()  # Use log scale if N varies widely
# 






