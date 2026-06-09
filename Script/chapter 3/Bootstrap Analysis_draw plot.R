library(nvmix)
library(copula)
library(ggplot2)
library(plotmath)
library(dplyr)
library(tidyr)

# Import data
data.boot = readRDS('./Output/Data/Chapter3Bootstrap/2,2,5,5,8,8,15_B200_n200.rds')

# Change according to data 
dim = 7
dof = c(2,5,8,15)
grp = c(1,1,2,2,3,3,4)
rho = 0.7
n = 200
P <- matrix(rep(rho, dim**2), nrow=dim) 
diag(P) <- 1 
B = 100

# Get the bootstrap estimates for the four degrees of freedom
boot_estimates <- data.boot$t[, 1:4]
colnames(boot_estimates) <- paste0("dof", 1:4)

# Set up a sequence of bootstrap sample sizes to test.
# Starting from 10 to a maximum of 200, in steps of 10.
num_boot_samples <- seq(5, nrow(boot_estimates), by = 10)

ci_df <- data.frame(
  num_samples = integer(),
  dof_index = character(),
  lower_ci = numeric(),
  upper_ci = numeric(),
  mean = numeric(),
  median = numeric()
)



# Loop through each sequence of sample sizes
for (n_samples in num_boot_samples) {
  # For each dof (column), calculate the 95% empirical percentile CI
  for (i in 1:ncol(boot_estimates)) {
    estimates <- boot_estimates[1:n_samples, i]
    
    # Calculate the 95% percentile confidence interval
    ci_lower <- quantile(estimates, probs = 0.025)
    ci_upper <- quantile(estimates, probs = 0.975)

    
    # Add the result to our data frame
    new_row <- data.frame(
      num_samples = n_samples,
      dof_index = colnames(boot_estimates)[i],
      lower_ci = ci_lower,
      upper_ci = ci_upper,
      mean = mean(estimates),
      median = median(estimates)
    )
    ci_df <- rbind(ci_df, new_row)
  }
}



# Filter the data frame to show only "dofi"
i = 4
ci_df_dof <- ci_df[ci_df$dof_index == paste0('dof',i), ]


# Plot the results
ggplot(ci_df, aes(x = num_samples, group = dof_index)) +
  # Add the confidence interval band
  geom_ribbon(aes(ymin = lower_ci, ymax = upper_ci, fill = dof_index), alpha = 0.2) +
  # Add the mean line
  geom_line(aes(y = mean, color = dof_index), linewidth = 0.8) +
  # Add the median line
  geom_line(aes(y = median, color = dof_index), linetype = "dashed",linewidth = 0.8) +
  # Add the line for the true value (y=2)
  geom_hline(yintercept = dof, color = "black", linetype = "dotted", linewidth = 0.5) +
  labs(
    title = "Bootstrap Confidence Band for dof ",
    x = "Number of Bootstrap Samples",
    y = expression(paste("Estimated dof", nu[i])),
    fill = expression(nu)
  ) +
  # Change the color legend labels
  scale_color_discrete(name = expression(hat(nu)),
                       labels = c(expression(hat(nu)[1]), 
                                  expression(hat(nu)[2]), 
                                  expression(hat(nu)[3]), 
                                  expression(hat(nu)[4]))) +
  # Change the fill legend labels for the bands
  scale_fill_discrete(name = expression(hat(nu)),
                       labels = c(expression(hat(nu)[1]), 
                                  expression(hat(nu)[2]), 
                                  expression(hat(nu)[3]), 
                                  expression(hat(nu)[4]))) +
  # ylim(0, 15) +
  theme_minimal()

# To solve: 
#   1. label \nu_1 -> 20min 
# 2. standardize the doc and save to a consistence place. 


# Box plot or violin plot 
boot_df_long <- as.data.frame(boot_estimates) %>%
  pivot_longer(
    cols = everything(),
    names_to = "dof_index",
    values_to = "estimate"
  )

boot_df_long <- as.data.frame(boot_estimates) %>%
  pivot_longer(
    cols = everything(),
    names_to = "dof_index",
    values_to = "estimate"
  )
summary_stats <- boot_df_long %>%
  group_by(dof_index) %>%
  summarise(
    mean_val = mean(estimate),
    median_val = median(estimate)
  )

# Define true values
true_values <- data.frame(
  dof_index = c("dof1", "dof2", "dof3", "dof4"),
  true_val = c(2, 5, 8, 15) # Assuming these are your true values
)
plot_labels <- data.frame(
  dof_index = c("dof1", "dof2", "dof3", "dof4"),
  mean_val = summary_stats$mean_val,
  median_val = summary_stats$median_val,
  true_val = true_values$true_val
)

# Plotting with separate plots and scales
ggplot(boot_df_long, aes(x = dof_index, y = estimate)) +
  # Add violin plots for the distributions
  geom_violin(aes(fill = dof_index), alpha = 0.5) +
  # Add mean, median, and true values as points
  geom_point(data = plot_labels, aes(y = mean_val, shape = "Mean"), size = 2, color = "darkblue") +
  geom_point(data = plot_labels, aes(y = median_val, shape = "Median"), size = 2, color = "red") +
  geom_point(data = plot_labels, aes(y = true_val, shape = "True"), size = 1.5, color = "black") +
  # Create a separate plot for each dof with a different y-axis scale
  facet_wrap(~dof_index, scales = "free_y", ncol = 4) +
  labs(
    title = "Bootstrap Estimate Distributions with True Values",
    x = "Degree of Freedom Parameter",
    y = "Estimated Value"
  ) +
  scale_shape_manual(name = "Central Tendency", 
                     values = c("Mean" = 18, "Median" = 17, "True" = 19)) +
  theme_minimal() +
  theme(legend.position = "bottom")
