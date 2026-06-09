library(nvmix)
library(copula)
library(boot)

library(tidyr) # convert to longer format
library(dplyr) # pivot 
library(ggplot2)

v1 <-2
v2list <- c(2,5,8,10,15,20,30)
data <- readRDS("~/Documents/Projects/Grouped_t_copula/Output/Data/chapter3(v1=2,v2)_Repeat50.rds")
dof_list <- unique(data$groupings)
nlist <- unique(data$n)

###################### N v dof estimation #################
###################### for different groups, line graph ################# 
par(mfrow = c(2, 3)) 
for (i in c(seq(1,5),7)) {
  g <- dof_list[i] # v=(2,2)
  matching_rows <- which(sapply(data$groupings, function(x) identical(x, g)))
  # Extract matching rows
  filtered_results <- data[matching_rows, ]
  dof1 <- sapply(filtered_results[, 3], function(x) min(x))
  dof2 <- sapply(filtered_results[, 3], function(x) max(x))
  
  # Plot
  plot(filtered_results$n, dof1, type = "l", col = "blue", ylab = "dof", xlab = "N", lwd = 1.5,
       ylim = c(min(dof1),max(dof2)),
       main = paste0('v = (', g, ')'))
  # Add other lines
  lines(filtered_results$n, dof2, col = "red", lwd = 1.5)
  abline(h=v1, col="black",lty=3, lwd=1)
  abline(h=v2list[i], col="black",lty=3, lwd=1)
  
  legend("bottomright", legend = c("v1", "v2"),
         col = c("blue", "red"),
         lwd = 1.5, cex = 0.6)
  dev.flush()  # Force R to display each plot immediately
}
par(mfrow = c(1,1)) 





# # Convert to long format
# filtered_results_long <- filtered_results %>%
#   pivot_longer(cols = c(dof1, dof2), 
#                names_to = "Dof_Type", 
#                values_to = "Dof_Value")

# v2list <- c(2,5,8,10,15,20,30)
# nlist <- c(50,70,90,110,130,150,170,190,210,300,500)

# # in the same scale 
# ggplot(filtered_results_long, aes(x = groupings, y = Dof_Value, fill = Dof_Type)) +
#   geom_violin(position = position_dodge(0.8), color = "black", alpha = 0.7) +
#   labs(title = "Side-by-Side Violin Plots for dof1 and dof2",
#        x = "Group", y = "Value") +
#   scale_fill_manual(values = c("skyblue", "orange")) +  # Custom colors
#   theme_minimal()
# side-by-side 2 violins 
# dev.new()


###################### Same N, compare different groupings #################
######################  Boxplot or Violinplot             #################       
n = 500
 # v=(2,2)
g <- dof_list[1:7]
matching_rows <- which(data$n == n & data$grouping %in% g)
# Extract matching rows
filtered_results <- data[matching_rows, ]

filtered_results$dof1 <- sapply(filtered_results[, 3], function(x) min(x))
filtered_results$dof2 <- sapply(filtered_results[, 3], function(x) max(x))
filtered_results$groupings <- factor(filtered_results$groupings, 
                                     levels = g) 

if (sum(is.na(filtered_results)) == 0) {
  # No NA values, proceed
} else {
  stop("Error: The dataset contains NA values.")
}

ggplot(filtered_results, aes(x = as.factor(groupings))) +  
  # geom_violin(aes(y = dof1, fill = "dof1"), width = 1,  position = position_identity(), alpha = 0.7) +
  # geom_violin(aes(y = dof2, fill = "dof2"), width = 1, position = position_identity(),  alpha = 0.7) +
  # geom_boxplot(aes(y = dof1, fill = "dof1"), alpha = 0.7, width = 0.6, position = position_dodge(0.6)) +
  geom_boxplot(aes(y = dof2, fill = "dof2"), alpha = 0.7, width = 0.6, position = position_dodge(0.6)) +
  labs(title = paste0('50 repeatation dof estimation of n = ', n, ', with different grouping structures. '),
       x = "Group", y = "dof Value") +
  scale_fill_manual(values = c("dof1" = "skyblue", "dof2" = "orange")) +
  coord_cartesian(ylim = c(quantile(filtered_results$dof1, 0.05),  # Set lower limit
                           quantile(filtered_results$dof2, 0.95))) +  # Set upper limit
  theme_minimal()
summary(filtered_results$dof1)
summary(filtered_results$dof2)



g <- dof_list[6] # v=(2,20)
n = 500
matching_rows <- which(sapply(data$groupings, function(x) identical(x, g)) & data$n == n)
# Extract matching rows
filtered_results <- data[matching_rows, ]
dof1 <- sapply(filtered_results[, 3], function(x) x[1])
dof2 <- sapply(filtered_results[, 3], function(x) x[2])
summary(dof1)
summary(dof2)
