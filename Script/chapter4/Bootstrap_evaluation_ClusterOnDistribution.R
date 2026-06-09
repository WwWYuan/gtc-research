# Compute the best K and according grp_structure for different samples 
# Watch out for synthetic ground truth data seed0 = 1009
# if it coincide with the seed in script "~/Documents/Projects/Grouped_t_copula/Script/chapter4/run_chapter4_repetitive_bootstrap.R"

library(nvmix)
library(NbClust)
library(cluster)
library(stats)
source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/Functions/Cluster_Evaluation_Metrics.R")
results <- readRDS("/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter4/(2, 2, 5, 5, 8, 8, 15, 15, 15)bootstrap_full_dim_N200_B200_joint_results.rds")

# Copula info
dim = 9
dof = c(2,5,8,15)
grp = c(1,1,2,2,3,3,4,4,4)
rho = 0.7
N = 200
P <- matrix(rep(rho, dim**2), nrow=dim) 
diag(P) <- 1 

B = 200

# --- 1. Setup Parameters ---
num_samples <- 20
models_to_test <- c("complete", "ward.D2")
metrics_to_test <- c("KneePoint.sumWCSS", "min.AIC")

# --- 2. Initialize the Master Data Frame (80 rows) ---
results_df <- expand.grid(
  sample_id = 1:num_samples,
  model = models_to_test,
  metric = metrics_to_test,
  stringsAsFactors = FALSE
)
results_df$best_K <- NA
results_df$grp_structure <- vector("list", nrow(results_df))

# --- 3. The Main Loop ---
for (i in 1:num_samples) {
  message(paste("Processing sample:", i))
  
  # A. Data Extraction from Bootstrap
  boot.mat <- results[[i]][["boot"]]$mat
  dist_mat <- dist(t(as.matrix(boot.mat)), method = "euclidean")
  
  # B. Build Hierarchical Models
  hc_list <- list(
    complete = hclust(dist_mat, method = "complete"),
    ward.D2  = hclust(dist_mat, method = "ward.D2")
  )
  
  # C. Generate Synthetic "Ground Truth" Data for this sample
  set.seed(1009 + i)
  d <- rgStudentcopula(N, groupings = grp, df = dof, scale = P)
  k_values <- 1:length(grp) 
  
  # D. Evaluate each model
  for (m_name in names(hc_list)) {
    current_hc <- hc_list[[m_name]]
    
    # Run WCSS and AIC/BIC functions
    WBall <- sapply(k_values, WCSS_BallHall, data = d, hc_target = current_hc)
    ABIC  <- sapply(k_values, AIC_BIC, data = d, nobs = N, hc_target = current_hc)
    
    # Store results in temporary matrix
    metric.val <- rbind(WBall, ABIC)
    rownames(metric.val) <- c("sumWCSS", "meanWCSS", "AIC", "BIC")
    
    # E. Extract Best K for each Metric
    for (metr.name in metrics_to_test) {
      
      # Determine row in master dataframe
      row_idx <- which(results_df$sample_id == i & 
                         results_df$model == m_name & 
                         results_df$metric == metr.name)
      
      if (metr.name == "min.AIC") {
        # AIC Logic
        vals <- metric.val["AIC", ]
        best_k <- k_values[which.min(vals)]
        results_df$best_K[row_idx] <- best_k
        results_df$grp_structure[[row_idx]] <- cutree(current_hc, k = best_k)
        
      } else if (metr.name == "KneePoint.sumWCSS") {
        # WCSS Knee Logic
        vals <- metric.val["sumWCSS", ]
        knee <- find_knee(k_values, vals)
        results_df$best_K[row_idx] <- knee$K_opt
        results_df$grp_structure[[row_idx]] <- cutree(current_hc, k = knee$K_opt)
      }
    }
  }
}

# --- 4. Final Review ---
saveRDS(results_df, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter4/Bootstrap_Evaluation_Results.rds")



saveRDS(results_df, file = "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter4/Bootstrap_Evaluation_Results.rds")