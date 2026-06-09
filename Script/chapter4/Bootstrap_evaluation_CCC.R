library(mclust) # For ARI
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

# --- 1. Setup ---
num_samples <- 20
k_values <- 1:dim
metrics_to_test <- c("KneePoint.sumWCSS", "min.AIC")

# Initialize Master Results
results_df <- expand.grid(
  sample_id = 1:num_samples,
  metric = metrics_to_test,
  stringsAsFactors = FALSE
)
results_df$model <- "eucld+ward.D2"
results_df$best_K <- NA
results_df$ARI <- NA
results_df$grp_structure <- vector("list", nrow(results_df))

# --- 2. The Main Loop (20 Samples) ---
for (s in seq(1:num_samples)) {
  message(paste("Processing sample:", s))
  
  # A. Data Extraction & Ground Truth Generation
  boot.mat <- results[[s]][["boot"]][["mat"]]
  # Cluster for every Bootstrap replica
  current_cluster_list <- vector("list", B)
  for (b in 1:B) { 
    x <- boot.mat[b, ]           
    dist.mat <- dist(x, method = "euclidean")
    hc <- hclust(dist.mat, method = "ward.D2")
    # now extract cluster labels for a range of K (K=1...d)
    current_cluster_list[[b]] <- cutree(hc, k = 1:dim)
  }
  
  set.seed(1009 + s)
  data_gen <- rgStudentcopula(N, groupings = grp, df = dof, scale = P)
  
  # Temporary vectors to store metrics for this sample across all K
  sample_aic <- numeric(length(k_values))
  sample_wcss <- numeric(length(k_values))
  sample_grps <- vector("list", length(k_values))
  
  # B. Loop through K to find the Consensus Structure for each K
  for (k in k_values) {
    
    # Extract labels for all B replicates at this K
    # Assuming cluster.list[[b]] is a matrix where rows are K
    clusters_at_k <- sapply(current_cluster_list, function(x) x[k,])
    B <- ncol(clusters_at_k)
    
    # Compute Consensus Matrix M (Optimized frequency calculation)
    M <- matrix(0, dim, dim)
    for (b in 1:B) {
      cl <- clusters_at_k[, b]
      # Using outer to check equality: 1 if same cluster, 0 otherwise
      M <- M + outer(cl, cl, "==")
    }
    M <- M / B
    
    # Hierarchical Clustering on Consensus Matrix
    d_cons <- dist(M, method = "euclidean")
    hc_cons <- hclust(d_cons, method = "ward.D2")
    grp_str <- cutree(hc_cons, k = k)
    sample_grps[[k]] <- grp_str
    
    # C. Evaluate this specific consensus structure 'grp_str'
    
    # 1. AIC Calculation
    cat("AIC for clusters k=:",k, "\n")
    fit <- fitgStudentcopula(data_gen, groupings = grp_str, 
                             df.init = rep(5, max(grp_str)), 
                             fit.method = "joint-MLE")
    lnL <- fit$max.ll
    nparam <- k + (dim * (dim - 1)) / 2
    sample_aic[k] <- 2 * nparam - 2 * lnL
    
    
    # 2. WCSS Calculation
    cat("sumWCSS for clusters k=:",k, "\n")
    wcss_values <- sapply(unique(grp_str), function(cluster_id) {
      cluster_data <- data_gen[,which(grp_str==cluster_id)]
      wcss(cluster_data)
    })
    sample_wcss[k] <- sum(wcss_values)
  }
  
  # D. Selection Stage: Choose Best K* for each Metric
  for (m_name in metrics_to_test) {
    
    row_idx <- which(results_df$sample_id == s & results_df$metric == m_name)
    
    if (m_name == "min.AIC") {
      best_k <- which.min(sample_aic)
    } else {
      # Use your find_knee function
      knee_res <- find_knee(k_values, sample_wcss)
      best_k <- knee_res$K_opt
    }
    
    # E. Record Results
    final_grp <- sample_grps[[best_k]]
    names(final_grp) <- NULL
    results_df$best_K[row_idx] <- best_k
    results_df$grp_structure[[row_idx]] <- final_grp
    results_df$ARI[row_idx] <- adjustedRandIndex(grp, final_grp)
  }
}

# --- 4. Final Review ---
saveRDS(results_df, "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter4/Bootstrap_Evaluation_Results_CCC.rds")
