# ==============================================================================
# FILE: Cluster_Evaluation_Metrics.R
# SCRIPT SUMMARY:AIC BIC WCSS  & Elbow/Knee Detection
# DESCRIPTION: Functions for evaluating hierarchical clustering via WCSS, 
#              Ball-Hall, and g-Student Copula Information Criteria (AIC/BIC).
#              Includes geometric "Knee" detection for automated K selection.
# ------------------------------------------------------------------------------
# INPUT DATA STRUCTURE:
#   - data:      Vector or Matrix of observations (univariate or multivariate).
#   - hc_target: A 'hclust' object (result of hierarchical clustering).
#   - k:         Integer; the number of clusters to evaluate.
#
# MAIN FUNCTIONS:
# 1. WCSS_BallHall(data, k, hc_target)
#    - Purpose:  Computes Within-Cluster Sum of Squares & Ball-Hall index.
#    - Returns:  Numeric vector: [Total_WCSS, Mean_WCSS (Ball-Hall)].
#
# 2. AIC_BIC(data, k, nobs, hc_target)
#    - Purpose:  Fits a g-Student Copula to clusters; computes Information Criteria.
#    - nparam:   Calculated as [k clusters + (dim^2 - 1)/2 parameters].
#    - Returns:  Numeric vector: [AIC, BIC].
#
# 3. find_knee(K_values, f_values)
#    - Purpose:  Automates "Elbow" detection using the Max-Distance-from-Line method.
#    - Inputs:   K_values (e.g., 1:15), f_values (e.g., WCSS or AIC results).
#    - Returns:  List: {K_opt (Best K), distances (perpendicular), idx (index)}.
# ==============================================================================

# Function to compute WCSS for one cluster 
wcss <- function(cluster_data) {
  centroid <- mean(as.matrix(cluster_data))  # Compute cluster centroid Maybe other distance
  sum((cluster_data - centroid)^2)
}

# wb["Total_WCSS"] to get the total WCSS, and wb["Ball_Hall"] to get the Ball-Hall index.
WCSS_BallHall <- function(data, k, hc_target){
  # Choose the number of clusters
  clusters <- cutree(hc_target, k = k)
  
  # Function to compute WCSS for one cluster 
  wcss <- function(cluster_data) {
    centroid <- mean(as.matrix(cluster_data))  # Compute cluster centroid Maybe other distance
    sum((cluster_data - centroid)^2)
  }
  
  wcss_values <- sapply(unique(clusters), function(cluster_id) {
    cluster_data <- data[which(clusters==cluster_id)]
    wcss(cluster_data)
  })
  
  # Total WCSS
  total_wcss <- sum(wcss_values)
  ball_hall <- mean(wcss_values)
 
  return(c(Total_WCSS = total_wcss,
           Ball_Hall  = ball_hall))
}


AIC_BIC <- function(data, k, nobs, hc_target){
  # Choose the number of clusters
  clusters <- cutree(hc_target, k = k)
  
  fit <- fitgStudentcopula(data, groupings = clusters,df.init = rep(5, max(clusters)) , fit.method = "joint-MLE")
  lnL <- fit$max.ll
  
  # nparam <- k # without rho 
  nparam <- k+(length(clusters)*(length(clusters))-1)/2 
  aic <- 2*nparam-2*lnL
  bic <- log(nobs)*nparam-2*lnL 
  
  # Print results
  cat("AIC for clusters k=:",k, ", AIC = ", aic , "\n")
  cat("BIC for clusters k=:",k, ", BIC = ", bic , "\n")
  return(c(AIC = aic, BIC = bic))
}

find_knee <- function(K_values, f_values) {
  # K_values: vector of K (e.g. 1:15)
  # f_values: vector of f(K) (e.g. WCSS, AIC, BIC, ballhole, etc.)
  
  stopifnot(length(K_values) == length(f_values))
  
  # Endpoints of the curve
  x1 <- K_values[1]
  y1 <- f_values[1]
  x2 <- K_values[length(K_values)]
  y2 <- f_values[length(f_values)]
  
  # Compute perpendicular distance from each point to the line
  distances <- sapply(1:length(K_values), function(i) {
    x0 <- K_values[i]
    y0 <- f_values[i]
    
    abs((y2 - y1) * x0 - (x2 - x1) * y0 + x2 * y1 - y2 * x1) /
      sqrt((y2 - y1)^2 + (x2 - x1)^2)
  })
  
  # The knee point is the index with maximum distance
  idx_knee <- which.max(distances)
  
  return(list(
    K_opt = K_values[idx_knee],
    distances = distances,
    idx = idx_knee
  ))
}