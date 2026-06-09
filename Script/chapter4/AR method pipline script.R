library(nvmix)
library(dplyr)
library(ggplot2)
library(ggdendro)
library(pheatmap) # Consensus Heatmap


# STEP 1: Simulate Grouped-t Copula============================================================

# dof_vec: vector of dof values for each variable (length d)

sim_grouped_t_copula <- function(n, dof_vec, Sigma) {
  stopifnot(nrow(Sigma) == length(dof_vec), ncol(Sigma) == length(dof_vec))
  
  groupings <- rep(seq_along(unique(dof_vec)), times = table(dof_vec))
  dof       <- unique(dof_vec)
  
  U <- rgStudentcopula(n, groupings = groupings, df = dof, scale = Sigma)
  return(U)
}

# STEP 2: Compute empirical pairwise AR matrix========

#' Compute empirical AR_{ij}(q=0.5) for a pair of columns
#' @param x1, x2  numeric vectors (copula samples, uniform margins)
#' @param q       quantile threshold (default 0.5)
#' @return scalar AR value
compute_AR_pair <- function(x1, x2, q = 0.5) {
  u1 <- sum((q < x1 & x1 < x2)) + sum((q > x1 & x1 > x2))
  u2 <- sum((q < x2 & x2 < x1)) + sum((q > x2 & x2 > x1))
  return(u1 / u2)
}

#' Build full d x d empirical AR matrix
#' @param U  n x d matrix of copula samples
#' @param q  quantile threshold (default 0.5)
#' @return d x d matrix of AR values (diagonal = 1)
compute_AR_matrix <- function(U, q = 0.5) {
  d  <- ncol(U)
  AR <- matrix(1, nrow = d, ncol = d)
  
  for (i in seq_len(d)) {
    for (j in seq_len(d)) {
      if (i == j) next
      AR[i, j] <- compute_AR_pair(U[, i], U[, j], q)
    }
  }
  return(AR)
}


# STEP 3: Build D, Cluster ============

#' Compute one dissimilarity matrix given a formula as a function of AR[i,j]
#' @param AR       d x d empirical AR matrix
#' @param d_func   function(ar_ij, ar_ji) -> scalar, the D[i,j] formula
#' @return d x d dissimilarity matrix
compute_D <- function(AR, d_func) {
  d <- nrow(AR)
  D <- matrix(0, nrow = d, ncol = d)
  for (i in seq_len(d)) {
    for (j in seq_len(d)) {
      if (i == j) next
      D[i, j] <- d_func(AR[i, j], AR[j, i])
    }
  }
  return(D)
}


## PREDEFINED D FORMULAS  (add new ones here freely)============================================================

D_formulas <- list(
  D1 = function(ar_ij, ar_ji) (abs(log(ar_ij)) + abs(log(ar_ji))) / 2,
  D2 = function(ar_ij, ar_ji) abs(ar_ij - 1),
  D3 = function(ar_ij, ar_ji) abs(log(ar_ij)),   # asymmetric
  D4 = function(ar_ij, ar_ji) abs(log(1/ar_ij))   # asymmetric, emphasises small AR values (strong tail dependence)
  # add more here as needed
)

## HELPER: compute D* via median aggregation across B bootstrap dissimilarity matrices (Algorithm 3, Steps 1–2) =======

#' @param U      n x d copula sample matrix
#' @param B      number of bootstrap replications
#' @param q      quantile threshold (default 0.5)
#' @param nm     name of D formula in D_formulas (e.g. "D4")
#' @param method hclust linkage for later use (not used here, passed through)
#' @param verbose logical; print progress every 10 iterations
#' @return d x d stable dissimilarity matrix D*
compute_D_star <- function(U, B = 200, q = 0.5, nm = "D1",
                           verbose = TRUE) {
  n <- nrow(U)
  d <- ncol(U)
  d_func <- D_formulas[[nm]]
  
  # Accumulate B dissimilarity matrices as a 3-D array (d x d x B)
  D_array <- array(NA_real_, dim = c(d, d, B))
  
  for (b in seq_len(B)) {
    if (verbose && b %% 10 == 0)
      cat("  Bootstrap iteration", b, "/", B, "\n")
    
    # Step 1 (lines 3-10 of Algorithm 3):
    #   resample rows → AR_b → D_b
    idx   <- sample(seq_len(n), n, replace = TRUE)
    U_b   <- U[idx, , drop = FALSE]
    AR_b  <- compute_AR_matrix(U_b, q)
    D_b   <- compute_D(AR_b, d_func)
    D_array[, , b] <- D_b
  }
  
  # Step 2 (lines 13-16): D*_ij = median over b
  D_star <- apply(D_array, c(1, 2), median)
  diag(D_star) <- 0
  return(D_star)
}

# STEP 4: Cluster dendrogram, select ============================================================

#' @param D          symmetric dissimilarity matrix
#' @param dof_true   true dof vector (for label colouring)
#' @param method     hclust linkage method
#' @return hclust object
plot_dendrogram <- function(D, dof_true, method = "average") {
  d        <- nrow(D)
  labels   <- paste0("X", seq_len(d), " (", dof_true, ")")
  rownames(D) <- colnames(D) <- labels
  
  hc        <- hclust(as.dist(D), method = method)
  dend_data <- dendro_data(hc, type = "rectangle")
  
  # Map true dof to group labels for colouring
  unique_dof  <- sort(unique(dof_true))
  group_map   <- setNames(paste0("nu==", unique_dof), unique_dof)
  leaf_colors <- data.frame(
    label    = labels,
    dof      = dof_true,
    stringsAsFactors = FALSE
  )
  
  leaf_data <- dend_data$labels %>%
    left_join(leaf_colors, by = "label")
  
  # Cyan palette: one shade per unique dof value
  cyan_shades <- c("#082830", "#126b8a", "#1faced", "#82e6f5")
  color_vals  <- setNames(
    cyan_shades[seq_along(unique_dof)],
    as.character(unique_dof)
  )
  
  p <- ggplot() +
    geom_segment(data = dend_data$segments,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "cyan4", linewidth = 0.7) +
    geom_text(data = leaf_data,
              aes(x = x, y = -0.003, label = label,
                  color = factor(dof)),
              size = 3, vjust = 1) +
    scale_color_manual(
      values = color_vals,
      name   = expression(nu ~ "(true)"),
      labels = sapply(unique_dof,
                      function(v) bquote(nu == .(v)))
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.18, 0.05))) +
    labs(
      # title    = expression("Dendrogram: " ~
      #                         d[ij] ==
      #                         group("|", log(zeta[0.5]), "|")),
      subtitle = paste0(
                        # "n = ", nrow(result$U),
                        " linkage: ", method,
                        " | true dof: (",
                        paste(dof_true, collapse = ","), ")"),
      x = NULL,
      y = "Dissimilarity"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title         = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle      = element_text(hjust = 0.5, color = "gray40"),
      axis.text.x        = element_blank(),
      axis.ticks.x       = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.minor   = element_blank(),
      legend.position    = "right"
    )
  
  print(p)
  
  return(hc)
}

## HELPER: select K* by Knee on WCSS and by min-AIC==============================================================================

#' @param D_star   d x d stable dissimilarity matrix
#' @param hc_star  hclust on D_star
#' @param U        original n x d data (for AIC_BIC)
#' @param K_range  integer vector of K values to evaluate
#' @param var_labs character vector of variable labels
#' @param time_selection logical; wrap selection in proc.time?
#' @return list with K_knee, K_aic, wcss_vals, aic_vals, plots
select_K_star <- function(D_star, hc_star, U, K_range = 2:7,
                          var_labs = NULL, verbose = TRUE) {
  d <- nrow(D_star)
  if (is.null(var_labs)) var_labs <- paste0("X", seq_len(d))
  
  wcss_vals <- numeric(length(K_range))
  aic_vals  <- numeric(length(K_range))
  
  # The D* diagonal vector is used as "data" for WCSS
  # (lower-triangle distances as a vector, keeping structure consistent)
  D_vec <- D_star[lower.tri(D_star)]   # length d*(d-1)/2
  
  cat("  Evaluating K =", paste(K_range, collapse = ", "), "...\n")
  
  for (idx in seq_along(K_range)) {
    k <- K_range[idx]
    
    # --- WCSS on D* lower-triangle -------------------------------------------
    wb <- WCSS_BallHall(D_vec, k, hc_star)
    wcss_vals[idx] <- wb[1]   # total WCSS
    
    # --- AIC via gStudent copula on U ----------------------------------------
    ab <- tryCatch(
      AIC_BIC(U, k, nrow(U), hc_star),
      error = function(e) {
        cat("    AIC_BIC failed for k =", k, ":", conditionMessage(e), "\n")
        c(NA_real_, NA_real_)
      }
    )
    aic_vals[idx] <- ab[1]
  }
  
  # --- Knee on WCSS -----------------------------------------------------------
  knee_res <- find_knee(K_range, wcss_vals)
  K_knee   <- knee_res$K_opt
  
  # --- min-AIC ----------------------------------------------------------------
  valid_aic <- !is.na(aic_vals)
  K_aic <- if (any(valid_aic)) {
    K_range[which.min(aic_vals[valid_aic])]
  } else {
    NA_integer_
  }
  
  cat("  K* (Knee-WCSS) =", K_knee, "\n")
  cat("  K* (min-AIC)   =", K_aic,  "\n")
  
  return(list(
    K_knee    = K_knee,
    K_aic     = K_aic,
    wcss_vals = wcss_vals,
    aic_vals  = aic_vals,
    K_range   = K_range,
    knee_res  = knee_res
  ))
}




# 1 run without bootstrapping, just simulate -> AR -> D -> cluster============================================================

#' Full pipeline: simulate -> AR matrix -> D matrix -> cluster
#' @param n        sample size
#' @param dof_vec  true dof vector (length d)
#' @param Sigma    d x d correlation matrix
#' @param nm       d_func used to calculate D (must be a name in d_funcs, default "D1")
#' @param q        AR quantile threshold (default 0.5)
#' @param method   hclust linkage (default "average")
#' @return list(U, AR, D, hc)
grouped_t_AR_pipeline <- function(n, dof_vec, Sigma, nm, 
                                  q = 0.5, method = "average") {
  cat("Step 1: Simulating grouped-t copula (n =", n, ", d =",
      length(dof_vec), ")...\n")
  U  <- sim_grouped_t_copula(n, dof_vec, Sigma)
  
  cat("Step 2: Computing empirical AR matrix (q =", q, ")...\n")
  AR <- compute_AR_matrix(U, q)
  
  cat("Step 3: Building dissimilarity matrix D...\n")
  D <- compute_D(AR, D_formulas[[nm]])
  
  cat("Step 4: Clustering and plotting...\n")
  hc <- plot_dendrogram(D, dof_vec, method)
  
  return(invisible(list(U = U, AR = AR, D = D, hc = hc)))
}


library(pheatmap)


## SINGLE BOOT ITERATION   ======

bootstrap_one <- function(U, K, q = 0.5, method = "average",
                          d_funcs = list(D1 = D_formulas$D1)) {
  n    <- nrow(U)
  U_b  <- U[sample(seq_len(n), n, replace = TRUE), ]
  AR_b <- compute_AR_matrix(U_b, q)
  
  results <- list()
  for (nm in names(d_funcs)) {
    D       <- compute_D(AR_b, d_funcs[[nm]])
    hc      <- hclust(as.dist(D), method = method)
    results[[paste0("hc_",  nm)]]     <- hc
    results[[paste0("labels_", nm)]]  <- cutree(hc, k = K)
  }
  return(results)
}





#' @param M       d x d consensus frequency matrix
#' @param K       number of clusters
#' @param title   plot title string
#' @return hclust object on consensus matrix

## Build consensus frequency matrix============================================================

#' @param label_mat  d x B matrix of cluster labels (one column per bootstrap)
#' @return d x d frequency matrix M (proportion of times i,j co-clustered)
build_consensus_matrix <- function(label_mat) {
  d <- nrow(label_mat)
  B <- ncol(label_mat)
  M <- matrix(0, nrow = d, ncol = d)
  
  for (b in seq_len(B)) {
    cl <- label_mat[, b]
    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        if (cl[i] == cl[j]) M[i, j] <- M[i, j] + 1
      }
    }
  }
  M / B   # convert to frequency
}
plot_consensus <- function(M, K, title = "Consensus Matrix") {
  # Heatmap
  pheatmap(
    M,
    cluster_rows            = TRUE,
    cluster_cols            = TRUE,
    display_numbers         = FALSE,
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    clustering_method       = "ward.D2",
    cutree_rows             = K,
    cutree_cols             = K,
    show_rownames           = TRUE,
    show_colnames           = TRUE,
    main                    = paste0(title, " (K = ", K, ")"),
    color = colorRampPalette(c("white", "yellow", "orange", "red"))(100)
  )
  
  # Consensus dendrogram
  hc_cons <- hclust(dist(M, method = "euclidean"), method = "ward.D2")
  plot(hc_cons, main = paste0(title, " — Dendrogram (K = ", K, ")"),
       xlab = "", sub = "")
  rect.hclust(hc_cons, k = K, border = "cyan4")
  
  return(invisible(hc_cons))
}


# Boot+consensus -> cluster HEATMAP + DENDROGRAM============================================================

#' @param U        n x d copula sample (from grouped_t_AR_pipeline)
#' @param K        number of clusters
#' @param B        number of bootstrap iterations
#' @param q        AR quantile (default 0.5)
#' @param method   hclust linkage (default "average")
#' @param var_labs optional character vector of variable labels (length d)
#' @return list(M1, M2, hc_cons1, hc_cons2)

bootstrap_consensus_pipeline <- function(U, K, B = 200,
                                         q = 0.5, method = "average",
                                         d_funcs = list(D1 = D_formulas$D1),
                                         var_labs = NULL) {
  d <- ncol(U)
  if (is.null(var_labs)) var_labs <- paste0("X", seq_len(d))
    
  # Initialise one d x B label matrix per D formula
  label_mats <- lapply(names(d_funcs), function(nm) matrix(NA, nrow = d, ncol = B))
  names(label_mats) <- names(d_funcs)
  
  cat("Running", B, "bootstrap iterations...\n")
  for (b in seq_len(B)) {
    if (b %% 5 == 0) cat("  iteration", b, "/", B, "\n")
    boot <- bootstrap_one(U, K, q, method, d_funcs)
    for (nm in names(d_funcs)) {
      label_mats[[nm]][, b] <- boot[[paste0("labels_", nm)]]
    }
  }
  
  out <- list()
  for (nm in names(d_funcs)) {
    cat("Building consensus matrix for", nm, "...\n")
    M <- build_consensus_matrix(label_mats[[nm]])
    rownames(M) <- colnames(M) <- var_labs
    out[[paste0("M_",  nm)]]       <- M
    out[[paste0("hc_cons_", nm)]]  <- plot_consensus(M, K, title = nm)
  }
  
  return(invisible(out))
  }
# Consensus: euclidean + ward.D2, is it good? 


# Boot+median -> cluster  HEATMAP + DENDROGRAM=================================================================
# Untitile 1

