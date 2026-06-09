# ==============================================================================
# FILE: Bootstrap_AR_Clustering_Algorithm3.R
# DESCRIPTION: Implements Algorithm 3 — Bootstrap-Enhanced Asymmetry-Based
#              Clustering on top of the existing AR pipeline and cluster
#              evaluation utilities.
#
# DEPENDS ON:
#   - AR_method_pipline_script.R   (sim, AR, D, dendrogram helpers)
#   - Cluster_Evaluation_Metrics.R (WCSS_BallHall, AIC_BIC, find_knee)
#
# MAIN FUNCTION:
#   bootstrap_AR_clustering()  — full Algorithm 3 pipeline (single run)
#
# OUTPUT:
#   - D*  : stable (median-aggregated) dissimilarity matrix
#   - hc* : hclust object on D*
#   - K*  : optimal cluster count (Knee-WCSS  AND  min-AIC)
#   - S   : final group assignment vector
#   - v_hat : fitted gStudent copula parameters
#   - ARI : Adjusted Rand Index vs. true groupings
#   - Plots: Elbow curve, AIC curve, final dendrogram
# ==============================================================================

# ── 0. Source dependencies ────────────────────────────────────────────────────
source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/chapter4/AR method pipline script.R")
source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/Functions/Cluster_Evaluation_Metrics.R")

# Extra packages
library(mclust)   # adjustedRandIndex()
library(nvmix)    # fitgStudentcopula()

# ==============================================================================
# HELPER: compute D* via median aggregation across B bootstrap dissimilarity
#         matrices (Algorithm 3, Steps 1–2)
# ==============================================================================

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


# ==============================================================================
# HELPER: select K* by Knee on WCSS and by min-AIC
# ==============================================================================

#' @param D_star   d x d stable dissimilarity matrix
#' @param hc_star  hclust on D_star
#' @param U        original n x d data (for AIC_BIC)
#' @param K_range  integer vector of K values to evaluate
#' @param var_labs character vector of variable labels
#' @param time_selection logical; wrap selection in proc.time?
#' @return list with K_knee, K_aic, wcss_vals, aic_vals, plots
select_K_star <- function(D_star, hc_star, U, K_range = 2:8,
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
    wcss_vals[idx] <- wb["Total_WCSS"]   # total WCSS
    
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


# ==============================================================================
# PLOT HELPERS
# ==============================================================================

plot_elbow <- function(K_range, wcss_vals, K_knee) {
  df <- data.frame(K = K_range, WCSS = wcss_vals)
  p <- ggplot(df, aes(x = K, y = WCSS)) +
    geom_line(color = "steelblue", linewidth = 0.9) +
    geom_point(color = "steelblue", size = 2.5) +
    geom_vline(xintercept = K_knee, linetype = "dashed",
               color = "tomato", linewidth = 0.8) +
    annotate("text", x = K_knee + 0.15, y = max(wcss_vals) * 0.97,
             label = paste0("K* = ", K_knee), color = "tomato",
             hjust = 0, size = 3.5) +
    labs(title = "K Selection — Elbow (WCSS)",
         x = "Number of clusters K", y = "Total WCSS") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(p)
}

plot_aic <- function(K_range, aic_vals, K_aic) {
  df <- data.frame(K = K_range, AIC = aic_vals)
  p <- ggplot(df, aes(x = K, y = AIC)) +
    geom_line(color = "darkorchid", linewidth = 0.9) +
    geom_point(color = "darkorchid", size = 2.5) +
    geom_vline(xintercept = K_aic, linetype = "dashed",
               color = "tomato", linewidth = 0.8) +
    annotate("text", x = K_aic + 0.15, y = max(aic_vals, na.rm = TRUE) * 0.97,
             label = paste0("K* = ", K_aic), color = "tomato",
             hjust = 0, size = 3.5) +
    labs(title = "K Selection — min AIC",
         x = "Number of clusters K", y = "AIC") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(p)
}

plot_final_dendrogram <- function(D_star, S, dof_true, method, K_star,
                                  var_labs = NULL) {
  d <- nrow(D_star)
  if (is.null(var_labs)) var_labs <- paste0("X", seq_len(d))
  rownames(D_star) <- colnames(D_star) <- var_labs
  
  hc <- hclust(as.dist(D_star), method = method)
  dend_data <- dendro_data(hc, type = "rectangle")
  
  unique_dof <- sort(unique(dof_true))
  leaf_colors <- data.frame(label = var_labs, dof = dof_true,
                            stringsAsFactors = FALSE)
  leaf_data <- dend_data$labels %>%
    left_join(leaf_colors, by = "label")
  
  cyan_shades <- c("#082830", "#126b8a", "#1faced", "#82e6f5")
  color_vals  <- setNames(cyan_shades[seq_along(unique_dof)],
                          as.character(unique_dof))
  
  p <- ggplot() +
    geom_segment(data = dend_data$segments,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "cyan4", linewidth = 0.7) +
    geom_text(data = leaf_data,
              aes(x = x, y = -0.003, label = label, color = factor(dof)),
              size = 3, vjust = 1) +
    scale_color_manual(
      values = color_vals,
      name   = expression(nu ~ "(true)"),
      labels = sapply(unique_dof, function(v) bquote(nu == .(v)))
    ) +
    scale_y_continuous(expand = expansion(mult = c(0.18, 0.05))) +
    labs(
      title    = paste0("Bootstrap-Stable Dendrogram  (K* = ", K_star, ")"),
      subtitle = paste0("D* via median aggregation | linkage: ", method,
                        " | true dof: (", paste(dof_true, collapse = ","), ")"),
      x = NULL, y = "Dissimilarity (D*)"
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
  return(invisible(hc))
}


# ==============================================================================
# MAIN FUNCTION: bootstrap_AR_clustering()   ← Algorithm 3, full single run
# ==============================================================================

#' Bootstrap-Enhanced Asymmetry-Based Clustering (Algorithm 3, single run)
#'
#' @param U          n x d copula sample (e.g. from grouped_t_AR_pipeline)
#' @param dof_true   true dof vector for ARI calculation and label colouring
#' @param B          number of bootstrap replications (default 200)
#' @param q          AR quantile threshold (default 0.5)
#' @param nm         D formula name in D_formulas, e.g. "D4"
#' @param method     hclust linkage method (default "complete")
#' @param K_range    integer vector of candidate K values (default 2:7)
#' @param var_labs   optional variable label vector (length d)
#' @param time_boot  logical; if TRUE, measure and report bootstrap wall time
#'
#' @return invisible list:
#'   D_star, hc_star, K_knee, K_aic, S_knee, S_aic,
#'   fit_knee, fit_aic, ARI_knee, ARI_aic,
#'   wcss_vals, aic_vals, elapsed_boot (or NULL)
bootstrap_AR_clustering <- function(U,
                                    dof_true,
                                    B        = 200,
                                    q        = 0.5,
                                    nm       = "D1",
                                    method   = "complete",
                                    K_range  = 2:7,
                                    var_labs = NULL,
                                    time_boot = FALSE) {
  
  d <- ncol(U)
  if (is.null(var_labs)) var_labs <- paste0("X", seq_len(d))
  
  # ── Step 1 & 2: Bootstrap → D* ──────────────────────────────────────────────
  cat("\n=== Algorithm 3: Bootstrap-Enhanced AR Clustering ===\n")
  cat("Step 1-2: Computing D* via", B, "bootstrap replications (nm =", nm,
      ", q =", q, ")...\n")
  
  if (time_boot) {
    t0 <- proc.time()
  }
  
  D_star <- compute_D_star(U, B = B, q = q, nm = nm, verbose = TRUE)
  
  if (time_boot) {
    elapsed_boot <- (proc.time() - t0)[["elapsed"]]
    cat(sprintf("  Bootstrap wall time: %.1f seconds\n", elapsed_boot))
  } else {
    elapsed_boot <- NULL
  }
  
  # ── Step 3: Cluster on D* ───────────────────────────────────────────────────
  cat("\nStep 3: Hierarchical clustering on D* (method =", method, ")...\n")
  rownames(D_star) <- colnames(D_star) <- var_labs
  hc_star <- hclust(as.dist(D_star), method = method)
  
  # ── Step 4a: Select K* ──────────────────────────────────────────────────────
  cat("\nStep 4: Selecting optimal K*...\n")
  sel <- select_K_star(D_star, hc_star, U,
                       K_range  = K_range,
                       var_labs = var_labs,
                       verbose  = TRUE)
  
  K_knee <- sel$K_knee
  K_aic  <- sel$K_aic
  
  # ── Step 4b: Cut tree → S ───────────────────────────────────────────────────
  S_knee <- cutree(hc_star, k = K_knee)
  S_aic  <- if (!is.na(K_aic)) cutree(hc_star, k = K_aic) else NA
  
  cat("\nFinal group assignments (Knee):", S_knee, "\n")
  if (!is.na(K_aic))
    cat("Final group assignments (AIC) :", S_aic,  "\n")
  
  # ── Step 4c: Fit gStudent copula → v_hat ────────────────────────────────────
  cat("\nFitting gStudent copula (Knee, K =", K_knee, ")...\n")
  fit_knee <- tryCatch(
    fitgStudentcopula(U, groupings = S_knee,
                      df.init = rep(5, K_knee),
                      fit.method = "joint-MLE"),
    error = function(e) {
      cat("  fitgStudentcopula (Knee) failed:", conditionMessage(e), "\n")
      NULL
    }
  )
  if (!is.null(fit_knee))
    cat("  v_hat (Knee):", round(fit_knee$df, 3), "\n")
  
  fit_aic <- NULL
  if (!is.na(K_aic) && K_aic != K_knee) {
    cat("Fitting gStudent copula (AIC,  K =", K_aic, ")...\n")
    fit_aic <- tryCatch(
      fitgStudentcopula(U, groupings = S_aic,
                        df.init = rep(5, K_aic),
                        fit.method = "joint-MLE"),
      error = function(e) {
        cat("  fitgStudentcopula (AIC) failed:", conditionMessage(e), "\n")
        NULL
      }
    )
    if (!is.null(fit_aic))
      cat("  v_hat (AIC) :", round(fit_aic$df, 3), "\n")
  }
  
  # ── ARI vs. true groupings ──────────────────────────────────────────────────
  # Convert dof_true to integer group labels (same method as sim_grouped_t_copula)
  true_groups  <- as.integer(factor(dof_true, levels = unique(dof_true)))
  
  ARI_knee <- adjustedRandIndex(S_knee, true_groups)
  ARI_aic  <- if (!is.na(K_aic)) adjustedRandIndex(S_aic,  true_groups) else NA
  
  cat(sprintf("\nARI (Knee, K=%d): %.4f\n", K_knee, ARI_knee))
  if (!is.na(K_aic))
    cat(sprintf("ARI (AIC,  K=%d): %.4f\n", K_aic, ARI_aic))
  
  # ── Plots ────────────────────────────────────────────────────────────────────
  cat("\nGenerating plots...\n")
  
  # 1. Elbow (WCSS) curve
  plot_elbow(sel$K_range, sel$wcss_vals, K_knee)
  
  # 2. AIC curve
  if (any(!is.na(sel$aic_vals)) && !is.na(K_aic))
    plot_aic(sel$K_range, sel$aic_vals, K_aic)
  
  # 3. Final dendrogram (use K_knee as the displayed cut; annotate both)
  plot_final_dendrogram(D_star, S_knee, dof_true, method, K_knee, var_labs)
  
  # ── Summary table ────────────────────────────────────────────────────────────
  cat("\n─────────────────────────────────────────────────\n")
  cat("SUMMARY\n")
  cat("─────────────────────────────────────────────────\n")
  cat(sprintf("  Bootstrap replications B : %d\n", B))
  cat(sprintf("  D formula                : %s\n", nm))
  cat(sprintf("  Linkage method           : %s\n", method))
  cat(sprintf("  K* (Knee-WCSS)           : %d  | ARI = %.4f\n",
              K_knee, ARI_knee))
  if (!is.na(K_aic))
    cat(sprintf("  K* (min-AIC)             : %d  | ARI = %.4f\n",
                K_aic, ARI_aic))
  if (time_boot)
    cat(sprintf("  Bootstrap wall time      : %.1f sec\n", elapsed_boot))
  cat("─────────────────────────────────────────────────\n\n")
  
  return(invisible(list(
    D_star       = D_star,
    hc_star      = hc_star,
    K_knee       = K_knee,
    K_aic        = K_aic,
    S_knee       = S_knee,
    S_aic        = S_aic,
    fit_knee     = fit_knee,
    fit_aic      = fit_aic,
    ARI_knee     = ARI_knee,
    ARI_aic      = ARI_aic,
    wcss_vals    = sel$wcss_vals,
    aic_vals     = sel$aic_vals,
    K_range      = sel$K_range,
    elapsed_boot = elapsed_boot
  )))
}


# ==============================================================================
# RUN — single execution per your parameters
# ==============================================================================

set.seed(2026)
dof_true <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)
d        <- length(dof_true)
Sigma    <- matrix(0.70, nrow = d, ncol = d)
diag(Sigma) <- 1

# Step 0: simulate data (reuse existing pipeline for data generation)
result <- grouped_t_AR_pipeline(
  n       = 2500,
  dof_vec = dof_true,
  Sigma   = Sigma,
  nm      = "D1",
  q       = 0.5,
  method  = "complete"
)

var_labs <- paste0("X", seq_len(d), "(", dof_true, ")")

# Step 1–4: full Algorithm 3
boot_result <- bootstrap_AR_clustering(
  U         = result$U,
  dof_true  = dof_true,
  B         = 200,
  q         = 0.5,
  nm        = "D1",          # same D formula as above
  method    = "complete",
  K_range   = 2:7,
  var_labs  = var_labs,
  time_boot = TRUE            # set FALSE to skip timing
)