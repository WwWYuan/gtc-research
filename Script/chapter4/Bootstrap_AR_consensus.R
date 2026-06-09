# ==============================================================================
# FILE: Bootstrap_Consensus_AR_Algorithm3_v2.R
#
# IMPLEMENTS: Algorithm 3 — Consensus-Matrix variant
#
#   Step 1 : For each bootstrap b = 1..B:
#              U_b = resample(U)  →  AR_b  →  D_b
#              hc_b = hclust(as.dist(D_b), method = boot_link)   [STORED]
#
#   Step 2 : For each candidate K = k:
#              label_mat[, b] = cutree(hc_b, k)          ← d × B label matrix
#              M_k = build_consensus_matrix(label_mat)    ← d × d co-cluster freq
#              hc_cons_k = hclust(dist(M_k, "euclidean"), "ward.D2")
#              S_k = cutree(hc_cons_k, k)                 ← final grouping
#
#   Step 3 : Cluster on D_b (done per bootstrap above, reused here)
#
#   Step 4 : Select K* via
#              (a) Knee on WCSS(U, S_k)  — column-clustering WCSS on raw U
#              (b) min AIC from fitgStudentcopula(U, S_k)
#            Cut → S_{K*} → fit gStudent copula → report ARI vs. true groups
#
# DEPENDS:
#   AR_method_pipline_script.R      (sim, AR, D, plot helpers)
#   Cluster_Evaluation_Metrics_v2.R (WCSS_BallHall col-version, AIC_BIC, find_knee)
#
# TWO MODES (controlled by  run_mode  at the bottom of this file):
#   "debug" — small B / n, browser() checkpoints, verbose printing
#   "full"  — production run with your actual parameters
# ==============================================================================


# ── 0. Dependencies ───────────────────────────────────────────────────────────
source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/chapter4/AR method pipline script.R")
source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/Functions/Cluster_Evaluation_Metrics.R")

library(mclust)    # adjustedRandIndex()
library(nvmix)     # fitgStudentcopula()


# ==============================================================================
# CORE FUNCTION 1 — bootstrap loop (Steps 1–2)
#   Returns: list(hc_list, label_arrays, consensus_results)
# ==============================================================================

#' Run bootstrap loop and build per-K consensus matrices
#'
#' @param U          n x d copula sample
#' @param B          number of bootstrap replications
#' @param q          AR quantile threshold (default 0.5)
#' @param nm         D formula name, e.g. "D4"
#' @param boot_link  hclust linkage for each bootstrap D_b (default "ward.D2")
#' @param K_range    integer vector of candidate K values
#' @param var_labs   optional character labels for variables
#' @param debug      logical; if TRUE inserts browser() at key checkpoints
#' @param verbose    logical; print iteration progress
#'
#' @return list with slots:
#'   hc_list        — list of B hclust objects (one per bootstrap)
#'   label_arrays   — named list; for each k, a d × B label matrix
#'   consensus      — named list; for each k:
#'                      M_k, hc_cons, S_k
run_bootstrap_consensus <- function(U,
                                    B          = 200,
                                    q          = 0.5,
                                    nm         = "D1",
                                    boot_link  = "ward.D2",
                                    K_range    = 2:8,
                                    var_labs   = NULL,
                                    debug      = FALSE,
                                    verbose    = TRUE) {
  
  n      <- nrow(U)
  d      <- ncol(U)
  d_func <- D_formulas[[nm]]
  
  if (is.null(var_labs)) var_labs <- paste0("X", seq_len(d))
  
  # ── Step 1: B bootstrap hclust objects ──────────────────────────────────────
  hc_list <- vector("list", B)
  
  if (verbose) cat("Step 1: Bootstrap loop (B =", B, ", nm =", nm,
                   ", boot_link =", boot_link, ")...\n")
  
  for (b in seq_len(B)) {
    
    if (verbose && b %% 10 == 0)
      cat("  iteration", b, "/", B, "\n")
    
    idx  <- sample(seq_len(n), n, replace = TRUE)
    U_b  <- U[idx, , drop = FALSE]
    AR_b <- compute_AR_matrix(U_b, q)
    D_b  <- compute_D(AR_b, d_func)
    
    hc_list[[b]] <- hclust(as.dist(D_b), method = boot_link)
    
    # DEBUG CHECKPOINT A — inspect first bootstrap in detail
    if (debug && b == 1L) {
      cat("\n[DEBUG checkpoint A] b=1: first bootstrap objects available.\n")
      cat("  Inspect: U_b, AR_b, D_b, hc_list[[1]]\n")
      cat("  Try: round(D_b, 4) | plot(hc_list[[1]]) | range(AR_b)\n\n")
      browser()
    }
  }
  
  # ── Step 2: Per-K consensus matrices ────────────────────────────────────────
  if (verbose) cat("\nStep 2: Building consensus matrices for K in",
                   paste(K_range, collapse = " "), "...\n")
  
  label_arrays    <- setNames(vector("list", length(K_range)), as.character(K_range))
  consensus_res   <- setNames(vector("list", length(K_range)), as.character(K_range))
  
  for (k in K_range) {
    
    if (verbose) cat("  K =", k, "... ")
    
    # d × B label matrix
    lab_mat <- matrix(NA_integer_, nrow = d, ncol = B)
    rownames(lab_mat) <- var_labs
    for (b in seq_len(B))
      lab_mat[, b] <- cutree(hc_list[[b]], k = k)
    
    label_arrays[[as.character(k)]] <- lab_mat
    
    # Consensus matrix M_k
    M_k <- build_consensus_matrix(lab_mat)      # uses existing helper
    rownames(M_k) <- colnames(M_k) <- var_labs
    
    # Final grouping from consensus
    hc_cons_k <- hclust(dist(M_k, method = "euclidean"), method = "ward.D2")
    S_k       <- cutree(hc_cons_k, k = k)
    names(S_k) <- var_labs
    
    consensus_res[[as.character(k)]] <- list(M_k      = M_k,
                                             hc_cons  = hc_cons_k,
                                             S_k      = S_k)
    
    if (verbose) cat("done. Group sizes:", table(S_k), "\n")
    
    # DEBUG CHECKPOINT B — inspect M_k and S_k for each K
    if (debug) {
      cat("\n[DEBUG checkpoint B] K =", k, ": consensus objects ready.\n")
      cat("  Inspect: lab_mat | M_k | S_k | hc_cons_k\n")
      cat("  Try: round(M_k, 3) | table(S_k) | pheatmap(M_k)\n\n")
      browser()
    }
  }
  
  return(list(hc_list      = hc_list,
              label_arrays = label_arrays,
              consensus    = consensus_res))
}


# ==============================================================================
# CORE FUNCTION 2 — K* selection (Step 4)
# ==============================================================================

#' Select optimal K* from pre-built consensus results
#'
#' @param consensus_res  output$consensus from run_bootstrap_consensus()
#' @param U              original n x d data (for WCSS and AIC)
#' @param K_range        must match what was used in run_bootstrap_consensus()
#' @param debug          logical; browser() after metric collection
#'
#' @return list: K_knee, K_aic, wcss_vals, aic_vals, sel_details
select_K_consensus <- function(consensus_res,
                               U,
                               K_range = 2:7,
                               debug   = FALSE) {
  
  n          <- nrow(U)
  wcss_vals  <- numeric(length(K_range))
  aic_vals   <- numeric(length(K_range))
  
  cat("\nStep 4: Evaluating K* selection metrics...\n")
  
  for (idx in seq_along(K_range)) {
    k   <- K_range[idx]
    res <- consensus_res[[as.character(k)]]
    
    # (a) WCSS — column-clustering on raw U with S_k from consensus
    wb <- WCSS_BallHall(U, k, res$hc_cons)
    wcss_vals[idx] <- wb["Total_WCSS"]
    
    # (b) AIC — fit gStudent copula; AIC_BIC internally cuts hc_cons at k
    ab <- tryCatch(
      AIC_BIC(U, k, n, res$hc_cons),
      error = function(e) {
        cat("  AIC_BIC failed for k =", k, ":", conditionMessage(e), "\n")
        c(AIC = NA_real_, BIC = NA_real_)
      }
    )
    aic_vals[idx] <- ab["AIC"]
    
    cat(sprintf("  K = %d | WCSS = %.2f | AIC = %.2f\n",
                k, wcss_vals[idx], aic_vals[idx]))
  }
  
  # Knee on WCSS
  knee_res <- find_knee(K_range, wcss_vals)
  K_knee   <- knee_res$K_opt
  
  # min AIC
  valid     <- !is.na(aic_vals)
  K_aic     <- if (any(valid)) K_range[valid][which.min(aic_vals[valid])] else NA_integer_
  
  cat(sprintf("\n  K* (Knee-WCSS) = %d\n",  K_knee))
  cat(sprintf("  K* (min-AIC)   = %s\n",
              ifelse(is.na(K_aic), "NA", as.character(K_aic))))
  
  # DEBUG CHECKPOINT C — inspect metric vectors
  if (debug) {
    cat("\n[DEBUG checkpoint C] K* selection metrics ready.\n")
    cat("  Inspect: wcss_vals | aic_vals | knee_res\n\n")
    browser()
  }
  
  return(list(K_knee    = K_knee,
              K_aic     = K_aic,
              wcss_vals = wcss_vals,
              aic_vals  = aic_vals,
              K_range   = K_range,
              knee_res  = knee_res))
}


# ==============================================================================
# PLOT HELPERS  (Elbow, AIC curve, final dendrogram)
# ==============================================================================

plot_elbow_consensus <- function(K_range, wcss_vals, K_knee) {
  df <- data.frame(K = K_range, WCSS = wcss_vals)
  p  <- ggplot(df, aes(x = K, y = WCSS)) +
    geom_line(color = "steelblue", linewidth = 0.9) +
    geom_point(color = "steelblue", size = 2.5) +
    geom_vline(xintercept = K_knee, linetype = "dashed",
               color = "tomato", linewidth = 0.8) +
    annotate("text", x = K_knee + 0.12,
             y = max(wcss_vals) * 0.97,
             label = paste0("K* = ", K_knee),
             color = "tomato", hjust = 0, size = 3.5) +
    labs(title = "K Selection — Elbow (WCSS on raw U)",
         x = "Number of clusters K", y = "Total WCSS") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(p)
}

plot_aic_consensus <- function(K_range, aic_vals, K_aic) {
  df <- data.frame(K = K_range, AIC = aic_vals)
  p  <- ggplot(df, aes(x = K, y = AIC)) +
    geom_line(color = "darkorchid", linewidth = 0.9) +
    geom_point(color = "darkorchid", size = 2.5) +
    geom_vline(xintercept = K_aic, linetype = "dashed",
               color = "tomato", linewidth = 0.8) +
    annotate("text", x = K_aic + 0.12,
             y = max(aic_vals, na.rm = TRUE) * 0.97,
             label = paste0("K* = ", K_aic),
             color = "tomato", hjust = 0, size = 3.5) +
    labs(title = "K Selection — min AIC (gStudent Copula)",
         x = "Number of clusters K", y = "AIC") +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  print(p)
}

plot_consensus_dendrogram <- function(consensus_res, K_star, dof_true,
                                      var_labs = NULL) {
  d      <- length(dof_true)
  if (is.null(var_labs)) var_labs <- paste0("X", seq_len(d))
  
  res       <- consensus_res[[as.character(K_star)]]
  M_k       <- res$M_k
  hc_cons   <- res$hc_cons
  S_k       <- res$S_k
  
  dend_data   <- dendro_data(hc_cons, type = "rectangle")
  unique_dof  <- sort(unique(dof_true))
  leaf_colors <- data.frame(label = var_labs, dof = dof_true,
                            stringsAsFactors = FALSE)
  leaf_data   <- dend_data$labels %>% left_join(leaf_colors, by = "label")
  
  cyan_shades <- c("#082830", "#126b8a", "#1faced", "#82e6f5")
  color_vals  <- setNames(cyan_shades[seq_along(unique_dof)],
                          as.character(unique_dof))
  
  p <- ggplot() +
    geom_segment(data = dend_data$segments,
                 aes(x = x, y = y, xend = xend, yend = yend),
                 color = "cyan4", linewidth = 0.7) +
    geom_text(data = leaf_data,
              aes(x = x, y = -0.005, label = label, color = factor(dof)),
              size = 3, vjust = 1) +
    scale_color_manual(values = color_vals,
                       name   = expression(nu ~ "(true)"),
                       labels = sapply(unique_dof,
                                       function(v) bquote(nu == .(v)))) +
    scale_y_continuous(expand = expansion(mult = c(0.18, 0.05))) +
    labs(title    = paste0("Consensus Dendrogram  (K* = ", K_star, ")"),
         subtitle = paste0("Consensus: euclidean + ward.D2",
                           " | true dof: (", paste(dof_true, collapse = ","), ")"),
         x = NULL, y = "Distance on M_k") +
    theme_bw(base_size = 11) +
    theme(plot.title         = element_text(hjust = 0.5, face = "bold"),
          plot.subtitle      = element_text(hjust = 0.5, color = "gray40"),
          axis.text.x        = element_blank(),
          axis.ticks.x       = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.grid.minor   = element_blank(),
          legend.position    = "right")
  print(p)
}


# ==============================================================================
# MASTER WRAPPER — full Algorithm 3 (consensus variant), single run
# ==============================================================================

#' @param U          n x d copula sample
#' @param dof_true   true dof vector (for ARI and plot labels)
#' @param B          bootstrap replications
#' @param q          AR quantile
#' @param nm         D formula ("D1"–"D4")
#' @param boot_link  hclust linkage for D_b matrices (default "ward.D2")
#' @param K_range    candidate cluster counts
#' @param var_labs   variable label vector
#' @param time_boot  logical; measure bootstrap wall time
#' @param debug      logical; enable browser() checkpoints
#'
#' @return invisible list with all intermediate and final results
bootstrap_consensus_clustering <- function(U,
                                           dof_true,
                                           B         = 200,
                                           q         = 0.5,
                                           nm        = "D4",
                                           boot_link = "ward.D2",
                                           K_range   = 2:7,
                                           var_labs  = NULL,
                                           time_boot = FALSE,
                                           debug     = FALSE) {
  
  d <- ncol(U)
  if (is.null(var_labs)) var_labs <- paste0("X", seq_len(d))
  
  cat("\n=== Algorithm 3 (Consensus AR clustering) ===\n")
  
  # ── Steps 1 & 2 ─────────────────────────────────────────────────────────────
  if (time_boot) t0 <- proc.time()
  
  boot_out <- run_bootstrap_consensus(U,
                                      B         = B,
                                      q         = q,
                                      nm        = nm,
                                      boot_link = boot_link,
                                      K_range   = K_range,
                                      var_labs  = var_labs,
                                      debug     = debug,
                                      verbose   = TRUE)
  
  if (time_boot) {
    elapsed <- (proc.time() - t0)[["elapsed"]]
    cat(sprintf("\n  Bootstrap + consensus wall time: %.1f sec\n", elapsed))
  } else {
    elapsed <- NULL
  }
  
  # ── Step 4: K* selection ────────────────────────────────────────────────────
  sel <- select_K_consensus(boot_out$consensus,
                            U       = U,
                            K_range = K_range,
                            debug   = debug)
  
  K_knee <- sel$K_knee
  K_aic  <- sel$K_aic
  
  # ── Final groupings ─────────────────────────────────────────────────────────
  S_knee <- boot_out$consensus[[as.character(K_knee)]]$S_k
  S_aic  <- if (!is.na(K_aic)) boot_out$consensus[[as.character(K_aic)]]$S_k else NA
  
  # ── Fit gStudent copula ──────────────────────────────────────────────────────
  cat("\nFitting gStudent copula (Knee, K =", K_knee, ")...\n")
  fit_knee <- tryCatch(
    fitgStudentcopula(U, groupings = S_knee,
                      df.init    = rep(5, K_knee),
                      fit.method = "joint-MLE"),
    error = function(e) { cat("  fit failed:", conditionMessage(e), "\n"); NULL }
  )
  if (!is.null(fit_knee))
    cat("  v_hat (Knee):", round(fit_knee$df, 3), "\n")
  
  fit_aic <- NULL
  if (!is.na(K_aic) && K_aic != K_knee) {
    cat("Fitting gStudent copula (AIC,  K =", K_aic,  ")...\n")
    fit_aic <- tryCatch(
      fitgStudentcopula(U, groupings = S_aic,
                        df.init    = rep(5, K_aic),
                        fit.method = "joint-MLE"),
      error = function(e) { cat("  fit failed:", conditionMessage(e), "\n"); NULL }
    )
    if (!is.null(fit_aic))
      cat("  v_hat (AIC) :", round(fit_aic$df, 3), "\n")
  }
  
  # ── ARI ─────────────────────────────────────────────────────────────────────
  true_groups <- as.integer(factor(dof_true, levels = unique(dof_true)))
  ARI_knee    <- adjustedRandIndex(S_knee, true_groups)
  ARI_aic     <- if (!is.na(K_aic)) adjustedRandIndex(S_aic, true_groups) else NA
  
  cat(sprintf("\nARI (Knee, K=%d): %.4f\n", K_knee, ARI_knee))
  if (!is.na(K_aic))
    cat(sprintf("ARI (AIC,  K=%d): %.4f\n", K_aic, ARI_aic))
  
  # ── Plots ────────────────────────────────────────────────────────────────────
  plot_elbow_consensus(sel$K_range, sel$wcss_vals, K_knee)
  
  if (any(!is.na(sel$aic_vals)) && !is.na(K_aic))
    plot_aic_consensus(sel$K_range, sel$aic_vals, K_aic)
  
  plot_consensus_dendrogram(boot_out$consensus, K_knee, dof_true, var_labs)
  
  # ── Summary ──────────────────────────────────────────────────────────────────
  cat("\n─────────────────────────────────────────────────\n")
  cat("SUMMARY — Consensus Variant\n")
  cat("─────────────────────────────────────────────────\n")
  cat(sprintf("  B = %d | D = %s | boot_link = %s\n", B, nm, boot_link))
  cat(sprintf("  K* (Knee-WCSS) = %d  |  ARI = %.4f\n", K_knee, ARI_knee))
  if (!is.na(K_aic))
    cat(sprintf("  K* (min-AIC)   = %d  |  ARI = %.4f\n", K_aic, ARI_aic))
  if (!is.null(elapsed))
    cat(sprintf("  Wall time      = %.1f sec\n", elapsed))
  cat("─────────────────────────────────────────────────\n\n")
  
  return(invisible(list(
    # bootstrap outputs
    hc_list       = boot_out$hc_list,
    label_arrays  = boot_out$label_arrays,
    consensus     = boot_out$consensus,
    # K* selection
    K_knee        = K_knee,
    K_aic         = K_aic,
    sel           = sel,
    # final groupings
    S_knee        = S_knee,
    S_aic         = S_aic,
    # model fits
    fit_knee      = fit_knee,
    fit_aic       = fit_aic,
    # evaluation
    ARI_knee      = ARI_knee,
    ARI_aic       = ARI_aic,
    elapsed       = elapsed
  )))
}


# ==============================================================================
# ── SECTION A: SMALL-SCALE DEBUG RUN ─────────────────────────────────────────
#    Purpose : inspect M_k, S_k, D_b etc. in RStudio debug mode
#    Settings: small B and n so each step is fast
# ==============================================================================

run_debug_test <- function() {
  
  cat("\n====== DEBUG / SMALL-SCALE TEST ======\n")
  
  set.seed(2026)
  dof_true_dbg <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)
  d_dbg        <- length(dof_true_dbg)
  Sigma_dbg    <- matrix(0.70, d_dbg, d_dbg); diag(Sigma_dbg) <- 1
  
  # Small n and B for fast iteration
  result_dbg <- grouped_t_AR_pipeline(
    n       = 300,          # ← small for debug speed
    dof_vec = dof_true_dbg,
    Sigma   = Sigma_dbg,
    nm      = "D1",
    q       = 0.5,
    method  = "complete" # for hclust, e.g. "complete", "average" or "ward.D2"
  )
  
  var_labs_dbg <- paste0("X", seq_len(d_dbg), "(", dof_true_dbg, ")")
  
  # Call with debug = TRUE  →  browser() pauses at checkpoints A, B, C
  # To skip all pauses and just run, set debug = FALSE
  out_dbg <- bootstrap_consensus_clustering(
    U         = result_dbg$U,
    dof_true  = dof_true_dbg,
    B         = 20,           # ← small B for debug speed
    q         = 0.5,
    nm        = "D1",
    boot_link = "ward.D2",
    K_range   = 2:5,          # ← narrow range for speed
    var_labs  = var_labs_dbg,
    time_boot = TRUE,
    debug     = TRUE           # ← SET FALSE to disable all browser() pauses
  )
  
  cat("\nDebug run complete.\n")
  cat("Key objects to inspect afterwards:\n")
  cat("  out_dbg$consensus[['3']]$M_k      — consensus matrix for K=3\n")
  cat("  out_dbg$consensus[['3']]$S_k      — final grouping for K=3\n")
  cat("  out_dbg$label_arrays[['3']]       — d x B label matrix for K=3\n")
  cat("  out_dbg$hc_list[[1]]              — first bootstrap hclust\n")
  cat("  out_dbg$sel$wcss_vals             — WCSS across K_range\n")
  cat("  out_dbg$sel$aic_vals              — AIC  across K_range\n")
  
  return(invisible(out_dbg))
}


# ==============================================================================
# ── SECTION B: FULL PRODUCTION RUN ───────────────────────────────────────────
#    Uses your actual parameters. Returns full result object.
#    To replicate 200 times later, wrap this in a loop / replicate().
# ==============================================================================

run_full <- function(seed = 2026) {
  
  cat("\n====== FULL PRODUCTION RUN ======\n")
  
  set.seed(seed)
  dof_true <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)
  d        <- length(dof_true)
  Sigma    <- matrix(0.70, d, d); diag(Sigma) <- 1
  
  # Simulate data (reuse existing pipeline)
  result <- grouped_t_AR_pipeline(
    n       = 1500,
    dof_vec = dof_true,
    Sigma   = Sigma,
    nm      = "D1",
    q       = 0.5,
    method  = "complete"
  )
  
  var_labs <- paste0("X", seq_len(d), "(", dof_true, ")")
  
  # Full Algorithm 3 — consensus variant
  out <- bootstrap_consensus_clustering(
    U         = result$U,
    dof_true  = dof_true,
    B         = 200,
    q         = 0.5,
    nm        = "D1",
    boot_link = "ward.D2",
    K_range   = 2:7,
    var_labs  = var_labs,
    time_boot = TRUE, 
    debug     = FALSE          # no browser() pauses in production
  )
  
  return(invisible(out))
}


# ==============================================================================
# ── ENTRY POINT — choose which mode to run ───────────────────────────────────
# ==============================================================================

run_mode <- "none"    # ← change to "full" for production run
#   change to "none" to source without running

if (run_mode == "debug") {
  out_debug <- run_debug_test()
} else if (run_mode == "full") {
  out_full  <- run_full(seed = 2026)
}
# run_mode == "none" → just sources functions, nothing executes