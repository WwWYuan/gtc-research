# ==============================================================================
# FILE:    Section_4_3_2_Method1 Example 1 Pipeline30.R
# PURPOSE: Run Algorithm 1 (Method 1, B=1) for R=30 independent replications
#          at N=200. Store all results needed for downstream ARI / K* / S*
#          comparisons.
#
# SEEDS:   set.seed(2000 + r * 100 + 3)  for rep r, N=200 is index i=3.
#          Consistent with Section_1_3_2_BandPlot.R at the N=200 slice.
#
# OUTPUT:  <output_dir>/Method1_Pipeline30_N200.rds
#          A named list with:
#            $nu_hat   matrix [30 x 9]   flat-grouping MLE estimates
#            $K_star_aic   integer [30]       AIC-selected K per rep
#            $K_star_bic   integer [30]       BIC-selected K per rep
#            $S_star_aic   matrix [30 x 9]   group structure vector per rep
#            $S_star_bic   matrix [30 x 9]   group structure vector per rep
#            $nu_star  list   [[30]]      re-estimated nu* (length K_star_aic)
#            $ARI_aic      numeric [30]       ARI vs true structure
#            $ARI_bic      numeric [30]       ARI vs true structure
#            $seeds    integer [30]       seed used per rep (for reproducibility)
#
# DEPENDS: nvmix, mclust, Cluster_Evaluation_Metrics.R
# ==============================================================================


# ── 0. Setup ───────────────────────────────────────────────────────────────────
library(nvmix)
library(mclust)

source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/Functions/Cluster_Evaluation_Metrics.R")

output_dir <- "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter4/"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# ── True DGP parameters ────────────────────────────────────────────────────────
dof_true <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)
grp_true <- c(1, 1, 2, 2, 3, 3,  4,  4,  4)
K_true   <- 4
d        <- length(dof_true)
rho      <- 0.7
P        <- matrix(rho, d, d); diag(P) <- 1
N        <- 200
i_N200   <- 3          # index of N=200 in N_values = c(50,100,200,300,500,1000)
k_values <- seq_len(d) # K candidates: 1..9
R        <- 30


# ── Storage ────────────────────────────────────────────────────────────────────
seeds_used <- 1009 + seq_len(R) * 100 + i_N200   # length R

nu_hat_mat <- matrix(NA_real_, nrow = R, ncol = d,
                     dimnames = list(paste0("rep", seq_len(R)),
                                     paste0("v", seq_len(d))))

K_star_vec_aic  <- integer(R)
K_star_vec_bic  <- integer(R)
S_star_mat_aic  <- matrix(NA_integer_, nrow = R, ncol = d,
                      dimnames = list(paste0("rep", seq_len(R)),
                                      paste0("v", seq_len(d))))
S_star_mat_bic  <- matrix(NA_integer_, nrow = R, ncol = d,
                          dimnames = list(paste0("rep", seq_len(R)),
                                          paste0("v", seq_len(d))))
nu_star_list <- vector("list", R)
ARI_vec_aic      <- numeric(R)
ARI_vec_bic      <- numeric(R)


# ── Main loop ──────────────────────────────────────────────────────────────────
message(sprintf("Running Algorithm 1 pipeline:  R=%d reps,  N=%d,  d=%d",
                R, N, d))
message(sprintf("K candidates: %d to %d\n", min(k_values), max(k_values)))

for (r in seq_len(R)) {
  
  message(sprintf("  Rep %2d / %d ...", r, R))
  set.seed(seeds_used[r])
  
  # ── Phase 1: Generate data ──────────────────────────────────────────────────
  U_r <- rgStudentcopula(N, groupings = grp_true, df = unique(dof_true), scale = P)
  
  # ── Phase 2a: Flat-grouping MLE → nu_hat ───────────────────────────────────
  fit_flat <- tryCatch(
    fitgStudentcopula(U_r,
                      groupings  = seq_len(d),
                      df.init    = rep(5, d),
                      fit.method = "joint-MLE"),
    error = function(e) {
      message("    [WARNING] flat fit failed: ", e$message)
      NULL
    }
  )
  if (is.null(fit_flat)) next          # skip rep on failure; leaves NA in row
  nu_hat_r <- fit_flat$df
  nu_hat_mat[r, ] <- nu_hat_r
  
  # ── Phase 2b: Build dendrogram on nu_hat (Euclidean + Ward) ────────────────
  dist_r <- dist(nu_hat_r, method = "euclidean")
  hc_r   <- hclust(dist_r, method = "ward.D2")
  
  # ── Phase 2c: Compute AIC for each K, select K* ────────────────────────────
  aic_vec <- rep(NA_real_, length(k_values))
  names(aic_vec) <- as.character(k_values)
  bic_vec <- rep(NA_real_, length(k_values))
  names(bic_vec) <- as.character(k_values)
  
  for (k in k_values) {
    ab <- tryCatch(
      AIC_BIC(U_r, k, N, hc_r),
      error = function(e) c(AIC = NA_real_, BIC = NA_real_)
    )
    aic_vec[k] <- ab["AIC"]
    bic_vec[k] <- ab["BIC"]
  }
  
  valid_k  <- k_values[!is.na(aic_vec)]
  K_star_aic <- valid_k[which.min(aic_vec[!is.na(aic_vec)])]
  valid_k  <- k_values[!is.na(bic_vec)]
  K_star_bic <- valid_k[which.min(bic_vec[!is.na(bic_vec)])]
  
  K_star_vec_aic[r] <- K_star_aic
  K_star_vec_bic[r] <- K_star_bic
  
  # ── Phase 2d: Cut dendrogram at K* → S* ────────────────────────────────────
  S_star_aic        <- cutree(hc_r, k = K_star_aic)
  S_star_mat_aic[r, ] <- S_star_aic
  S_star_bic        <- cutree(hc_r, k = K_star_bic)
  S_star_mat_bic[r, ] <- S_star_bic
  
  # ── Phase 3: Re-estimate nu* under S* ──────────────────────────────────────
  fit_star <- tryCatch(
    fitgStudentcopula(U_r,
                      groupings  = S_star_aic,
                      df.init    = rep(5, K_star_aic),
                      fit.method = "joint-MLE"),
    error = function(e) {
      message("    [WARNING] re-estimation failed: ", e$message)
      NULL
    }
  )
  nu_star_list[[r]] <- if (!is.null(fit_star)) fit_star$df else rep(NA_real_, K_star_r)
  
  # ── Phase 4: ARI ───────────────────────────────────────────────────────────
  ARI_vec_aic[r] <- adjustedRandIndex(grp_true, S_star_aic)
  ARI_vec_bic[r] <- adjustedRandIndex(grp_true, S_star_bic)
  
  message(sprintf("    K*=%d  ARI=%.3f", K_star_aic, ARI_vec_aic[r]))
}


# ── Summary ────────────────────────────────────────────────────────────────────
message("\n=== Pipeline summary ===")
message(sprintf("K* range:   %d -- %d  (mode = %d)",
                min(K_star_vec_aic, na.rm = TRUE),
                max(K_star_vec_aic, na.rm = TRUE),
                as.integer(names(sort(table(K_star_aic), decreasing = TRUE)[1]))))
message(sprintf("ARI:  mean=%.3f  sd=%.3f  min=%.3f  max=%.3f",
                mean(ARI_vec_aic, na.rm = TRUE), sd(ARI_vec_aic, na.rm = TRUE),
                min(ARI_vec_aic,  na.rm = TRUE), max(ARI_vec_aic, na.rm = TRUE)))


# ── Save ───────────────────────────────────────────────────────────────────────
results <- list(
  nu_hat   = nu_hat_mat,
  K_star_aic   = K_star_vec_aic,
  K_star_bic   = K_star_vec_bic,
  S_star_aic   = S_star_mat_aic,
  S_star_bic   = S_star_mat_bic,
  nu_star      = nu_star_list,
  ARI_aic      = ARI_vec_aic,
  ARI_bic      = ARI_vec_bic,
  seeds    = seeds_used,
  # metadata for self-documentation
  meta     = list(
    N        = N,
    d        = d,
    R        = R,
    dof_true = dof_true,
    grp_true = grp_true,
    rho      = rho,
    linkage  = "ward.D2",
    distance = "euclidean",
    k_select = "min.AIC",
    script   = "Section_1_3_2_Pipeline30.R"
  )
)

rds_path <- file.path(output_dir, "Method1_Pipeline30rep_N200.rds")
saveRDS(results, rds_path)
message(sprintf("\nResults saved to: %s", rds_path))