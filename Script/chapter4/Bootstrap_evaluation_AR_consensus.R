# ==============================================================================
# FILE: Bootstrap_evaluation_AR_consensus.R
#
# PURPOSE: Run bootstrap_consensus_clustering() (Algorithm 3 – AR Consensus)
#          for 20 independent samples and store the evaluation results.
#
# MIRRORS:  Bootstrap_evaluation_CCC.R  (same seed convention, same output
#           schema) but uses bootstrap_consensus_clustering() instead of the
#           CCC pipeline.
#
# OUTPUT:   Bootstrap_Evaluation_Results_AR_Consensus.rds
#           — data.frame with columns:
#               sample_id, metric, model, best_K, ARI, grp_structure (list-col)
#
# NOTES:
#   • Bootstrap_AR_consensus.R is sourced with run_mode forced to "none"
#     so that its own auto-run block is skipped cleanly.
#   • Seeds follow the same convention as CCC: set.seed(1009 + s) per sample.
#   • Data are generated fresh per sample via rgStudentcopula(), matching
#     the CCC script's data-generation call.
# ==============================================================================


# ── 0. Dependencies ────────────────────────────────────────────────────────────

library(mclust)   # adjustedRandIndex()
library(nvmix)    # rgStudentcopula(), fitgStudentcopula()

# Source Bootstrap_AR_consensus.R without triggering its auto-run block.
# # We do this by rewriting run_mode to "none" in a temp copy.
# .src_file <- "/Users/wei/Documents/Projects/Grouped_t_copula/Script/chapter4/Bootstrap_AR_consensus.R"
# .tmp <- tempfile(fileext = ".R")
# .lines <- readLines(.src_file)
# .lines <- sub('run_mode <- "full"',  'run_mode <- "none"', .lines, fixed = TRUE)
# .lines <- sub('run_mode <- "debug"', 'run_mode <- "none"', .lines, fixed = TRUE)
# writeLines(.lines, .tmp)
# source(.tmp)
# rm(.src_file, .tmp, .lines)
# All functions (bootstrap_consensus_clustering, run_bootstrap_consensus,
# select_K_consensus, etc.) are now in the global environment.
source("/Users/wei/Documents/Projects/Grouped_t_copula/Script/chapter4/Bootstrap_AR_consensus.R")
out_path <- "/Users/wei/Documents/Projects/Grouped_t_copula/Output/Data/Chapter4/Bootstrap_Evaluation_Results_AR_Consensus.rds"

# ── 1. Experiment Parameters ───────────────────────────────────────────────────

# --- Copula / DGP ---
dim_d   <- 9
dof_true <- c(2, 2, 5, 5, 8, 8, 15, 15, 15)   # true degrees of freedom per var
grp_true <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)       # true group labels (K_true = 4)
rho      <- 0.7
N        <- 1500                                 # sample size (matches run_full())
P        <- matrix(rho, dim_d, dim_d)
diag(P)  <- 1

# --- Algorithm 3 settings (mirror run_full()) ---
B         <- 200
q         <- 0.5
nm        <- "D1" # D2, D3, D4 check in AR method pipline script.R 
boot_link <- "ward.D2" 
K_range   <- 2:8

var_labs  <- paste0("X", seq_len(dim_d), "(", dof_true, ")")

# --- Experiment ---
num_samples     <- 20
metrics_to_test <- c("KneePoint.sumWCSS", "min.AIC")


# ── 2. Initialise Results Data Frame ──────────────────────────────────────────
#  Same schema as Bootstrap_Evaluation_Results_CCC.rds so evaluation code
#  can be re-used with minimal changes.

results_df <- expand.grid(
  sample_id = seq_len(num_samples),
  metric    = metrics_to_test,
  stringsAsFactors = FALSE
)
results_df$model         <- paste0("AR_", nm, "+", boot_link)  # e.g. "AR_D1+ward.D2"
results_df$best_K        <- NA_integer_
results_df$ARI           <- NA_real_
results_df$grp_structure <- vector("list", nrow(results_df))


# ── 3. Main Loop — 20 Samples ─────────────────────────────────────────────────

for (s in seq_len(num_samples)) {

  message(sprintf("\n===== Processing sample %d / %d =====", s, num_samples))

  # ── 3a. Generate fresh data (same seed convention as CCC script) ─────────────
  set.seed(1009 + s)
  U <- rgStudentcopula(N, groupings = grp_true, df = unique(dof_true), scale = P)
  # rgStudentcopula returns an n x d matrix of copula observations in [0,1]

  # ── 3b. Run Algorithm 3 (AR Consensus) ───────────────────────────────────────
  # debug = FALSE, time_boot = FALSE to keep output clean in batch mode;
  # set time_boot = TRUE if you want wall-time logging per sample.
  out <- bootstrap_consensus_clustering(
    U         = U,
    dof_true  = dof_true,
    B         = B,
    q         = q,
    nm        = nm,
    boot_link = boot_link,
    K_range   = K_range,
    var_labs  = var_labs,
    time_boot = FALSE,
    debug     = FALSE
  )

  # ── 3c. Store results for each metric ────────────────────────────────────────

  # -- KneePoint.sumWCSS --
  row_knee <- which(results_df$sample_id == s &
                      results_df$metric    == "KneePoint.sumWCSS")

  results_df$best_K[row_knee]          <- out$K_knee
  results_df$ARI[row_knee]             <- out$ARI_knee
  results_df$grp_structure[[row_knee]] <- unname(out$S_knee)

  # -- min.AIC --
  row_aic <- which(results_df$sample_id == s &
                     results_df$metric   == "min.AIC")

  results_df$best_K[row_aic]          <- out$K_aic
  results_df$ARI[row_aic]             <- out$ARI_aic
  results_df$grp_structure[[row_aic]] <- unname(out$S_aic)

  message(sprintf(
    "  Sample %d done — K*(Knee)=%d (ARI=%.3f) | K*(AIC)=%s (ARI=%s)",
    s,
    out$K_knee, out$ARI_knee,
    ifelse(is.na(out$K_aic), "NA", as.character(out$K_aic)),
    ifelse(is.na(out$ARI_aic), "NA", sprintf("%.3f", out$ARI_aic))
  ))
  
  # ── 4. Save ───────────────────────────────────────────────────────────────────
  saveRDS(results_df, out_path)
  message("\nResults saved to: ", out_path)
  
  
}


# ── 5. Quick sanity check ─────────────────────────────────────────────────────

message("\n--- Quick Summary ---")
print(aggregate(ARI ~ metric, data = results_df,
                FUN = function(x) round(c(mean = mean(x, na.rm = TRUE),
                                          sd   = sd(x,   na.rm = TRUE)), 3)))
print(table(results_df$metric, results_df$best_K,
            dnn = c("metric", "best_K")))
