# ==============================================================================
# FILE:    Method2_CCC_vs_CD_20SampleErrorSummary.R
# PURPOSE: Compare CCC vs cluster-on-distribution (CD) over the same 20 samples.
#
# OUTPUT:  Output/Data/Chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.rds
#
# HOW TO READ OUTPUT TABLES:
#   res <- readRDS("Output/Data/Chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.rds")
#   res$ccc_final_20_results
#   res$paired_method_results
#   res$sample_error_summary
#   res$method_error_summary
#   res$plot_data
#   res$notes
#
# QUICK TEST:
#   Rscript Script/chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.R --max-samples=1
#
# FULL RUN:
#   Rscript Script/chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.R
# ==============================================================================

suppressPackageStartupMessages({
  library(nvmix)
  library(mclust)
})

## ---------- Optional command-line args ---------- ##
args <- commandArgs(trailingOnly = TRUE)
max_samples <- NA_integer_

for (arg in args) {
  if (grepl("^--max-samples=", arg)) {
    max_samples <- as.integer(sub("^--max-samples=", "", arg))
  }
}

if (!is.na(max_samples) && (is.na(max_samples) || max_samples < 1)) {
  stop("--max-samples must be a positive integer.")
}

## ---------- Paths ---------- ##
project_dir <- "/Users/wei/Documents/Projects/Grouped_t_copula"
data_dir <- file.path(project_dir, "Output/Data/Chapter4")

bootstrap_path <- file.path(
  data_dir,
  "(2, 2, 5, 5, 8, 8, 15, 15, 15)bootstrap_full_dim_N200_B200_joint_results.rds"
)
ccc_path <- file.path(data_dir, "Bootstrap_Evaluation_Results_CCC.rds")
cd_path <- file.path(data_dir, "Bootstrap_Evaluation_Results.rds")
cd_error_path <- file.path(data_dir, "Method1_CD_20SampleErrorSummary.rds")
out_path <- file.path(data_dir, "Method2_CCC_vs_CD_20SampleErrorSummary.rds")

## ---------- Parameters ---------- ##
dim <- 9
dof <- c(2, 5, 8, 15)
grp <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)
rho <- 0.7
N <- 200
seed0 <- 1009

P <- matrix(rep(rho, dim^2), nrow = dim)
diag(P) <- 1

true_nu_by_var <- dof[grp]
var_names <- paste0("v", seq_len(dim))

## ---------- Load inputs ---------- ##
results <- readRDS(bootstrap_path)
results_df_CCC <- readRDS(ccc_path)
results_df_CD <- readRDS(cd_path)
cd_error_summary <- readRDS(cd_error_path)

stopifnot(nrow(cd_error_summary) == 20)

## ---------- Select paired method results ---------- ##
ccc_selected <- results_df_CCC[
  results_df_CCC$metric == "min.AIC",
  c("sample_id", "best_K", "grp_structure", "ARI")
]
ccc_selected <- ccc_selected[order(ccc_selected$sample_id), ]

cd_selected <- results_df_CD[
  results_df_CD$model == "ward.D2" & results_df_CD$metric == "min.AIC",
  c("sample_id", "best_K", "grp_structure")
]
cd_selected <- cd_selected[order(cd_selected$sample_id), ]
cd_selected$ARI <- vapply(
  cd_selected$grp_structure,
  function(x) adjustedRandIndex(grp, x),
  numeric(1)
)

if (!is.na(max_samples)) {
  keep_ids <- head(ccc_selected$sample_id, max_samples)
  ccc_selected <- ccc_selected[ccc_selected$sample_id %in% keep_ids, ]
  cd_selected <- cd_selected[cd_selected$sample_id %in% keep_ids, ]
  cd_error_summary <- cd_error_summary[cd_error_summary$sample_id %in% keep_ids, ]
  message("Quick run: using sample_id = ", paste(keep_ids, collapse = ", "))
  out_path <- file.path(
    data_dir,
    sprintf("Method2_CCC_vs_CD_20SampleErrorSummary_quick_N%d.rds", length(keep_ids))
  )
}

stopifnot(identical(ccc_selected$sample_id, cd_selected$sample_id))

format_group_structure <- function(x) {
  paste0("(", paste(as.integer(x), collapse = ", "), ")")
}

ccc_final_20_results <- data.frame(
  sample_id = ccc_selected$sample_id,
  best_K = ccc_selected$best_K,
  group_structure = vapply(ccc_selected$grp_structure, format_group_structure, character(1)),
  ARI = ccc_selected$ARI
)

paired_method_results <- data.frame(
  sample_id = ccc_selected$sample_id,
  cd_best_K = cd_selected$best_K,
  cd_group_structure = vapply(cd_selected$grp_structure, format_group_structure, character(1)),
  cd_ARI = cd_selected$ARI,
  ccc_best_K = ccc_selected$best_K,
  ccc_group_structure = vapply(ccc_selected$grp_structure, format_group_structure, character(1)),
  ccc_ARI = ccc_selected$ARI
)
paired_method_results$ccc_ARI_minus_cd_ARI <- (
  paired_method_results$ccc_ARI - paired_method_results$cd_ARI
)

## ---------- Compute only missing CCC grouped re-estimation errors ---------- ##
ccc_error_rows <- vector("list", nrow(ccc_selected))

for (i in seq_len(nrow(ccc_selected))) {
  sample_id <- ccc_selected$sample_id[i]
  ccc_grp <- ccc_selected$grp_structure[[i]]
  ccc_grp <- as.integer(factor(ccc_grp, levels = sort(unique(ccc_grp))))
  ccc_K <- length(unique(ccc_grp))
  
  message(sprintf("Processing CCC re-estimation for sample %d (%d/%d)",
                  sample_id, i, nrow(ccc_selected)))
  
  set.seed(seed0 + sample_id)
  data_i <- rgStudentcopula(N, groupings = grp, df = dof, scale = P)
  
  fit_ccc <- tryCatch(
    fitgStudentcopula(
      u = data_i,
      groupings = ccc_grp,
      scale = P,
      df.init = rep(5, ccc_K),
      fit.method = "joint-MLE",
      verbose = FALSE
    ),
    error = function(e) {
      message("CCC grouped fit failed for sample ", sample_id, ": ", e$message)
      NULL
    }
  )
  
  ccc_nu_by_var <- if (is.null(fit_ccc)) {
    rep(NA_real_, dim)
  } else {
    fit_ccc$df[ccc_grp]
  }
  
  stopifnot(length(ccc_nu_by_var) == dim)
  
  ccc_error_rows[[i]] <- data.frame(
    sample_id = sample_id,
    variable = var_names,
    true_nu = true_nu_by_var,
    ccc_group = ccc_grp,
    ccc_nu = ccc_nu_by_var,
    ccc_abs_error = abs(ccc_nu_by_var - true_nu_by_var)
  )
}

ccc_variable_error <- do.call(rbind, ccc_error_rows)

ccc_sample_error <- aggregate(
  ccc_abs_error ~ sample_id,
  data = ccc_variable_error,
  FUN = mean,
  na.rm = TRUE
)
names(ccc_sample_error)[names(ccc_sample_error) == "ccc_abs_error"] <- "ccc_grouped_abs_error"

## ---------- Combine with existing CD/full-dimensional/oracle errors ---------- ##
cd_error_summary <- cd_error_summary[order(cd_error_summary$sample_id), ]
sample_error_summary <- merge(
  paired_method_results[, c("sample_id", "cd_best_K", "cd_ARI", "ccc_best_K",
                            "ccc_ARI", "ccc_ARI_minus_cd_ARI")],
  cd_error_summary[, c("sample_id", "full_dim_abs_error", "grouped_abs_error",
                       "oracle_abs_error")],
  by = "sample_id",
  all.x = TRUE,
  sort = FALSE
)
names(sample_error_summary)[
  names(sample_error_summary) == "grouped_abs_error"
] <- "cd_grouped_abs_error"

sample_error_summary <- merge(
  sample_error_summary,
  ccc_sample_error,
  by = "sample_id",
  all.x = TRUE,
  sort = FALSE
)
sample_error_summary <- sample_error_summary[order(sample_error_summary$sample_id), ]

sample_error_summary$cd_improvement_vs_full_dim <- (
  sample_error_summary$full_dim_abs_error - sample_error_summary$cd_grouped_abs_error
)
sample_error_summary$ccc_improvement_vs_full_dim <- (
  sample_error_summary$full_dim_abs_error - sample_error_summary$ccc_grouped_abs_error
)
sample_error_summary$ccc_improvement_vs_cd <- (
  sample_error_summary$cd_grouped_abs_error - sample_error_summary$ccc_grouped_abs_error
)
sample_error_summary$cd_gap_vs_oracle <- (
  sample_error_summary$cd_grouped_abs_error - sample_error_summary$oracle_abs_error
)
sample_error_summary$ccc_gap_vs_oracle <- (
  sample_error_summary$ccc_grouped_abs_error - sample_error_summary$oracle_abs_error
)

## ---------- Overall method summary ---------- ##
method_error_summary <- data.frame(
  method = c("Full-dimensional MLE", "CD recovered groups",
             "CCC recovered groups", "True-group oracle"),
  MAE = c(
    mean(sample_error_summary$full_dim_abs_error, na.rm = TRUE),
    mean(sample_error_summary$cd_grouped_abs_error, na.rm = TRUE),
    mean(sample_error_summary$ccc_grouped_abs_error, na.rm = TRUE),
    mean(sample_error_summary$oracle_abs_error, na.rm = TRUE)
  )
)

# With only sample-level MAE available for full/CD/oracle, this RMSE is across
# sample-level mean absolute errors, not variable-level squared errors.
method_error_summary$RMSE_sample_MAE <- c(
  sqrt(mean(sample_error_summary$full_dim_abs_error^2, na.rm = TRUE)),
  sqrt(mean(sample_error_summary$cd_grouped_abs_error^2, na.rm = TRUE)),
  sqrt(mean(sample_error_summary$ccc_grouped_abs_error^2, na.rm = TRUE)),
  sqrt(mean(sample_error_summary$oracle_abs_error^2, na.rm = TRUE))
)

plot_data <- rbind(
  data.frame(sample_id = sample_error_summary$sample_id,
             method = "Full-dimensional MLE",
             abs_error = sample_error_summary$full_dim_abs_error),
  data.frame(sample_id = sample_error_summary$sample_id,
             method = "CD recovered groups",
             abs_error = sample_error_summary$cd_grouped_abs_error),
  data.frame(sample_id = sample_error_summary$sample_id,
             method = "CCC recovered groups",
             abs_error = sample_error_summary$ccc_grouped_abs_error),
  data.frame(sample_id = sample_error_summary$sample_id,
             method = "True-group oracle",
             abs_error = sample_error_summary$oracle_abs_error)
)

notes <- c(
  "res$ccc_final_20_results: final CCC min.AIC results with sample_id, best_K, group_structure, ARI.",
  "res$paired_method_results: paired CD vs CCC final K, group structure, ARI, and ARI difference.",
  "res$sample_error_summary: main sample-level comparison using existing CD/full-dimensional/oracle errors plus new CCC grouped errors.",
  "res$method_error_summary: overall MAE and sample-level MAE RMSE by method.",
  "res$plot_data: long-format sample-level absolute-error data for plotting."
)

out <- list(
  ccc_final_20_results = ccc_final_20_results,
  paired_method_results = paired_method_results,
  sample_error_summary = sample_error_summary,
  method_error_summary = method_error_summary,
  plot_data = plot_data,
  ccc_variable_error = ccc_variable_error,
  notes = notes
)

## ---------- Save ----------
# Read output tables with:
#   res <- readRDS("Output/Data/Chapter4/Method2_CCC_vs_CD_20SampleErrorSummary.rds")
#   res$ccc_final_20_results
#   res$paired_method_results
#   res$sample_error_summary
#   res$method_error_summary
# For --max-samples test runs, the output is saved with suffix _quick_N*.rds.
saveRDS(out, out_path)

message("Saved: ", out_path)
message("Tables available: ", paste(names(out), collapse = ", "))
