# Re-analysis only: no new simulation.
# Diagnostic for ar_distance_research_log.md "Suggested next direction" item 1:
# StableBlockScore_K = ConsensusContrast_K * (1 - MeanEntropy_K) is monotonic
# in K because MeanEntropy_K mechanically decays toward 0 as K -> d. Replace
# it with a permutation-null-calibrated z-score of ConsensusContrast_K that is
# not monotonic in K by construction, and compare resulting K* / selected-K ARI
# against the original rule already recorded in k_metrics.csv /
# replicate_summary.csv.

root <- "scripts/chapter4/v3_ConsensusEntropy"
manifest <- read.csv(file.path(root, "results/raw_manifest.csv"))
k_metrics <- read.csv(file.path(root, "results/k_metrics.csv"))
old_summary <- read.csv(file.path(root, "results/replicate_summary.csv"))

contrast_for_labels <- function(F, labels) {
  n <- length(labels)
  same <- outer(labels, labels, "==")
  diag(same) <- NA
  within_vals <- F[same & upper.tri(F)]
  between_vals <- F[!same & upper.tri(same)]
  mean(within_vals, na.rm = TRUE) - mean(between_vals, na.rm = TRUE)
}

set.seed(2)
n_perm <- 500
# K = d = 9 is the degenerate all-singleton partition (no within-pairs to
# score); the original StableBlockScore_K hardcodes ConsensusContrast_K = 0
# there and it is never selected in practice, so exclude it from both methods
# on the same footing.
K_range <- 2:8

rows <- list()
for (m in seq_len(nrow(manifest))) {
  obj <- readRDS(manifest$raw_path[m])
  Dm <- obj$D_median
  tree <- hclust(as.dist(Dm), method = "complete")

  z_by_k <- numeric(length(K_range))
  names(z_by_k) <- as.character(K_range)
  for (K in K_range) {
    S_K <- cutree(tree, k = K)
    F_K <- obj$consensus_by_k[[as.character(K)]]
    obs <- contrast_for_labels(F_K, S_K)
    null_vals <- replicate(n_perm, contrast_for_labels(F_K, sample(S_K)))
    z_by_k[as.character(K)] <- (obs - mean(null_vals)) / sd(null_vals)
  }

  K_star_fixed <- as.integer(names(which.max(z_by_k)))
  # tie-break toward smaller K
  best_z <- max(z_by_k)
  K_star_fixed <- min(as.integer(names(z_by_k)[z_by_k == best_z]))

  ari_lookup <- k_metrics[k_metrics$N == obj$N & k_metrics$rep == obj$rep &
                            k_metrics$K == K_star_fixed, "ARI_K"]

  rows[[length(rows) + 1]] <- data.frame(
    N = obj$N, rep = obj$rep,
    K_star_old = old_summary$K_star[old_summary$N == obj$N & old_summary$rep == obj$rep],
    selected_K_ARI_old = old_summary$selected_K_ARI[old_summary$N == obj$N & old_summary$rep == obj$rep],
    K_star_fixed = K_star_fixed,
    selected_K_ARI_fixed = ari_lookup
  )
}

cmp <- do.call(rbind, rows)
write.csv(cmp, file.path(root, "results/kselection_fix_comparison.csv"), row.names = FALSE)

cat("\n=== K* distribution: old StableBlockScore_K vs fixed permutation z-score ===\n")
print(table(N = cmp$N, K_star_old = cmp$K_star_old))
print(table(N = cmp$N, K_star_fixed = cmp$K_star_fixed))

cat("\n=== Mean selected-K ARI by N: old vs fixed ===\n")
print(aggregate(cbind(selected_K_ARI_old, selected_K_ARI_fixed) ~ N, data = cmp,
                 FUN = function(x) round(mean(x), 3)))

cat("\n=== Mean |K_star - 4| by N: old vs fixed ===\n")
cmp$abs_err_old <- abs(cmp$K_star_old - 4)
cmp$abs_err_fixed <- abs(cmp$K_star_fixed - 4)
print(aggregate(cbind(abs_err_old, abs_err_fixed) ~ N, data = cmp,
                 FUN = function(x) round(mean(x), 2)))
