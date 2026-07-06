# Re-analysis only: no new nvmix::rgStudentcopula() simulation.
# Diagnostic for ar_distance_research_log.md "Suggested next direction" item 2:
# does D_median separate within- vs between-group pairs for blocks beyond the
# nu=2 pair, or only for (1,2)?
#
# Method: for each replicate's D_median, compute observed
#   gap_block = mean(between-block distances) - mean(within-block distances)
# for each true block. Compare against a permutation null built by randomly
# repartitioning the 9 variables into blocks of the SAME size multiset
# {2,2,2,3} (so the null already accounts for the mechanical effect of block
# size on mean distance), pooling null gaps by block size.

suppressPackageStartupMessages({
  library(dplyr)
})

root <- "scripts/chapter4/v3_ConsensusEntropy"
manifest <- read.csv(file.path(root, "results/raw_manifest.csv"))

S0 <- c(1, 1, 2, 2, 3, 3, 4, 4, 4)
d <- length(S0)
block_ids <- sort(unique(S0))
block_size <- table(S0)
pair_idx <- t(combn(d, 2))

block_gap <- function(S, Dm) {
  li <- S[pair_idx[, 1]]
  lj <- S[pair_idx[, 2]]
  same <- li == lj
  dvec <- Dm[pair_idx]
  between_mean <- mean(dvec[!same])
  sapply(block_ids, function(b) {
    within_mean <- mean(dvec[same & li == b])
    between_mean - within_mean
  })
}

n_perm <- 2000
set.seed(1)
# pre-generate permutations of the size multiset (labels only; size pattern
# fixed at {2,2,2,3} matching S0)
perm_labels <- replicate(n_perm, sample(S0), simplify = FALSE)

pair_type_name <- c(`1` = "within(1,2)_nu2", `2` = "within(3,4)_nu5",
                     `3` = "within(5,6)_nu8", `4` = "within(7,8,9)_nu15")

obs_rows <- list()
null_rows <- list()

for (k in seq_len(nrow(manifest))) {
  obj <- readRDS(manifest$raw_path[k])
  Dm <- obj$D_median

  obs_gap <- block_gap(S0, Dm)
  obs_rows[[length(obs_rows) + 1]] <- data.frame(
    N = obj$N, rep = obj$rep,
    pair_type = pair_type_name[as.character(block_ids)],
    block_size = as.integer(block_size[as.character(block_ids)]),
    obs_gap = obs_gap
  )

  null_gap_mat <- sapply(perm_labels, function(Sp) block_gap(Sp, Dm))
  # null_gap_mat: block_ids (rows) x n_perm (cols); pool by block_size
  for (bs in unique(block_size)) {
    which_blocks <- names(block_size)[block_size == bs]
    vals <- as.vector(null_gap_mat[as.integer(which_blocks), , drop = FALSE])
    null_rows[[length(null_rows) + 1]] <- data.frame(
      N = obj$N, rep = obj$rep, block_size = bs, null_gap = vals
    )
  }
}

obs_df <- bind_rows(obs_rows)
null_df <- bind_rows(null_rows)

null_summary <- null_df %>%
  group_by(block_size) %>%
  summarise(null_mean = mean(null_gap), null_sd = sd(null_gap), .groups = "drop")

summary_df <- obs_df %>%
  group_by(N, pair_type, block_size) %>%
  summarise(mean_obs_gap = mean(obs_gap), sd_obs_gap = sd(obs_gap), n_rep = n(),
            .groups = "drop") %>%
  left_join(null_summary, by = "block_size") %>%
  mutate(effect_size = (mean_obs_gap - null_mean) / null_sd) %>%
  arrange(pair_type, N)

write.csv(obs_df, file.path(root, "results/distance_separation_by_rep.csv"), row.names = FALSE)
write.csv(null_df, file.path(root, "results/distance_separation_null.csv"), row.names = FALSE)
write.csv(summary_df, file.path(root, "results/distance_separation_summary.csv"), row.names = FALSE)

cat("\n=== Observed gap (between-mean minus within-mean) vs permutation null, by block/N ===\n")
print(as.data.frame(summary_df), row.names = FALSE)
