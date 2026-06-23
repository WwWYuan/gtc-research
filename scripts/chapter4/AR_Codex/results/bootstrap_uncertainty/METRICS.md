# Bootstrap-Uncertainty Metric Definitions

This note documents the metrics written by the complementary bootstrap-uncertainty experiment under `scripts/chapter4/AR_Codex/results/bootstrap_uncertainty/`.

The experiment does not run BIC K-selection or degrees-of-freedom re-estimation. For each simulated dataset, each variant, and each bootstrap replicate `b`, the code computes a bootstrap-specific distance matrix `D^{(b)}`. It then builds a hierarchical clustering tree from `D^{(b)}` and cuts that tree at the known true number of groups `K_true = 3`. ARI is computed by comparing that bootstrap-specific cut to the known simulated group labels `S_true`.

In other words, ARI here answers: if this variant used this one bootstrap distance matrix and the true K were known, how close is the recovered grouping to the simulated truth? It is an oracle-K bootstrap stability diagnostic, not a BIC-selected result and not a nu-estimation result.

## Notation

- `i, j`: variable indices.
- `b = 1, ..., B`: bootstrap replicate index.
- `r = 1, ..., R`: outer simulation replicate index.
- `m`: AR distance variant, one of `V01`, `V03`, `V04`, `V07`, `V09a`.
- `D_{ij,m}^{(b)}`: distance between variables `i` and `j` for variant `m` in bootstrap replicate `b`.
- `S_true`: true simulated group labels induced by the selected nu-gap vector.
- `G_W = {(i,j): S_true_i = S_true_j, i < j}`: true within-group pairs.
- `G_B = {(i,j): S_true_i != S_true_j, i < j}`: true between-group pairs.
- `L_m^{(b)}`: labels from hierarchical clustering on `D_m^{(b)}`, cut at `K_true`.

## Metric Table

| Output file | Metric / column | Mathematical definition | Meaning |
|---|---|---|---|
| `raw/*/*/rep_*.rds` | `D_array` | `D_array[i,j,b] = D_{ij,m}^{(b)}` | Full bootstrap distance information for each pair, variant, and bootstrap replicate. This is the core uncertainty object, not only the median distance. |
| `raw/*/*/rep_*.rds` | `A_array`, `B_array` | `A_{ij,m}^{(b)}` and `B_{ij,m}^{(b)}` are the two directional asymmetry counts used by count-based variants. | Stores the count-level evidence behind each distance when meaningful. Useful for diagnosing zero counts, imbalance, and pseudo-count effects. |
| `raw/*/*/rep_*.rds` | `ell_array` | `ell_{ij,m}^{(b)} = log((A_{ij,m}^{(b)} + 0.5) / (B_{ij,m}^{(b)} + 0.5))` | Stores the bootstrap log-ratio evidence behind log-ratio-based distances. |
| `raw/*/*/rep_*.rds` | `bootstrap_indices` | Row `b` contains the sample indices used to form bootstrap dataset `U^{(b)}`. | Ensures all variants are compared on the same bootstrap resamples within a scenario/replicate. |
| `pair_distance_uncertainty.csv`, `pair_distance_summary_by_rep.csv` | `mean` | `mean_b(D_{ij,m}^{(b)})` | Average bootstrap distance for one pair and variant. Larger values mean stronger estimated dissimilarity. |
| `pair_distance_uncertainty.csv`, `pair_distance_summary_by_rep.csv` | `median` | `median_b(D_{ij,m}^{(b)})` | Typical bootstrap distance, less sensitive to extreme bootstrap replicates than the mean. |
| `pair_distance_uncertainty.csv`, `pair_distance_summary_by_rep.csv` | `trimmed_mean_10` | Mean of `D_{ij,m}^{(b)}` after dropping the lowest 10% and highest 10%. | Robust average distance when a few bootstrap replicates are unusually small or large. |
| `pair_distance_uncertainty.csv`, `pair_distance_summary_by_rep.csv` | `se` | `sd_b(D_{ij,m}^{(b)}) / sqrt(B)` | Standard error of the bootstrap mean distance for that pair. |
| `pair_distance_uncertainty.csv`, `pair_distance_summary_by_rep.csv` | `iqr` | `Q_{0.75}(D_{ij,m}^{(b)}) - Q_{0.25}(D_{ij,m}^{(b)})` | Middle-50% uncertainty width for a pairwise distance. Larger IQR means less stable pairwise evidence. |
| `pair_distance_uncertainty.csv`, `pair_distance_summary_by_rep.csv` | `q05`, `q95` | `Q_{0.05}(D_{ij,m}^{(b)})`, `Q_{0.95}(D_{ij,m}^{(b)})` | Lower and upper bootstrap uncertainty bounds for pairwise distance. |
| `between_within_probability.csv`, `between_within_probability_by_rep.csv` | `separation_mean`, `separation_median` | For each bootstrap replicate, `Delta_m^{(b)} = mean_{(i,j) in G_B} D_{ij,m}^{(b)} - mean_{(i,j) in G_W} D_{ij,m}^{(b)}`; columns summarize `Delta_m^{(b)}` over bootstrap replicates. | Distance separation. Positive values mean true between-group pairs are farther apart than true within-group pairs on average. Larger positive values are better for clustering. |
| `between_within_probability.csv`, `between_within_probability_by_rep.csv` | `prob_between_gt_within_mean`, `prob_between_gt_within_median` | For each `b`, `P_m^{(b)} = mean_{(u,v) in G_B x G_W} 1[D_{u,m}^{(b)} > D_{v,m}^{(b)}]`; columns summarize `P_m^{(b)}` over bootstrap replicates. | Probability that a randomly chosen true between-group pair has a larger distance than a randomly chosen true within-group pair. `0.5` is no separation; values closer to `1` are better. |
| `between_within_probability.csv`, `between_within_probability_by_rep.csv` | `ARI_mean`, `ARI_median` | `ARI(L_m^{(b)}, S_true)`, summarized over bootstrap replicates. | Oracle-K bootstrap clustering accuracy. It uses true `K`, not BIC, and compares the bootstrap-specific tree cut against known simulated labels. |
| `matched_variant_beats.csv`, `matched_variant_beats_by_rep.csv` | `p_A_beats_B` | `mean_b 1[Delta_A^{(b)} > Delta_B^{(b)}]` using the same bootstrap replicate `b` for both variants. | Matched-bootstrap probability that variant A has better distance separation than variant B. |
| `matched_variant_beats.csv`, `matched_variant_beats_by_rep.csv` | `p_B_beats_A` | `mean_b 1[Delta_B^{(b)} > Delta_A^{(b)}]` | Matched-bootstrap probability that variant B has better distance separation than variant A. |
| `matched_variant_beats.csv`, `matched_variant_beats_by_rep.csv` | `p_tie` | `mean_b 1[Delta_A^{(b)} = Delta_B^{(b)}]` | Frequency of exact ties in matched-bootstrap separation. |
| `rank_stability.csv`, `rank_stability_by_rep.csv` | `mean_rank`, `median_rank` | In each bootstrap replicate, variants are ranked by descending `Delta_m^{(b)}`; these columns summarize the ranks over bootstrap replicates. | Stability of method ordering. Lower rank is better; rank 1 means best separation in that bootstrap replicate. |
| `rank_stability.csv`, `rank_stability_by_rep.csv` | `rank_sd` | `sd_b(rank_m^{(b)})` | Variability of a variant's rank across bootstrap replicates. Smaller values mean more stable ordering. |
| `rank_stability.csv`, `rank_stability_by_rep.csv` | `p_rank_1` | `mean_b 1[rank_m^{(b)} = 1]` | Probability that the variant is the best separator among the tested variants in matched bootstrap replicates. |
| `coclustering_stability.csv`, `coclustering_stability_by_rep.csv` | `value` | `mean_b 1[L_{i,m}^{(b)} = L_{j,m}^{(b)}]` | Bootstrap co-clustering probability at true `K`. Values near `1` mean variables are almost always clustered together; values near `0` mean almost never together; intermediate values indicate unstable pair assignment. |
| `validation_checks.csv` | `dim_ok` | Checks `dim(D_array) = d x d x B` for every variant. | Confirms full bootstrap distance arrays have the expected shape. |
| `validation_checks.csv` | `finite_ok` | Checks all stored distances in `D_array` are finite. | Confirms summaries are not driven by `NA`, `NaN`, or infinite distances. |
| `validation_checks.csv` | `same_index_ok` | Checks `dim(bootstrap_indices) = B x N`. | Confirms shared bootstrap resamples were stored for matched variant comparison. |
| `validation_checks.csv` | `bootstrap_cluster_ok` | Checks `labels_array` has shape `B x d` and no missing labels. | Confirms bootstrap-specific hierarchical clustering and true-K cuts succeeded. |
| `plots/bootstrap_uncertainty/*/pairwise_uncertainty_iqr.*` | Pairwise uncertainty heatmap | Tile fill is the IQR of `D_{ij,m}^{(b)}`. | Visual scan of which variable pairs and variants have unstable bootstrap distances. |
| `plots/bootstrap_uncertainty/*/bootstrap_coclustering_trueK.*` | Co-clustering heatmap | Tile fill is `mean_b 1[L_{i,m}^{(b)} = L_{j,m}^{(b)}]`. | Visual scan of bootstrap-stable recovered groups at the true number of groups. |

## Interpretation Notes

- A good variant should usually have positive `separation_mean`, high `prob_between_gt_within_mean`, low `mean_rank`, high `p_rank_1`, and co-clustering heatmaps that align with the true grouped nu structure.
- A high pairwise `iqr` does not necessarily mean the variant is bad; it means the evidence for that particular pair is bootstrap-sensitive.
- The ARI values in this experiment are deliberately oracle-K values. They should not be compared one-to-one with V2 BIC-selected ARI values because the selection mechanism is different.
