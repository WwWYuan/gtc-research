# Analysis

### **Candidate-by-candidate evaluation**

**`V01`: reciprocal-balanced ratio transform**

This is my recommended final statistic. It wins the primary metric: fixed-Sigma Tier A `oracle_ARI_mean = 0.260`, and it also has the highest `best_ARI_mean = 0.338`. Its ν accuracy is not best, but it is acceptable: BIC-selected MAE **2.817**, behind `V03`, `V09a`, and `V07`, but not poor. It is also extremely fast and easy to explain. Its failure mode is variance: oracle ARI SD is **0.251**, and it has some poor replicates. Still, for a thesis, it is the easiest to justify as the final Method 3 statistic because it aligns with your primary tree-quality criterion.

**`V04`: variance-adjusted log-ratio distance**

This is the best fallback if your committee cares about tree quality across uncertain K. It has the best `mean_ARI_over_K_mean = 0.191`, best mean-K rank stability, and strong Fowlkes-Mallows. The heatmap `ari_over_k_heatmap_fixed_sigma_tier_a.png` visually supports this: `V04` remains relatively strong across K cuts, whereas `V01` peaks more clearly around true K. Its weakness is ν accuracy: under BIC, MAE is **3.021**, and under Knee-WCSS it is **3.419**, the weakest among serious candidates except `V09b` in some comparisons. I would not choose `V04` if ν accuracy is co-primary.

**`V03`: pseudo-count smoothed absolute log-ratio**

This is the best ν-accuracy and speed-oriented fallback. It has the lowest BIC-selected MAE **2.748** and RMSE **3.571**, and it is as fast as the other cheap variants. Its tree quality is respectable but not leading: oracle ARI **0.178**, mean-K ARI **0.145**. It is very easy to explain in a thesis, because log-ratio with pseudo-count is standard and interpretable. Its weakness is that it does not win the primary tree criterion, and it has zero top-1 rate for mean-K ARI in `method_rank_stability.csv`.

**`V07`: correlation-aware region choice**

This is theoretically attractive because the Method 3 derivation already shows that the asymmetry region should depend on correlation sign and tail geometry. The main PDF explicitly discusses instability of raw asymmetry and the need for suitable transformations and symmetrization.   But empirically `V07` is not strong enough to be final: oracle ARI **0.175**, mean-K ARI **0.147**, and layer runtime **9.84 sec**, far slower than `V01`, `V03`, `V04`, or `V09a`. It does have good Knee-WCSS ν MAE, **2.886**, best under Knee, but that is not enough to offset the runtime and modest tree ranking. I would present it as an interpretable exploratory variant.

**`V09a`: exchangeability score**

`V09a` is interesting but should not be a main tree statistic. It has good BIC-selected ν accuracy, MAE **2.761**, almost tied with `V03`. But tree quality is weak: oracle ARI **0.137**, mean-K ARI **0.122**. The figure `tree_cophenetic_separation_fixed_sigma_tier_a.png` shows high separation for `V09a`, but the ARI results show that this separation is not aligned well enough with the true grouping. That is a useful diagnostic finding: strong distance separation is not necessarily correct group separation.

### **Ranked recommendation**

**1. Best final choice: `V01`**

Choose `V01` if Method 3 is primarily a tree-recovery statistic. It is best on the primary metric, cheap, interpretable, and defensible.

**2. Best conservative fallback: `V04`**

Use `V04` if you want the tree to remain useful across uncertain K. It is the best mean-over-K variant, but explain that it sacrifices ν accuracy.

**3. Best speed-oriented / ν-oriented choice: `V03`**

Use `V03` if you want a fast statistic with the best downstream ν MAE/RMSE. It is also the most natural appendix robustness check for `V01`.

**4. Best exploratory or appendix variants: `V07` and `V09a`**

`V07` is theoretically motivated and correlation-aware; `V09a` is useful for showing that exchangeability scoring helps ν accuracy but not necessarily tree recovery.

## **examining the CSV and figure evidence**

The numerical evidence mostly supports your interpretation, but not equally for all variants.

### **Your favorable list is partly supported**

The CSVs support treating `V01`, `V04`, `V03`, and `V07` as serious. They support `V09a` only conditionally. They do not support `V09b` as a main statistic.

The most important conflict is this:

- If you rank by **tree quality**, `V01` and `V04` should be above `V03`.
- If you rank by **ν accuracy**, `V03` and `V09a` look best.
- If you rank by **interpretability plus cost**, `V01` is strongest.
- If you rank by **bootstrap-distribution sophistication**, `V09b` sounds attractive but performs poorly.

### **Strong Oracle ARI but poor ν accuracy**

`V04` is the clearest example. It is second by oracle ARI and first by mean ARI over K, but it is weak for ν accuracy: BIC MAE **3.021**, Knee-WCSS MAE **3.419**. So do not write “`V04` is best overall.” Write “`V04` gives the strongest K-robust tree behavior but weaker downstream ν estimation.”

### **Strong ν accuracy but weak tree quality**

`V09a` is the clearest example. It has BIC MAE **2.761**, almost tied with `V03`, but its oracle ARI is only **0.137**. That means ν accuracy alone can be misleading.

`V03` is less extreme: it has the best ν accuracy and acceptable tree quality, but not the best tree quality.

### **Runtime changes the conclusion mainly for `V07` and BIC**

For the distance layer alone, most variants are effectively free: around **0.13 sec** per method-replicate. `V07` is the exception at **9.84 sec**. That is still not enormous absolutely, but it is roughly 75 times slower than the simple variants.

For the full selected-structure pipeline, BIC dominates. In `k_selection_summary.csv`, BIC selection is around **185–196 sec**, while Knee-WCSS is effectively free. The discussion summary correctly notes that BIC gives better selected-structure ARI and lower downstream MAE, but worse K error and large runtime cost.

So, if Method 3 is advertised as computationally cheap, you should report Knee-WCSS results prominently and present BIC as an expensive validation/upper-quality option.

### **V09a vs V09b**

The difference is meaningful and interpretable. `V09a` keeps a continuous exchangeability score based on standardized log-ratio information. `V09b` converts the bootstrap distribution into a probability of falling within a fixed threshold. That sounds more distributional, but it discards magnitude information and depends heavily on `epsilon`.

The figures support this. `tree_cophenetic_separation_fixed_sigma_tier_a.png` suggests `V09b` can create large apparent separation, but `oracle_ari_by_method_fixed_sigma_tier_a.png` and `ari_over_k_heatmap_fixed_sigma_tier_a.png` show that this separation is not aligned with the true partition.

### **Instability across K and replicates**

The variants are not consistently good across all replicates. `V01` has the best mean oracle ARI but also high variability. `V04` is better across K. The heatmap `ari_over_k_heatmap_fixed_sigma_tier_a.png` is especially important:

- `V01` peaks at true K = 4.
- `V04` remains strong across K = 2 to 7.
- `V03` is decent around K = 2–4 but weaker at higher K.
- `V09b` deteriorates strongly as K increases.

That figure should be in the main text or at least a central appendix figure.

### **Random-rho evidence weakens the robustness claim**

The random-rho experiment tests only `V05`, `V07`, and `C02_V05_V07`, so it cannot directly validate the final top candidates `V01`, `V03`, or `V04`. For the variants tested, absolute performance is low: `V05` oracle ARI **0.030**, `V07` **0.014**, and `C02_V05_V07` **−0.035**, with BIC success rate only **0.70**. The discussion correctly warns that random-rho should be read as a conditioning/optimizer robustness experiment, not as a clean method ranking.

The figure `random_rho_condition_performance.png` is useful because it shows BIC failures tied to poorly conditioned Sigma cases. I would include this in the appendix as a limitation of the current implementation and optimizer setting.

---

## **5. Better use of bootstrap information**

Yes, your current bootstrap usage is wasting information.

Right now, most variants compute a statistic inside each bootstrap replicate and then keep only a median or aggregate distance. The future-run notes in the unzipped folder explicitly say that most Layer 1 artifacts retain only median bootstrap dissimilarities, not all `B = 100` dissimilarity matrices. That means you cannot fully analyze bootstrap uncertainty after the fact.

### **Better uses of bootstrap replicates**

For each pair `(i,j)` and each variant, store the vector:

d_{ij}^{(1)}, d_{ij}^{(2)}, \ldots, d_{ij}^{(B)}

or the underlying log-ratios:

\ell_{ij}^{(1)}, \ell_{ij}^{(2)}, \ldots, \ell_{ij}^{(B)}.

Then report or use:

- mean distance,
- median distance,
- trimmed mean,
- standard error,
- IQR,
- 5% and 95% quantiles,
- probability that a between-group pair has larger distance than a within-group pair,
- probability that variant A beats variant B within the same replicate,
- rank stability across bootstrap replicates,
- pairwise uncertainty heatmaps,
- co-clustering stability after cutting bootstrap-specific trees.

### **Why V09b may perform worse despite using more distribution information**

`V09b` is “more distributional” only superficially. It replaces the bootstrap distribution with:

D_{ij} = 1 - P(|\ell_{ij}^{(b)}| < \epsilon).

That is a thresholded probability. It throws away:

- how large `ell` is when outside the threshold,
- whether uncertainty is symmetric,
- whether the distribution is bimodal,
- how close values are to the threshold,
- and how different pairs compare in magnitude.

With `B = 100`, the probability also has only 0.01 resolution. If many pairwise distributions lie near `epsilon = 0.1`, small bootstrap fluctuations can change ranks. Hierarchical clustering depends on relative pairwise distances, so this rank instability can damage the tree.

### **Would using only the median help?**

For many variants, you are already using the median. The main PDF argues that median bootstrap estimates are preferable at smaller or moderate N because the bootstrap distribution can be right-skewed, especially for difficult high-ν estimation.

But “use the median” is not a complete solution.

The median helps when:

- the bootstrap distribution is skewed,
- rare tail counts produce extreme log-ratios,
- a few bootstrap replicates produce unstable denominators,
- or the goal is a robust central distance.

The median can hurt when:

- the true signal is weak but consistent,
- more than half of bootstrap replicates are near zero,
- the magnitude of rare but meaningful tail evidence matters,
- or you need smooth ranking among many similar pairs.

For Method 3, I would keep the median as the default aggregate for `V01`, `V03`, `V04`, and `V07`, but I would also store IQR/SE and use uncertainty as a diagnostic or tie-breaker.

### **Where should bootstrap distribution information be used?**

At this stage:

**Main statistic:**

Use a simple aggregate, probably median, for the final statistic.

**Variant selection:**
Use bootstrap uncertainty to break ties between `V01`, `V03`, and `V04`.

**Diagnostics:**

Definitely use bootstrap distribution information here. Show which pairwise distances are stable and which are noise.

I would not introduce a new bootstrap-distribution main statistic unless you pre-specify it and validate it on a new simulation setting. Otherwise, it risks overfitting.

---

## **6. Final research guidance for writing**

### **Central claim you can safely make**

You can safely claim:

Method 3 provides a computationally cheap and interpretable asymmetry-ratio-based approach for grouped-t copula group construction. In the fixed-Sigma target-size experiment, the best Method 3 variants recover nontrivial group-structure signal, with `V01` giving the strongest oracle tree recovery and `V04` giving the strongest average tree quality across K. However, the method is best interpreted as a complementary screening or diagnostic tool rather than a replacement for refit-based procedures.

### **Claim to avoid**

Avoid:

Method 3 outperforms Methods 1 and 2 or replaces bootstrap refitting.

Also avoid:

`V09b` is better because it uses the full bootstrap distribution.

The numerical evidence does not support those claims.

### **What should go in the main text**

Put the following in the main text:

- Method 3 motivation from grouped-t asymmetry ratio.
- Active variant definitions, but not every failed variant in detail.
- Final selected statistic: `V01`.
- Compact comparison table with `V01`, `V03`, `V04`, `V07`, `V09a`, `V09b`.
- `oracle_ari_by_method_fixed_sigma_tier_a.png`.
- `ari_over_k_heatmap_fixed_sigma_tier_a.png`.
- `k_selection_ari_fixed_sigma_tier_a.png`.
- `runtime_benefit_pareto_fixed_sigma_tier_a.png`.
- `nu_error_summary.csv` results as secondary evidence.

### **What should go in the appendix**

Put these in the appendix:

- Full `tree_method_summary.csv`.
- Full `k_selection_summary.csv`.
- `method_rank_stability.csv`.
- `fixed_sigma_tier_a_k_selection_paired_tests.csv`.
- `sample_rmse_fixed_sigma_tier_a.png`.
- `variable_error_heatmap_fixed_sigma_tier_a_bic.png`.
- Random-rho results and conditioning plots.
- Missing `C01/C02` note.
- V09b epsilon discussion.

### **Additional diagnostic that would most improve confidence**

The single most valuable additional experiment is:

Re-run only `V01`, `V03`, `V04`, `V07`, and `V09a` across several new Sigma matrices and ν-gap settings, using the same `N = 1000`, `B = 100`, `reps = 20`, while storing the full bootstrap distance arrays.

This directly tests whether `V01` and `V04` are genuinely robust or just tuned to the current fixed-Sigma setting.

### **How to describe limitations honestly**

Say:

- performance is moderate, not dominant;
- fixed-Sigma evidence is stronger than random-Sigma evidence;
- K selection remains unstable;
- ν estimation error is partly driven by high-ν identifiability;
- bootstrap aggregation currently discards uncertainty;
- BIC improves accuracy but undermines the “cheap” claim;
- random-rho failures show optimizer/conditioning sensitivity.

### **Draft paragraph 1: positioning Method 3**

Method 3 was designed as a property-based alternative to the refit-intensive procedures in Methods 1 and 2. Rather than estimating the grouped degrees of freedom in every bootstrap replicate, it constructs pairwise dissimilarities from the asymmetry properties of the grouped-t copula. This makes the method computationally attractive and directly interpretable: variables are grouped according to how similarly they express the asymmetric dependence induced by heterogeneous degrees of freedom. The empirical results show that this signal is real but moderate. Therefore, Method 3 is best viewed as a complementary screening and diagnostic method, rather than as a replacement for refit-based group recovery.

### **Draft paragraph 2: final variant choice**

Among the active Method 3 variants, `V01` is selected as the final statistic because it gives the strongest recovery on the primary tree-quality metric. In the fixed-Sigma Tier A experiment, `V01` has the highest mean oracle ARI and the highest mean best-ARI over K, while remaining computationally negligible compared with BIC-based K selection. `V04` provides the best mean ARI across K and is therefore a useful robustness comparison when K is uncertain, but its downstream ν estimation error is weaker. `V03` gives the lowest BIC-selected ν MAE and RMSE, making it a valuable ν-oriented sensitivity check. The exchangeability variants, especially `V09a`, improve some ν-error summaries but do not recover the tree structure as well; `V09b` shows that using the bootstrap distribution through a fixed threshold probability can discard useful magnitude information and is not recommended as the main statistic.