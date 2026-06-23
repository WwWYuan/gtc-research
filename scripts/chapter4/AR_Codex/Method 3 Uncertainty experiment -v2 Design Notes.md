# Method 3 Uncertainty experiment -v2 Design Notes

Date: 2026-06-13

Scope: refine the research question and propose a feasible v2 uncertainty
experiment for chapter 4 Method 3. The design treats Method 3 as a fast
signature-based diagnostic for distinguishing t-copula from grouped-t copula
structure, screening candidate group-recovery variants, and deciding when the
more expensive BIC and nu re-estimation layers are worth running.

## Material passport

- Project: grouped-t copula thesis, chapter 4 group selection.
- Local evidence reviewed:
  - `/Users/wei/Desktop/Graduation/Report/GTC_all_260609.pdf`
  - `/Users/wei/Documents/Projects/Grouped_t_copula_writing/chapters/chapter4-group-selection/ar-codex-v2-exploratory-report.pdf`
  - `scripts/chapter4/AR_Codex/SPEC.md`
  - `scripts/chapter4/AR_Codex/results/analysis_v2/Analysis.md`
  - `scripts/chapter4/AR_Codex/results/bootstrap_uncertainty/METRICS.md`
  - `scripts/chapter4/AR_Codex/R/bootstrap_uncertainty.R`
- Status: planning recommendation. No experiment has been rerun in this note.

## Refined research question

Primary RQ:

> Can bootstrap-stabilized asymmetry-ratio dissimilarities act as a fast
> diagnostic for detecting grouped-t copula structure, distinguishing it from
> ordinary t-copula benchmarks, and screening candidate group-recovery variants
> under positive, weak negative, and mixed-sign Sigma designs?

Sharper thesis version:

> How robust is Method 3, an unsupervised asymmetry-ratio clustering method, to
> correlation-sign changes in Sigma, and does retaining the full bootstrap
> distance distribution improve group-recovery diagnostics beyond a median
> bootstrap distance?

Sub-questions:

1. Does Method 3's grouping accuracy degrade under negative or mixed-sign
   correlations relative to the current positive-Sigma designs?
2. Which Method 3 variants remain reliable when the tail-counting region changes
   with correlation sign, especially V01, V03, V04, V07, and V09a?
3. Does the full bootstrap object `D_ij^(b)` reveal pairwise or clustering
   instability that is hidden by the median distance matrix?
4. Can bootstrap uncertainty help explain failures without turning Method 3 into
   a much more expensive refit-based method?
5. Do two ordinary t-copula benchmarks, one with small nu and one with large nu,
   produce the expected near-null Method 3 signature relative to grouped-t
   alternatives?

FINER assessment:

| Criterion | Score | Justification |
|---|---:|---|
| Feasible | 4 | The current AR_Codex module already stores `D_array`, `ell_array`, IQR, co-clustering, matched-bootstrap rankings, and validation checks for positive-Sigma scenarios. The extension mainly adds Sigma designs and reruns selected variants. |
| Interesting | 5 | Negative and mixed-sign dependence directly stress the geometry behind asymmetry-ratio counting, especially V07's region choice. Ordinary t-copula benchmarks also clarify whether the statistic is detecting grouped degrees-of-freedom structure or only generic tail dependence. |
| Novel | 4 | The current thesis already studies bootstrap and consensus clustering, but not a systematic negative-rho Method 3 stress test. |
| Ethical | 5 | Simulation-only study, no human data. |
| Relevant | 4 | Finance applications often contain hedging or sector-opposite dependence; robustness to sign is relevant before presenting Method 3 as a screening tool. |
| Average | 4.4 | Strong enough for a focused chapter extension. |

## Evidence

### From the thesis and AR_Codex outputs

1. The thesis motivates Method 3 through asymmetry-ratio dissimilarity. It notes
   that extreme-tail AR at `q = 0.99` is unstable at finite sample size, while
   `q = 0.5` gives a smoother central asymmetry signal. It also states that the
   symmetrized log-ratio dissimilarity is not a metric and therefore complete or
   average linkage is safer than Ward linkage for the first-stage AR tree.

2. The current Method 3 example in the thesis uses fixed positive equicorrelation
   (`rho = 0.7`) with `N = 1500`, `B = 200`, and reports modest ARI with high
   variability. The text already frames Method 3 as informative but not yet a
   replacement for the refit-based methods.

3. The V2 exploratory report uses fixed-Sigma positive rho (`rho = 0.8`) and
   reports that V01 has the best fixed-Sigma oracle tree recovery, V04 is most
   stable across uncertain K, V03 has strong downstream nu accuracy, and V07 is
   theoretically attractive but slower.

4. The bootstrap-uncertainty experiment currently uses four positive-correlation
   Sigma designs: `equicorr_030`, `equicorr_085`, `ar1_075`, and
   `block_075_025`. It does not yet stress negative or mixed-sign Sigma designs.
   The equal-correlation baselines `equicorr_030` and the high positive
   equicorrelation case already have usable completed outputs and should be
   reused or merged rather than rerun unless a code change invalidates them.

5. Existing production bootstrap-uncertainty summaries averaged over the current
   positive-Sigma scenarios are:

| Method | Pr(between > within) | Separation mean | Oracle-K bootstrap ARI mean | Mean rank | P(rank 1) |
|---|---:|---:|---:|---:|---:|
| V01 | 0.562 | 0.0089 | 0.0558 | 3.575 | 0.106 |
| V03 | 0.561 | 0.0179 | 0.0558 | 2.810 | 0.029 |
| V04 | 0.424 | 0.0124 | 0.0630 | 3.327 | 0.071 |
| V07 | 0.572 | 0.0254 | 0.0674 | 2.548 | 0.270 |
| V09a | 0.543 | 0.0449 | 0.0454 | 2.740 | 0.523 |

6. The current `bootstrap_uncertainty.R` already stores:
   - `D_array[i,j,b]`, the full bootstrap distance array.
   - `A_array`, `B_array`, and `ell_array`.
   - `region_array`, useful for V07 correlation-aware diagnostics.
   - `D_median`, bootstrap labels, bootstrap ARI, and separation per bootstrap.
   - pairwise summaries: mean, median, trimmed mean, SE, IQR, q05, q95.
   - co-clustering stability and matched variant-beat probabilities.

7. V07 already contains a negative-correlation branch: it estimates Kendall
   correlation, converts it to an implied rho, and uses `nwse` when rho is
   negative, otherwise `folded`. The branch exists, but the current production
   design rarely tests it because all named uncertainty Sigma designs are
   positive.

8. Existing AR_Codex conclusions already separate the cheap tree layer from the
   expensive modeling layer. `SPEC.md` requires Layer 1 to persist `U`, Sigma
   metadata, distances, clustering state, WCSS/Knee outputs, and candidate
   `S(K)` before any expensive queue begins. It also requires BIC to be
   decoupled into a resumable/cacheable queue and nu re-estimation to be a
   separate resumable queue.

9. Existing analysis notes warn that fixed-Sigma C01/C02 combined variants are
   not yet present in comparable target-size Layer 1/BIC/nu queue outputs, so
   they should not be ranked against V01/V03/V04/V07/V09a until comparable
   artifacts exist.

### External methodological evidence

1. Bootstrap is the standard resampling framework for estimating sampling
   variability of statistics. Canonical references include Efron and Tibshirani,
   *An Introduction to the Bootstrap*:
   https://www.taylorfrancis.com/books/mono/10.1201/9780429246593/introduction-bootstrap-bradley-efron-tibshirani

2. Consensus clustering explicitly combines resampling with repeated clustering
   and co-clustering frequencies. Monti et al. define it as a way to represent
   consensus over multiple clustering runs and assess cluster stability:
   https://link.springer.com/article/10.1023/A:1023949509487

3. Clustering stability is useful but not automatically equivalent to truth.
   von Luxburg's overview warns that stability-based K selection has theoretical
   subtleties and should be interpreted carefully:
   https://arxiv.org/abs/1007.1075

4. Yu et al. propose non-parametric bootstrap estimates of clustering stability
   for clusters, observations, and model selection. Their paper is directly
   relevant as a reference scheme for reporting overall stability, cluster-level
   stability, observation-level stability, and bootstrap-based K selection:
   https://link.springer.com/article/10.1007/s00180-018-0830-y

5. `nvmix` and grouped/skew-t copula computation are known to involve numerical
   challenges. The Journal of Data Science article on computational challenges
   discusses grouped t copulas, sampling, and fitting in `nvmix`:
   https://jds-online.org/journal/JDS/article/1266/info

6. Grouped or multiple-dof t copulas are relevant in finance because a single
   degrees-of-freedom parameter can be too restrictive for tail dependence across
   risk factors. Luo and Shevchenko discuss multiple degrees of freedom and risk
   management applications:
   https://arxiv.org/abs/0710.3959

7. Demarta and McNeil are a core t-copula reference for tail dependence and
   grouped/skewed extensions:
   https://onlinelibrary.wiley.com/doi/abs/10.1111/j.1751-5823.2005.tb00254.x

8. Random correlation matrix generation should respect positive definiteness.
   Joe's partial-correlation vine/onion method gives a principled way to generate
   valid random correlation matrices:
   https://math.mcmaster.ca/canty/seminars/Joe_vinecorr_print.pdf

## Inference

1. Negative rho is not just "another rho value." It changes which quadrants carry
   dependence information. For same-tail exceedance logic, negative dependence
   can weaken the observed signal even when the grouped degrees of freedom differ.
   Therefore, lower ARI under negative rho would not automatically disprove Method
   3; it may indicate that the counting region or distance transform is mismatched.

2. The main bootstrap object should be `D_ij^(b)`, not only `ell_ij^(b)` or IQR.
   `D_ij^(b)` is the object that actually enters hierarchical clustering. It is
   symmetric and nonnegative after each variant's transform, and it supports both
   robust aggregation and clustering-stability diagnostics.

3. `ell_ij^(b)` should be kept as a diagnostic layer. It contains directional
   sign and log-ratio evidence before absolute-value or symmetrization. It is
   useful for explaining why V07 changes region and why some pairs are unstable,
   but it is not the best default clustering input because it is directional and
   variant-dependent.

4. IQR should not be used as the main dissimilarity. IQR measures uncertainty,
   not between-variable dissimilarity. A pair can have high median distance and
   high IQR, or low median distance and high IQR; these mean different things.
   IQR belongs in diagnostics, filtering, or sensitivity analysis.

5. A composite distance such as `median(D_ij^(b)) + alpha * IQR(D_ij^(b))` is
   defensible only as a pre-specified sensitivity check. It changes the estimand
   from dissimilarity to dissimilarity-plus-uncertainty penalty and can punish
   genuinely informative but variable tail evidence.

6. In dimension `d = 9`, an equicorrelation matrix is positive definite only for
   `rho > -1/(d-1) = -0.125`. Therefore, a strongly negative equicorrelation such
   as `rho = -0.3` is invalid. Stronger negative dependence requires structured
   Sigma designs, such as alternating-sign AR(1), signed-factor correlation, or
   valid random correlation generation.

7. Current evidence supports presenting Method 3 as a complementary screening
   and diagnostic method. The best fixed-Sigma tree result is still modest, while
   the bootstrap-uncertainty results show that stability and separation differ
   across variants. This is enough for a useful thesis chapter, but not enough to
   claim Method 3 replaces Methods 1 and 2.

8. Yu et al.'s bootstrap-stability scheme is valuable, but should be adopted as
   a reporting layer rather than copied wholesale as the main algorithm. Their
   cluster/observation/model-selection stability measures fit the question "how
   stable is this grouping?", while the current Method 3 question is also "does
   the AR distance recover true grouped degrees of freedom under known simulated
   truth?". The two are complementary.

9. A t-copula benchmark has no grouped degrees-of-freedom structure because all
   margins share one nu. Therefore it should be evaluated as a null/signature
   case: Method 3 should produce small pairwise distances, weak stable
   multi-cluster evidence, and no convincing reason to run expensive grouped
   recovery. It should not be forced into the same true-K ARI scoring as grouped
   cases unless a special `K_true = 1` diagnostic is used.

10. Sample-size sensitivity should reuse the already simulated `N = 1000` data
    matrices. For `n = 500` and `n = 200`, store deterministic row-index subsets
    from each `U_1000`. Do not resimulate the copula. However, recompute AR
    counts and distance matrices on each subset, because the `N = 1000` distance
    matrix is not mathematically identical to the distance matrix from the
    selected 500 or 200 rows.

## Recommendation

### Main decision

Use the full bootstrap distance array `D_ij^(b)` as the primary retained
bootstrap information.

Recommended role split:

| Object | Use | Do not use as |
|---|---|---|
| `D_ij^(b)` | Primary bootstrap object; median distance; co-clustering; separation; matched method comparison; rank stability | None |
| `ell_ij^(b)` | Directional diagnostic; sign/region explanation; V07 branch validation | Main clustering distance without a clear symmetrization rule |
| IQR of `D_ij^(b)` | Uncertainty heatmap, instability flag, sensitivity covariate | Main distance by itself |
| `median(D_ij^(b))` | Main Method 3 clustering matrix | Full uncertainty summary |
| `median(D) + alpha*IQR(D)` | Optional pre-registered sensitivity check | Main final statistic |

### Proposed experiment design

Keep the experiment feasible by extending the current bootstrap-uncertainty
pipeline first, then only running expensive BIC/nu re-estimation on a reduced set
of variants and scenarios.

Do not rerun completed positive equicorrelation baselines by default. Reuse the
existing completed `equicorr_030` and high-positive equicorrelation outputs as
anchors, and add only the missing negative or mixed-sign Sigma scenarios. Rerun
positive baselines only if the code path changes, a new combined variant must be
computed on the same baseline, or the old artifact lacks a required field.

Primary simulation factors:

| Factor | Levels |
|---|---|
| Dimension | `d = 9` |
| True groups | Same as current chapter 4 labels, e.g. `(1,1,2,2,3,3,4,4,4)` |
| Nu gaps | `small_gap`, `medium_gap`, `large_gap` |
| Sample size | Primary `N = 1000`; sensitivity `n = 500` and `n = 200` by deterministic row subsampling from each stored `U_1000` |
| Bootstrap replicates | `B = 100` primary; keep `B = 200` only for final confirmation if needed |
| Outer replicates | `R = 20` for production; smoke `R = 2`, `B = 4` |
| Linkage | `complete` as current default; optional `average` sensitivity |
| Variants | V01, V03, V04, V07, V09a, C01_V07_V01, C02_V07_V04 |
| K handling | Primary round: oracle-K bootstrap diagnostics plus cheap WCSS/Knee summaries when available. BIC and nu re-estimation only for a reduced confirmation set. |

Copula truth design:

| Truth case | Nu vector | True structure | Purpose |
|---|---|---|---|
| `t_small_nu` | `rep(3, d)` or another fixed small nu used consistently | `K_true = 1` | Heavy-tail ordinary t-copula null benchmark; Method 3 should not find stable grouped structure |
| `t_large_nu` | `rep(15, d)` or another fixed large nu used consistently | `K_true = 1` | Near-Gaussian ordinary t-copula null benchmark; tests whether weak tail signal creates false groups |
| `gt_small_gap` | Existing `small_gap` grouped-t vector | grouped | Hard grouped-t case |
| `gt_medium_gap` | Existing `medium_gap` grouped-t vector | grouped | Main grouped-t case |
| `gt_large_gap` | Existing `large_gap` grouped-t vector | grouped | Easier grouped-t case |

Interpretation rule: the two t-copula benchmarks are not competitors to recover
groups; they are signature/null diagnostics. A good fast Method 3 diagnostic
should distinguish the t-copula cases from grouped-t cases before triggering
expensive BIC or nu recovery.

Sigma design:

| Scenario | Definition | Purpose |
|---|---|---|
| `equicorr_030` | Existing positive weak baseline | Reuse completed output as baseline; do not rerun unless needed for C01/C02 or missing diagnostics |
| `equicorr_080_or_085` | Existing high positive equal-correlation baseline | Reuse completed output as baseline; align naming to the actual completed run (`rho = 0.8` or `0.85`) |
| `equicorr_neg_005` | Equicorrelation `rho = -0.05` | Valid weak negative baseline |
| `equicorr_neg_010` | Equicorrelation `rho = -0.10` | Near negative equicorrelation boundary for `d = 9` |
| `ar1_neg_075` | `Sigma_ij = (-0.75)^abs(i-j)` | Strong alternating-sign dependence, positive definite for AR(1) |
| `signed_factor_050` | `Sigma = (1-alpha)I + alpha s s'`, `alpha = 0.5`, with a sign vector `s` not identical to true nu groups | Mixed positive/negative correlations without making correlation sign equal to group label |
| `random_mixed_pd` | Valid random correlation matrices filtered by min eigenvalue and negative-edge proportion | Finance-like mixed dependence stress test |

### BIC, WCSS, and nu in this round

Recommendation: do not make full BIC and selected-structure nu re-estimation
mandatory for every negative/mixed Sigma scenario in the first round.

Use a two-stage design:

1. Distance/stability round:
   - Run all variants on new negative/mixed Sigma designs.
   - Store `D_array`, `ell_array`, IQR, separation, rank stability,
     co-clustering, and V07 region diagnostics.
   - Add cheap K diagnostics from each bootstrap tree or median-distance tree:
     `K_knee`, WCSS curve, selected-K frequency, and oracle-K ARI.

2. Confirmation round:
   - Run BIC and selected-structure nu re-estimation only for the best two or
     three variants/scenarios after the distance/stability round, for example
     V01, V07, C01_V07_V01, and C02_V07_V04.
   - Keep BIC as an expensive validation layer, not the primary bootstrap
     uncertainty result.
   - Follow `SPEC.md`: BIC must be decoupled from the tree-layer run, written as
     one queue job per unique `(experiment, replicate, S_vector)` when possible,
     cached, shardable, resumable, and merged only after queue completion.
   - Use the existing queue pattern under `results/bic_queue/`, including
     progress files, cache keys, fit status, runtime, initialization strategy,
     optimizer strategy, AIC, BIC, and fitted nu output.
   - After BIC merge computes `K_bic`, `S_star_bic`, and `ARI_bic`, run the
     selected-structure nu/MAE queue as Layer 3, again using the same stored `U`
     and selected structures rather than regenerating data.

Reason: bootstrap uncertainty is currently answering whether the distance signal
and clustering are stable under resampling. BIC/nu answers a downstream modeling
question and is much more expensive. Running it everywhere risks spending most
of the experiment budget on optimizer behavior rather than the new negative-rho
question.

Tree-layer design to keep:

1. Persist `U_1000`, Sigma, seed, truth case, true labels, and bootstrap indices.
2. Persist `subsample_indices_500` and `subsample_indices_200` for every outer
   replicate and truth case.
3. For each sample size (`1000`, `500`, `200`), recompute AR counts,
   `D_array`, `ell_array`, median distance, hclust object or cutree state,
   WCSS curve, `K_knee`, `S_oracle` when applicable, and candidate `S(K)`.
4. Keep plotting and final report generation downstream from the compute layers.
5. Merge completed positive-equicorrelation artifacts into the v2 comparison
   table rather than rerunning them, but mark fields as missing if the old
   artifact did not store a required v2 diagnostic.

### Yu et al. stability scheme: adopt partially

Adopt the idea, not the whole package as the central algorithm.

Pros:

1. Gives a published framework for stability at three useful levels: whole
   clustering, cluster-level stability, and observation/variable-level stability.
2. Fits the thesis narrative because Method 3 already uses bootstrap trees and
   co-clustering.
3. Helps discuss unstable variables, not only unstable methods.
4. Provides a principled reason to report selected-K stability instead of only
   oracle-K ARI.

Cons:

1. It was designed for generic clustering, not grouped-t copula recovery with a
   known simulated truth and copula-specific downstream BIC/nu fitting.
2. Stability is not the same as correctness. A wrong grouping can be stable,
   especially under strong correlation geometry.
3. Its model-selection layer could duplicate or conflict with existing Knee-WCSS
   and BIC criteria unless clearly labeled as a stability diagnostic.
4. Full adoption may add another method family when the chapter already has
   Methods 1, 2, and 3; better to use it as supporting diagnostics.

Bottom line: cite Yu et al. and add stability summaries inspired by it, but do
not replace the current Method 3 evaluation with it.

Important controls:

1. Record `min_eigenvalue`, condition number, number/proportion of negative
   off-diagonal correlations, mean positive rho, mean negative rho, and any
   eigen-repair or jitter.
2. Keep the same seeds and bootstrap indices across variants within a scenario
   so matched-bootstrap comparisons remain meaningful.
3. Do not compare negative-rho results only by raw ARI. Also report
   `Pr(between > within)`, separation, IQR, co-clustering stability, and V07
   region-use frequencies.
4. Separate "correlation geometry failure" from "grouping signal failure" by
   reporting Sigma conditioning and the estimated Kendall-rho sign matrix.

### Analysis outputs to add

Minimum outputs:

1. `pair_distance_uncertainty.csv` extended with negative/mixed Sigma scenarios.
2. `between_within_probability.csv` by scenario, gap, and variant.
3. `rank_stability.csv` and `matched_variant_beats.csv`.
4. `coclustering_stability.csv` at true K.
5. A V07-specific `region_frequency.csv`:
   - pair `(i,j)`
   - true pair type
   - Sigma rho sign
   - bootstrap Kendall-rho sign frequency
   - region selected frequency (`nwse`, `folded`)
6. A scenario-level `sigma_diagnostics.csv`:
   - min eigenvalue
   - condition number
   - negative off-diagonal proportion
   - mean positive rho
   - mean negative rho
   - jitter/eigen-repair flag
7. `subsample_index_manifest.csv`:
   - experiment id
   - replicate id
   - sample size
   - seed used for row selection
   - selected row indices or path to serialized indices
8. `truth_signature_summary.csv`:
   - truth case (`t_small_nu`, `t_large_nu`, grouped-t gap)
   - mean/median distance level
   - IQR level
   - co-clustering stability
   - selected-K stability
   - diagnostic decision: "ordinary t-like" or "grouped-t candidate"
9. Phase 2 confirmation artifacts:
   - `bic_jobs.csv`, cache/shard outputs, progress files, merged BIC table
   - `K_bic`, `S_star_bic`, `ARI_bic`
   - selected-structure nu/MAE queue and merged nu-error summaries

Main figures:

1. Heatmap of median `D_ij` by method and scenario.
2. Heatmap of IQR `D_ij` by method and scenario.
3. Co-clustering stability heatmap at true K.
4. Boxplot of oracle-K bootstrap ARI by Sigma sign class.
5. Scatter: separation mean vs IQR mean, colored by method and shaped by Sigma
   sign class.
6. V07 region-use heatmap for negative/mixed Sigma scenarios.
7. Signature plot comparing `t_small_nu`, `t_large_nu`, and grouped-t cases by
   median distance level, distance IQR, selected-K stability, and co-clustering.

### Claim boundaries for the thesis

Safe claim:

> Method 3 extracts a fast asymmetry-ratio signature that can separate ordinary
> t-copula null cases from grouped-t candidates and can screen which scenarios
> deserve expensive grouped-t recovery. Retaining the full bootstrap distance
> array makes instability visible, especially under smaller samples and
> negative or mixed-sign dependence, without requiring full grouped-t refitting
> inside every bootstrap replicate.

Claim to avoid:

> Method 3 is a replacement for refit-based group construction.

Claim to avoid:

> A statistic is better because it uses more bootstrap information.

The V09b evidence already warns against this. A thresholded bootstrap probability
can discard magnitude and rank information that hierarchical clustering needs.

## Devil's advocate stress test

Verdict: PASS with major caveats.

Critical issues: none.

Major caveats:

1. Adding negative rho after seeing positive-rho results can look like exploratory
   tuning unless the scenario list and primary metrics are fixed before rerun.
2. Negative dependence may reduce same-tail signal for reasons unrelated to the
   grouped degrees of freedom. The analysis must not interpret every ARI drop as
   a method failure.
3. Random mixed Sigma designs can create optimizer failures in BIC/nu layers.
   Keep the first negative-rho study focused on distance and oracle-K bootstrap
   diagnostics, then run BIC/nu only on selected stable scenarios.
4. If `signed_factor_050` sign labels align too closely with true nu groups, the
   design confounds correlation sign with group membership. Use at least one sign
   vector crossed against the true grouping.
5. The `n = 500` and `n = 200` runs reuse `U_1000`, but the distance matrices
   must still be recomputed on the selected rows. Reusing `D_1000` for a
   subsample would hide the finite-sample uncertainty this sensitivity check is
   meant to test.
6. The t-copula benchmarks must not be oversold as group-recovery successes.
   They are null/signature cases: the desired result is weak stable evidence for
   multiple groups.

## Suggested workflow split

No new installation is needed for the planning step. Ask before installing any
additional R packages or global tools.

Efficient worktree/thread split:

1. Workstream A, design/spec only:
   - Update `SPEC.md` or add a v2 uncertainty design spec.
   - Define truth cases, Sigma generators, subsampling rules, and acceptance
     criteria.
   - No long simulations.

2. Workstream B, implementation:
   - Extend `R/bootstrap_uncertainty.R` with negative/mixed Sigma scenarios and
     V07 region diagnostics.
   - Add t-copula truth cases and deterministic `n = 500`/`n = 200` row
     subsampling from stored `U_1000`.
   - Add C01_V07_V01 and C02_V07_V04 to the uncertainty variant set.
   - Add smoke tests.

3. Workstream C, production runs:
   - Run smoke first.
   - Run distance/oracle-K bootstrap diagnostics.
   - Only after inspection, create BIC jobs, run BIC shards, merge BIC, then run
     selected nu/MAE queue.

4. Workstream D, writing:
   - Convert the accepted RQ, design, and claim boundaries into chapter 4 prose.
   - Keep this separate from compute work to avoid mixing result generation and
     interpretation.

Suggested skills:

1. `academic-research-suite`: use for RQ refinement, methodology blueprint, and
   devil's-advocate checks before final chapter claims.
2. `pdf`: use for visual/PDF checks of the thesis chapter after writing changes.
3. `github:yeet` only if a clean commit/PR workflow is requested later.
4. Browser plugin only if you want visual inspection of generated plots in a
   local report/dashboard.

## Next concrete step

Implement a smoke-only v2 uncertainty extension:

```sh
AR_CODEX_BOOT_MODE=smoke \
AR_CODEX_BOOT_SIGMAS=equicorr_neg_005,ar1_neg_075,signed_factor_050 \
AR_CODEX_BOOT_TRUTHS=t_small_nu,t_large_nu,gt_small_gap \
AR_CODEX_BOOT_SAMPLE_SIZES=1000,500,200 \
Rscript scripts/chapter4/AR_Codex/scripts/50_bootstrap_uncertainty.R
```

Before using this command, the Sigma generators and output diagnostics need to
be added to the code, and the settings should include C01_V07_V01 and
C02_V07_V04. The first success criteria should be valid Sigma diagnostics,
stored subsample indices, finite `D_array` for all sample sizes, and a clear
t-copula versus grouped-t signature separation, not high ARI alone.
