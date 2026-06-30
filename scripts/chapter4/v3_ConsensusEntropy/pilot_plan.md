# Method 3 Consensus-Entropy Pilot Plan

## Scope

Run a small grouped-t copula pilot to test whether the AR-based bootstrap
consensus-entropy method separates the four true grouped degrees-of-freedom
blocks.

Work directory:

```text
scripts/chapter4/v3_ConsensusEntropy/
```

This plan covers the experiment design, stored data products, and reporting
analytics. It does not run the experiment.

## Assumptions

- The true grouping is `S0 = c(1,1,2,2,3,3,4,4,4)`.
- The true group degrees of freedom are `nu0 = c(2,5,8,15)`, mapped through
  `S0` to variable-level degrees of freedom
  `c(2,2,5,5,8,8,15,15,15)`.
- The scale matrix is 9-dimensional equicorrelation with off-diagonal
  `rho = 0.7`.
- Candidate `K` values are `1:9`. 
- The AR distance variant is `C02_V07_V04`, matching the current Method 3
  combined variant:
  correlation-aware region choice plus V04-style variance-adjusted log-ratio
  shrinkage.
- The pilot uses `R = 10` outer samples for each `N in c(200, 500, 1000)`.
- Each outer sample uses `B = 200` nonparametric bootstrap resamples.

## Linkage Choice

Use complete linkage for the pilot.

Store `linkage = "complete"` in every output. If complete linkage performs
poorly, run a later sensitivity pass with `average`; do not mix both in the
first pilot.

## Data Generation

For each `N in c(200, 500, 1000)` and each `rep = 1:10`:

1. Set deterministic seeds from a single base seed, with separate data and
   bootstrap seeds.
2. Build
   `Sigma <- matrix(0.7, 9, 9); diag(Sigma) <- 1`.
3. Simulate
   `U <- nvmix::rgStudentcopula(N, groupings = S0, df = nu0, scale = Sigma)`.
4. Store the input object in a raw `.rds` file so the analytics report can be
   rerun without regenerating data.

## Bootstrap Distance and Tree Pipeline

For each outer sample:

1. For `b = 1:B`, bootstrap rows from `U`.
2. Compute `D^(b)` with `C02_V07_V04`:
   - estimate pairwise Kendall correlation in the bootstrap sample;
   - use `folded` region for nonnegative correlation and `nwse` for negative
     correlation;
   - compute smoothed log-ratio `ell_ij`;
   - compute standard error `s_ij`;
   - set `D_ij = max(0, abs(ell_ij) - s_ij)`.
3. Cluster each `D^(b)` using `hclust(as.dist(D^(b)), method = "complete")`.
4. For every `K in R`, cut each bootstrap tree and store the bootstrap labels.
5. Also compute the median distance matrix `D_median` and its complete-linkage
   tree for reconstructing a selected final grouping.
6. Record `structure_runtime_sec`, measured from the start of bootstrap
   resampling/distance construction through the creation of `S_star`. This
   excludes the later `fitgStudentcopula()` re-estimation of `nu`, so the
   structural discovery cost can be evaluated separately from model-fitting
   cost.

## Consensus, Entropy, and K Selection

For each outer sample and each candidate `K`:

1. Build the consensus matrix
   `F_ij(K) = mean_b[cluster_b,K(i) == cluster_b,K(j)]`.
2. Build normalized binary entropy
   `H_ij(K) = -{F_ij log(F_ij) + (1-F_ij) log(1-F_ij)} / log(2)`,
   with diagonal set to zero.
3. Compute
   `MeanEntropy_K = mean(H_ij(K), i < j)`.
4. Compute unsupervised consensus contrast from the candidate partition used
   for that `K`. Use the median-distance tree cut at `K` as the reference
   partition:
   `mean(F_ij within selected blocks) - mean(F_ij between selected blocks)`.
   This avoids using `S0` inside the K-selection rule.
5. Compute
   `StableBlockScore_K = ConsensusContrast_K * (1 - MeanEntropy_K)`.
6. Select
   `K_star = argmax_K StableBlockScore_K`.
   Break ties by choosing the smaller `K`, because over-splitting is easier
   when entropy is low.
7. Reconstruct
   `S_star = cutree(hclust(as.dist(D_median), method = "complete"), k = K_star)`,
   normalized to labels `1, 2, ...`.

Rationale for this first-pilot reconstruction rule:

- `D_median` is on the original AR-distance scale, so the final tree uses the
  same dissimilarity object as the bootstrap trees.
- The consensus and entropy matrices are stability summaries conditional on
  `K`; they are excellent for choosing `K`, but they do not define a single
  canonical hierarchy across all `K` without an additional design choice.
- Using the median-distance tree separates the two decisions cleanly:
  consensus-entropy chooses `K_star`, and the robust central AR-distance tree
  supplies the final partition at that `K_star`.
- A later sensitivity run can compare this against consensus-based
  reconstruction, for example `hclust(as.dist(1 - F(K_star)))`, but that should
  be treated as a second estimator rather than silently mixed into this pilot.

Important distinction:

- K selection uses unsupervised contrast from the selected partition.
- Evaluation metrics may use the truth `S0`.

## Truth-Based Evaluation Metrics

For each outer sample:

1. `oracle_ARI_K4`: ARI between `S0` and the median-distance tree cut at `K = 4`.
2. `mean_ARI_over_K`: mean ARI over `K = 1:9` using the median-distance tree
   cuts.
3. `selected_K_ARI`: ARI between `S0` and `S_star`.
4. `K_error = K_star - 4` and `abs_K_error = abs(K_star - 4)`.
5. `S_star_string`: selected structure as a space-separated string.
6. `structure_runtime_sec`: time from bootstrap start to `S_star`.
7. `nu_fit_runtime_sec`: time for the selected-structure grouped-t refit.
8. `total_runtime_sec`: full outer replicate runtime.

For every candidate `K`, also store `ARI_K` so the report can compare the
StableBlockScore profile against the truth-based ARI profile.

## Re-estimated Nu Metrics

For each outer sample after selecting `S_star`:

1. Fit
   `nvmix::fitgStudentcopula(u = U, groupings = S_star, scale = NULL,
   df.init = rep(5, K_star), fit.method = "joint-MLE", verbose = FALSE)`.
2. Map fitted group-level `hat_nu` back to variable-level values through
   `S_star`.
3. Compare variable-level fitted degrees of freedom to
   `nu0[S0] = c(2,2,5,5,8,8,15,15,15)`.
4. Store:
   - `nu_hat_string`;
   - `nu_variable_hat_string`;
   - `nu_MAE`;
   - `nu_RMSE`;
   - convergence/failure flag and error message.

Because group labels are arbitrary, the variable-level comparison avoids a
label-matching problem. It still penalizes wrong grouping and wrong fitted
degrees of freedom.

## Output Files

Recommended files:

```text
scripts/chapter4/v3_ConsensusEntropy/
  pilot_plan.md
  run_pilot_consensus_entropy.R
  analyze_pilot_consensus_entropy.Rmd
  results/
    pilot_consensus_entropy.rds
    replicate_summary.csv
    k_metrics.csv
    consensus_heatmap_long.csv
    entropy_heatmap_long.csv
    raw_manifest.csv
    raw/
      n0200_rep001.rds
      ...
```

The main RDS should contain:

- `config`
- `replicate_summary`
- `k_metrics`
- `consensus_heatmap_long`
- `entropy_heatmap_long`
- `raw_manifest`

Store heatmap matrices for at least:

- the selected illustrative replicate with high `selected_K_ARI`;
- optionally one weak/failure replicate if present.

Do not store all `D^(b)` arrays in CSV. Keep large bootstrap arrays only in raw
RDS files.

## R Markdown Analytics Report

Create:

```text
scripts/chapter4/v3_ConsensusEntropy/analyze_pilot_consensus_entropy.Rmd
```

The report should only read stored outputs. It should not regenerate data.

Include a short method note:

- Method 2 used the consensus matrix as a new distance object and clustered
  again for the final structure, e.g. `hclust(as.dist(F), method = "ward.D2")`
  or an equivalent Ward-style consensus-distance tree.
- This pilot separates the two decisions: consensus-entropy selects `K_star`,
  while the robust central AR-distance tree supplies `S_star`.
- This distinction should be stated before the K-selection plots, because the
  final structure is not reconstructed by clustering the consensus matrix.

Minimum sections:

1. Configuration table
   - `N`, `R`, `B`, `rho`, `nu0`, `S0`, linkage, method, candidate `K`.
2. K-selection metric curves
   - line plot over `K` for `StableBlockScore_K`, `MeanEntropy_K`, and
     `ConsensusContrast_K`;
   - produce separate panels/sections by `N`;
   - within each `N`, optionally color/alpha by outer replicate;
   - add a vertical reference line at `K0 = 4`.
3. K-selection table
   - separate selected-`K` count table for each `N`;
   - separate per-replicate table for each `N` with `N`, `rep`, `K_star`, `S_star_string`,
     `oracle_ARI_K4`, `mean_ARI_over_K`, `selected_K_ARI`, `K_error`,
     `nu_MAE`, `nu_RMSE`, `structure_runtime_sec`, `nu_fit_runtime_sec`, and
     `total_runtime_sec`.
4. Consensus heatmap example
   - choose one representative replicate separately for each `N`, preferably
     with high `selected_K_ARI` and `K_star = 4` if available;
   - plot `F(K_star)` ordered by `S_star`;
   - optionally show `F(K = 4)` ordered by `S0` for oracle interpretation.
5. Entropy heatmap example
   - same replicate and ordering as the consensus heatmap, separately by `N`;
   - interpret low-entropy block and between-block certainty.
6. Accuracy summary
   - separate summary table for each `N`;
   - selected-K distribution;
   - mean/sd of oracle ARI at `K = 4`;
   - mean/sd of selected-K ARI;
   - mean/sd of `nu_MAE` and `nu_RMSE`;
   - mean/sd of `structure_runtime_sec`, `nu_fit_runtime_sec`, and
     `total_runtime_sec`.

## Quick Verification Before Full Pilot

Before running the requested `R = 10`, `B = 200` pilot, run a smoke setting:

```r
N_values <- c(200)
R <- 1
B <- 5
K_range <- 2:5
```

Verify:

- all required packages load;
- `D^(b)` matrices are finite, symmetric, and zero-diagonal;
- consensus and entropy matrices have values in `[0, 1]`;
- `K_star` is in `K_range`;
- `fitgStudentcopula()` returns a fitted object or a captured failure row;
- the Rmd can knit from stored smoke outputs.

Only after this smoke check should the full pilot run be started.
