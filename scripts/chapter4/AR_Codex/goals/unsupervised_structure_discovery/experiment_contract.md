# Experiment Contract: Unsupervised Grouped-t Copula Structure Discovery

## Research Question

Can an unsupervised data-driven method conditional
on grouped-t evidence distinguish grouped t-copula from t or Gaussian null copula, 
and recover the latent grouped degrees-of-freedom structure
with reliable `K` and `S` estimates?

## Scope

The goal session may propose and test any method that is defensible from the
data alone, including but not bounded by:

- asymmetry-ratio or exchangeability-property statistics;
- bootstrap stability tests;
- pairwise or blockwise tail-dependence contrasts;
- model-selection routes built from grouped-t, t, and Gaussian fits;
- hierarchical clustering, graph partitioning, spectral clustering, consensus
  clustering, or hybrid two-stage algorithms.

Existing Method 3 AR_Codex code can be used as a baseline and as reusable
infrastructure, but the session should not be constrained to Method 3.

## Non-Goals

- Do not use true labels to fit, tune, choose `K`, or choose a method.
- Do not claim success from a single seed or a single favorable setting.
- Do not run production-size simulations until a smoke run proves that all
  output tables, metrics, and reports are produced.
- Do not mix BIC/nu re-estimation into the first fast discovery layer unless the
  method explicitly depends on those quantities.
- Do not treat selected `K > 1` under t or Gaussian nulls as grouped-t evidence
  without a calibrated null diagnostic.


## Truth Cases

| ID | Role | `nu` | True labels for evaluation |
|---|---|---|---|
| `gt_gap_2_5_8_15` | grouped-t | `(2,2,5,5,8,8,15,15,15)` | `(1,1,2,2,3,3,4,4,4)` |
| `gt_gap_2_5_10_30` | grouped-t | `(2,2,5,5,10,10,30,30,30)` | `(1,1,2,2,3,3,4,4,4)` |
| `t_nu5` | ordinary t null | `(5,5,5,5,5,5,5,5,5)` | one group; grouped labels not used for ARI |
| `gaussian` | Gaussian null | `Inf` | one group; grouped labels not used for ARI |

## Scale Matrices

| ID | Definition |
|---|---|
| `equicorr_070` | `Sigma_ij = 0.7` for `i != j`, diagonal `1` |
| `equicorr_020` | `Sigma_ij = 0.2` for `i != j`, diagonal `1` |
| `equicorr_070` | `Sigma_ij = -0.1` for `i != j`, diagonal `1` |
| `ar1_neg_075` | `Sigma_ij = (-0.75)^abs(i-j)` |
| `blocked_alt_sign_050` | `Sigma = (1 - 0.5) I + 0.5 s s'`, diagonal `1`, block-alternating signs |

Every generated Sigma must be checked for symmetry, unit diagonal, minimum
eigenvalue, condition number, negative off-diagonal proportion, and repair
status.

## Sample Sizes And Replication

Final requested grid:

- `N = 200, 500, 1000`
- bootstrap `B = 100` when bootstrap is used
- outer replications `R >= 30`, with `R = 50` preferred for final reported.

Use paired subsampling when possible: simulate `N = 1000` once per replicate,
then evaluate deterministic row subsets of size `500` and `200`. This reduces
Monte Carlo noise in sample-size comparisons.

## Evaluation Metrics

Use Table 1 from
`scripts/chapter4/AR_Codex/report/method3_exploration_synthesis_codex.tex` as
the metric layer contract.

### Grouped-t Recovery Metrics

- selected `K`, `K_error`, `Pr(K_selected = K_true)`;
- selected-structure ARI;
- oracle-`K` ARI;
- mean ARI over candidate `K`;
- best ARI over candidate `K`;
- Fowlkes-Mallows summaries;
- between-vs-within distance separation;
- parameter confirmation: fitted grouped-t `nu_hat`, MAE, RMSE, if feasible.

### Null-Separation Metrics

For `t_nu5` and `gaussian`, do not report grouped recovery ARI as the primary
metric. Report:

- false grouped-structure rate: `Pr(K_selected > 1)`;
- distribution of grouped-t evidence scores under null vs grouped cases;
- calibrated rejection rate at fixed null false-positive targets;
- selected `K` distribution;
- bootstrap co-clustering stability under null;
- whether selected partitions mimic the grouped-t template by chance.

### Uncertainty Metrics

- bootstrap distance median, IQR, standard error, and upper quantiles;
- co-clustering probabilities;
- variable-level agreement/Jaccard;
- Yu-style `S_min(K)` profile;
- confidence intervals over outer replicates for the final headline metrics.

### Cost Metrics

- Computation time;
- Computation working memory taken. 

## Success Criteria

Primary target:

- For grouped-t cases where `N >= 200` and signal is not deliberately weak, `N >= 500` signal is strong. 
  Which means selected-structure ARI should be at least `0.8` when`N >= 500`, or the method should
  explain clearly why the target is not attainable under that setting.

Secondary target:

- The method should distinguish grouped-t from ordinary t and Gaussian with a
  useful operating point, for example high grouped-t detection rate at a low
  null false-positive rate. The exact threshold must be calibrated from
  simulation and reported, not chosen from the true labels of a single dataset.

## Method Admission Gate

For each candidate method, write a short admissibility note before coding:

1. What population-level quantity does the method estimate?
2. Under ordinary t copula with common df, should this quantity be zero, constant,
   exchangeable, or otherwise null-invariant?
3. Under grouped-t copula, why should the quantity differ by df group?
4. How does the method avoid being dominated by Sigma geometry?
5. What information is discarded by aggregation?
6. Give one reason the method might fail before simulation.

Do not pilot a method if this note shows it cannot distinguish grouped-t
structure from ordinary t/Gaussian null behavior.


## Hard Completion And Iteration Rules

The goal is not complete merely because a pipeline ran or a negative report was written.

Completion requires at least one final method that satisfies:

- grouped cases with `N >= 500`: mean selected-structure ARI >= 0.8;
- null cases: calibrated `Pr(K > 1)` or grouped rejection rate <= 0.10;

Do not run production until a pilot method satisfies the pilot success gate:

- grouped pilot cases with `N >= 500`: mean selected-structure ARI >= 0.8;
- null pilot cases: grouped false positive rate <= 0.10.

If no pilot method satisfies the gate, iterate method design diagnose failure, and run another pilot. 

Each iteration must include:

1. diagnose failure layer: distance signal, tree recovery, K selection, null
   calibration, parameter/model confirmation, or bootstrap stability;
2. modify one method component or add one justified candidate;
3. rerun the pilot;
4. compare against previous pilot results.

After three failed pilot-design cycles, stop and report blocked status with:

- methods tried;
- best grouped selected ARI and oracle-K ARI;
- null false positive rates;
- diagnosis of why the target appears unattainable under current assumptions;
- concrete options for relaxing assumptions or changing the method class.


## Required Deliverables

1. A runnable `.Rmd` script for an intuitive pilot run.
2. A reusable pipeline script or set of R helper functions for the final method.
3. Simulation output tables for all requested truth/Sigma/N settings.
4. An analytical section explaining why the statistic should separate grouped-t from ordinary t/Gaussian nulls, what assumptions it uses, and which empirical failure mode invalidated or supported that reasoning.
5. Replicate-level raw summary table with seeds and selected structures.
6. Final method report with:
   - candidate methods tried;
   - rejected methods and reasons;
   - final method definition;
   - grouped-t recovery performance;
   - t/Gaussian null behavior;
   - uncertainty analysis;
   - runtime and computational limitations.

## Stage Gates

1. Design gate: finalize assumptions, methods to test, and metrics.
2. Smoke gate: run tiny settings, for example `N = 80`, `B = 5`, `R = 2`.
3. Pilot gate: run a reduced grid, for example one grouped case, one null case,
   two Sigmas, `N = 200, 500`, `B = 100`, `R = 5`.
4. Method-freeze gate: choose final method(s) before production.
5. Production gate: run full requested grid with `B = 100`, `R = 30`.
6. Report gate: render the Rmd/report and verify all tables are generated from
   saved replicate-level outputs.


## Task Log Requirement

Maintain `task.md` in the goal directory throughout the run. It must record:

- workflow steps and stage-gate status;
- commands run and key outputs;
- pilot results and failure diagnoses;
- method changes between iterations;
- decisions to continue, freeze, rerun, or stop.

Before every stage gate and before declaring completion, review and update
`task.md`.