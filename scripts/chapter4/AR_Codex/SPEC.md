# AR_Codex Execution Specification

## Project Context

This is an experimental module for an existing R codebase used in a master thesis project on grouped-t copula group reconstruction.

Existing Method 3 is an agglomerative clustering approach using asymmetry-ratio-based pairwise distances, such as `abs(log(zeta_ij))`, symmetrization, bootstrapping or consensus if available, K-selection, ARI/group recovery/runtime evaluation, and comparison with existing methods.

Main weakness to investigate: finite-sample instability and weak discrimination for medium/high degrees of freedom.

## Goal

Create a separate experimental module under `scripts/chapter4/AR_Codex/` to test 10 standalone asymmetry-ratio variants against the current Method 3 benchmark, then use evidence from individual results to propose and test one combined method.

All new code, scripts, outputs, plots, figures, logs, summaries, and reports for this exploration must live inside:

```text
scripts/chapter4/AR_Codex/
```

Do not overwrite existing implementation. Reuse/source existing project functions where possible. Assume execution from the project root unless told otherwise.

## Required Workflow

1. Inspect existing codebase.
2. Detect/document current Method 3 benchmark implementation.
3. Wrap existing benchmark reproducibly from `scripts/chapter4/AR_Codex/`.
4. Implement 10 standalone AR-based variants.
5. Run each variant under the same simulation/evaluation settings as benchmark.
6. Compare each variant to benchmark.
7. Analyze which components help.
8. Based only on individual results, propose one combined method.
9. Implement combined method.
10. Compare combined method against current Method 3 benchmark, V01-V10, and Method 1/2 if available.
11. Save all exploration outputs inside `scripts/chapter4/AR_Codex/`.

## Constraints

- Language: R.
- Keep code modular and readable.
- Avoid modifying existing files unless absolutely necessary.
- Source/import existing functions instead of copying when possible.
- Use `set.seed()` for reproducibility.
- Use relative paths from project root.
- Keep quick-test mode runnable if full simulations are expensive.
- Add comments and TODOs for assumptions/uncertainties.

## Git Requirements

Before implementation:

- Check whether the current directory is a Git repository.
- If not Git, do not initialize Git; record this in `task.md` and continue with folder tracking.
- If Git:
  - record current branch and working-tree status;
  - do not discard/reset/overwrite user changes;
  - do not modify uncommitted files outside `scripts/chapter4/AR_Codex/` unless necessary;
  - create branches by logical stage;
  - commit only coherent runnable/planning checkpoints;
  - never force-push, rebase automatically, or delete branches.

Minimum branch strategy:

- `ar-codex/setup`
- `ar-codex/individual-variants`
- `ar-codex/combined-method`
- `ar-codex/final-comparison`

Before each new stage:

- run Git status;
- record branch/status in `task.md`;
- update `task.md`;
- create/switch branch if needed.

After each stage:

- run relevant quick test;
- update `task.md`;
- commit if Git is available and the checkpoint is coherent.

## Mandatory Folder Structure

```text
scripts/chapter4/AR_Codex/
  SPEC.md
  task.md
  README.md
  run_all.R
  config/
    experiment_config.R
  R/
    ar_counts.R
    ar_transforms.R
    ar_distances.R
    ar_clustering.R
    ar_evaluation.R
    ar_variants.R
    ar_combined_method.R
    utils.R
  scripts/
    00_check_existing_code.R
    01_run_benchmark.R
    02_run_individual_variants.R
    03_analyze_individual_results.R
    04_run_combined_method.R
    05_compare_all_methods.R
  results/
    benchmark/
    individual_variants/
    combined/
    comparison/
  plots/
    benchmark/
    individual_variants/
    combined/
    comparison/
  logs/
```

All figures/plots from this exploration must be saved under `scripts/chapter4/AR_Codex/plots/`.

## First Codebase Inspection

Find:

- current Method 3 implementation;
- simulation data generator;
- true group-label storage;
- ARI/metrics functions;
- Method 1 and Method 2 runners if available;
- K-selection rule for Method 3.

Create or update:

```text
scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
```

Summarize relevant files, functions reused, expected inputs/outputs, missing dependencies, and ambiguous assumptions.

## Benchmark Wrapper

Implement a wrapper that runs current Method 3 exactly as implemented.

Save benchmark results under:

```text
scripts/chapter4/AR_Codex/results/benchmark/
scripts/chapter4/AR_Codex/plots/benchmark/
```

Do not modify benchmark logic.

## Individual Variants

For all variants:

- use same simulation settings, true group structure, replications, K-selection rule, and clustering linkage as benchmark wherever possible;
- include oracle-K option if feasible;
- use quick-test mode if full run is expensive;
- if Ward linkage is used, note AR distances may not be Euclidean;
- optionally test average/complete linkage as sensitivity, but do not mix into main comparison unless configured.

Compute at least ARI, selected K, confusion/co-clustering matrix if available, runtime, failure rate / NaN rate / zero-count rate, and within-true-group vs between-true-group distance summaries.

Save raw replicate results as `.rds` and `.csv`, summary tables as `.csv`, and plots as `.png` and `.pdf` where practical.

Required plots:

1. ARI boxplot by method/variant.
2. selected-K boxplot/barplot.
3. mean pairwise distance heatmap for benchmark and each variant.
4. co-clustering probability heatmap if applicable.
5. within-group vs between-group distance distributions.
6. runtime comparison.
7. failure/NaN/zero-count comparison.

### V01 Reciprocal-Balanced Ratio Transform

Use pairwise counts `A_ij(q)`, `B_ij(q)`.

```text
zeta_ij = A_ij / B_ij
D_ij = abs(zeta_ij - 1) / (zeta_ij + 1)
D_ij = abs(A_ij - B_ij) / (A_ij + B_ij)
```

Use safe zero-count handling.

### V02 Simple Absolute Deviation Transform

```text
D_ij = abs(zeta_ij - 1)
```

Use pseudo-counts to prevent division by zero.

### V03 Pseudo-Count Smoothed Log-Ratio

```text
zeta_ij = (A_ij + a) / (B_ij + a)
ell_ij = log(zeta_ij)
D_ij = abs(ell_ij)
```

Test `a = 0.5` and `a = 1` if feasible; otherwise use `a = 0.5`.

### V04 Variance-Adjusted Log-Ratio Distance

```text
zeta_ij = (A_ij + 0.5) / (B_ij + 0.5)
ell_ij = log(zeta_ij)
se_ij = sqrt(1 / (A_ij + 0.5) + 1 / (B_ij + 0.5))
D_ij = max(0, abs(ell_ij) - c * se_ij)
```

Use `c = 1` by default. Optionally test `c = 1.96`.

### V05 Multi-q Weighted Asymmetry Profile

Use `Q = c(0.5, 0.6, 0.7, 0.8, 0.85, 0.9)` unless sample size makes high q impossible.

```text
ell_ij(q) = log((A_ij(q) + 0.5) / (B_ij(q) + 0.5))
se_ij(q) = sqrt(1 / (A_ij(q) + 0.5) + 1 / (B_ij(q) + 0.5))
d_ij(q) = abs(ell_ij(q))
w_ij(q) = 1 / (se_ij(q)^2 + epsilon)
D_ij = sqrt(sum_q w_ij(q) * d_ij(q)^2 / sum_q w_ij(q))
```

### V06 Folded Upper/Lower Tail Asymmetry

For each `q >= 0.5`, compute upper-tail counts and corresponding lower-tail counts at `1 - q`.

```text
A_fold = A_upper + A_lower
B_fold = B_upper + B_lower
zeta_fold = (A_fold + 0.5) / (B_fold + 0.5)
D_ij = abs(log(zeta_fold))
```

Purpose: test whether doubling effective tail observations improves stability.

### V07 Correlation-Aware Region Choice

Estimate pairwise dependence `rho_ij`, preferably using the project's existing Kendall-tau-to-rho approximation.

Rule:

- if `rho_ij >= 0`, use upper/lower tail AR regions;
- if `rho_ij < 0`, use NW/SE corner asymmetry regions.

```text
D_ij = abs(log((A_region + 0.5) / (B_region + 0.5)))
```

If simulations only use positive correlations, still implement general logic and document whether it changes the experiment.

### V08 Signed Asymmetry Latent Tail-Score Model

Use signed log-ratios:

```text
ell_ij(q) = log((A_ij(q) + 0.5) / (B_ij(q) + 0.5))
```

Fit latent scores `theta_i` such that `ell_ij` approximately equals `theta_i - theta_j`.

Weighted least squares:

```text
min_theta sum_{i<j} w_ij * (ell_ij - (theta_i - theta_j))^2
mean(theta) = 0
w_ij = 1 / (se_ij^2 + epsilon)
```

Cluster using `abs(theta_i - theta_j)` as distance, or cluster `theta_i` directly into K groups. Save theta scores and plots.

### V09 Same-Group Asymmetry Test / Exchangeability Score

Treat same-group condition as approximately `zeta_ij = 1`.

```text
Z_ij = log((A_ij + 0.5) / (B_ij + 0.5)) / sqrt(1/(A_ij+0.5) + 1/(B_ij+0.5))
S_ij = exp(-Z_ij^2)
D_ij = 1 - S_ij
```

Cluster based on `D`.

### V10 Asymmetry Surface / Multi-Region Profile

Use more than one asymmetry region. At minimum:

- upper-tail triangle ratio;
- lower-tail folded counterpart;
- NW/SE ratio if applicable;
- multiple q values.

Construct pairwise profile vector. Use reliability-weighted Euclidean norm:

```text
D_ij = sqrt(sum_k w_ijk * r_ijk^2 / sum_k w_ijk)
```

where `r_ijk` is a region/q asymmetry log-ratio and `w_ijk` is inverse-variance or count-based reliability.

## Combined Method

After individual results, analyze improvements in ARI, selected-K stability, within/between distance separation, failure rate, and runtime.

Do not blindly combine all ideas.

Before implementation, update `task.md` with:

- which variants improved performance;
- which did not;
- included components;
- excluded components;
- evidence-based reason.

Likely combined candidate, only if supported:

- pseudo-count smoothed log-ratio;
- multi-q profile;
- reliability weighting;
- folded upper/lower tail counts;
- correlation-aware region selection;
- average/complete linkage if benchmark linkage is unstable.

Implement combined method in:

```text
scripts/chapter4/AR_Codex/R/ar_combined_method.R
```

## Final Report

Create:

```text
scripts/chapter4/AR_Codex/results/comparison/AR_Codex_report.md
```

Include codebase inventory summary, Git branch/checkpoint summary, task progress summary, benchmark description, variant definitions, experiment settings, summary table, plots, interpretation, combined method justification, final comparison, limitations, and recommended next steps.

## Runnable Scripts

Ensure these work in sequence:

```r
source("scripts/chapter4/AR_Codex/scripts/00_check_existing_code.R")
source("scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R")
source("scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R")
source("scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R")
source("scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R")
source("scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R")
```

Also maintain:

```text
scripts/chapter4/AR_Codex/run_all.R
```

## Implementation Order

Before large code changes:

1. inspect existing files;
2. identify current function names/data structures;
3. create/maintain `task.md`;
4. record Git status and branch strategy;
5. propose integration plan;
6. then implement.

When uncertain, prefer wrappers over modifying existing code, add TODO comments, record TODOs in `task.md`, keep quick-test mode runnable, and record new ideas before implementing them.

## Acceptance Criteria

- `scripts/chapter4/AR_Codex/` contains all new exploration work.
- `task.md` exists before substantial implementation.
- `task.md` is actively updated.
- Minimum Git branch strategy is followed if repository exists.
- Benchmark runs from `scripts/chapter4/AR_Codex/`.
- 10 variants run individually.
- Results, figures, plots, logs, and reports are saved under `scripts/chapter4/AR_Codex/`.
- Combined method is implemented only after individual analysis.
- Final comparison report is generated.
- Existing project code is not broken.
