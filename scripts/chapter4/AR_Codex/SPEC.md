# AR_Codex V2 Execution Specification

## Project Context

AR_Codex is an isolated experimental module for grouped-t copula group reconstruction. V1 produced a runnable prototype for asymmetry-ratio variants. V2 is a production-scale iteration with target-size simulation settings, explicit BIC and Knee-WCSS K-selection, stable variant numbering, benchmark group-structure recording, selected-structure degrees-of-freedom re-estimation, MAE reporting, and a separate random-rho unit-ball experiment.

All new V2 code, scripts, outputs, plots, logs, summaries, and reports must stay inside:

```text
scripts/chapter4/AR_Codex/
```

Do not modify the existing upstream project implementation unless absolutely necessary. Reuse/source existing project functions where possible. Assume execution from the project root.

## V2 Goals

1. Use the old absolute-deviation prototype as the benchmark: `V02 = abs(zeta - 1)` with pseudo-count handling.
2. Run staged target-size settings:
   - Tier B target-size confirmation first: `N = 1000`, `B = 100`, `replicates = 5`.
   - Tier A full target production second: `N = 1000`, `B = 100`, `replicates = 20`.
3. Use both BIC and Knee-WCSS K-selection.
4. Compare `V01`-`V04` first.
5. Compare all active V2 methods together: `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, `V09b`.
6. Exclude `V06`, `V08`, and `V10` from active V2 runs.
7. Record `S_true`, benchmark `V02` group structures, `S_oracle`, `S_star_bic`, and `S_star_knee`.
8. Re-estimate grouped degrees of freedom from selected `S_star` structures using the same stored replicate data and report MAE summaries.
9. Run a separate random-rho unit-ball experiment for `V05`, `V07`, and `C02_V05_V07`.

## Git Workflow

Start from a clean `ar-codex/final-comparison` history. Use these V2 branches:

- `ar-codex/v2-spec`
- `ar-codex/v2-core-variants`
- `ar-codex/v2-v09-bootstrap`
- `ar-codex/v2-random-rho`
- `ar-codex/v2-final`

Before each stage, run Git status and update `task.md`. After each coherent runnable checkpoint, run a relevant quick test, update `task.md`, and commit. Never reset, rebase automatically, force-push, delete branches, or overwrite user changes.

## Configuration

Tier B target-size confirmation:

```text
n = 1000
B = 100
reps = 5
q = 0.5
K_range = 2:7
linkage = complete
```

Tier A full target production:

```text
n = 1000
B = 100
reps = 20
q = 0.5
K_range = 2:7
linkage = complete
```

Quick mode remains small and is used for smoke tests before full runs.

Do not add an `n = 200` reduced-size tier unless the user explicitly requests it later.

Active constants:

```text
V09B_EPSILON = 0.1
Q_GRID = c(0.5, 0.6, 0.7, 0.8, 0.85, 0.9)
PSEUDOCOUNT = 0.5
```

If `V09b` is too noisy or ineffective, add a `task.md` TODO to test a larger epsilon.

## Three-Layer Execution Architecture

V2 execution is compute-first. Plotting and final report generation must be delayed until the required compute layers have finished or have explicitly marked incomplete jobs.

### Layer 1: AR Data, Distance, and Clustering

Layer 1 must:

- Generate each replicate data matrix `U` using deterministic seeds.
- Persist `U` or an equivalent reproducible dataset artifact for every replicate so later BIC and degrees-of-freedom re-estimation use the exact same data.
- Store seed metadata, fixed/random Sigma metadata, AR distance matrices, hierarchical clustering objects or enough state to reconstruct `cutree()`, WCSS/Knee outputs, `S_oracle`, `S_star_knee`, and candidate `S(K)` for the full configured `K_range`.
- Write data and structure artifacts before any expensive downstream queue begins.
- Not generate plots.

### Layer 2: BIC Queue

BIC must be decoupled from the main AR loop. The BIC layer must:

- Compute BIC for the full configured `K_range`; do not screen or drop candidate K values.
- Use one job per unique `(experiment, replicate, S_vector)` where possible, so identical group structures across methods and K values reuse the same fit.
- Use `fitgStudentcopula()` with `scale = NULL`; do not provide a precomputed scale unless the user explicitly approves that change later.
- Store queue, cache, progress, and shard artifacts under `scripts/chapter4/AR_Codex/results/bic_queue/`.
- Support groupwise-MLE warm start before joint-MLE:
  - first try `fitgStudentcopula(..., fit.method = "groupewise-MLE")`;
  - use its estimated df as `df.init` for `fit.method = "joint-MLE"`;
  - if warm start fails, fall back to `df.init = rep(5, k)`;
  - record which initialization was used.
- Support optimizer-control diagnostics:
  - compare default joint-MLE against limited `control.optim$maxit` settings;
  - record whether a fit used default or limited optimizer settings;
  - do not silently use approximate optimizer settings as final production defaults until timing and BIC/K stability are reported.
- Avoid tiny time caps. Do not reduce `AR_CODEX_BIC_TIMEOUT_SEC` below 300 seconds without asking the user.
- Be resumable and shardable:
  - cache completed jobs;
  - skip completed cache entries;
  - write progress after every completed or failed job;
  - support shard arguments or environment variables for parallel workers;
  - never allow one worker to overwrite another worker's shard output.
- Store method, replicate, K, `S_vector`, AIC, BIC, `runtime_sec`, status, error message, fit strategy, initialization strategy, optimizer strategy, and cache key.
- Include a BIC merge script that:
  - merges BIC cache/shards back into replicate-level outputs;
  - computes `K_bic`, `S_star_bic`, and `ARI_bic`;
  - regenerates final summaries and reports only after required compute is complete or explicitly marked incomplete.
- Include a pre-production BIC diagnostic:
  - use one fixed-Sigma replicate;
  - use active V2 methods or at least `V02` plus one non-benchmark active method;
  - use the full `K_range = 2:7`;
  - compare runtime and BIC results for current joint-MLE, groupwise warm start + joint-MLE, and groupwise warm start + joint-MLE with limited optimizer `maxit`;
  - report the diagnostic timing table and recommend the production BIC strategy before running the full queue.
- Not generate plots.

Parallel BIC execution may use independent workers or subagents only after the BIC queue has been implemented and quick-tested. Each worker must process a disjoint shard and write shard-specific files. Workers must not edit source code, `task.md`, final summaries, or plots. The main agent alone merges shard outputs and updates final reports.

### Layer 3: Selected-Structure Re-Estimation and MAE

Layer 3 uses the same stored `U` from Layer 1 and the selected `S_star` structures from Layer 2. It must:

- Re-estimate grouped degrees of freedom for selected structures to obtain `nu_hat`.
- Record which selected structure was used, such as `S_star_bic` and/or `S_star_knee`.
- Compute MAE summaries, including variable-wise MAE after mapping each variable to its selected group df, and replicate/sample-wise MAE summaries where appropriate.
- Store re-estimation runtime, status, errors, `nu_hat`, selected structure source, and MAE outputs.
- Be designed as a resumable and shardable queue because re-estimation may be expensive.
- Generate plots and final reports only after BIC and required re-estimation outputs are complete or explicitly marked incomplete.

## Active Variants

- `V01`: reciprocal-balanced ratio transform.
- `V02`: absolute-deviation transform benchmark, `D_ij = abs(zeta_ij - 1)` with pseudo-count handling.
- `V03`: pseudo-count smoothed absolute log-ratio.
- `V04`: variance-adjusted log-ratio distance.
- `V05`: multi-q weighted asymmetry profile.
- `V07`: correlation-aware region choice.
- `V09a`: current bootstrap usage of the exchangeability score.
- `V09b`: bootstrap probability score.

Inactive in V2 active comparisons:

- `V06`: folded upper/lower tail asymmetry.
- `V08`: signed latent tail-score model.
- `V10`: asymmetry surface / multi-region profile.

Keep numbering stable. Do not rename old variants or reuse inactive numbers for different methods.

## V09b Definition

For each pair `(i, j)`, compute bootstrap log-ratios:

```text
ell_ij^(b) = log((A_ij^(b) + 0.5) / (B_ij^(b) + 0.5))
S_ij = Pr_Boot(|ell_ij^(b)| < epsilon)
D_ij = 1 - S_ij
```

Use `epsilon = 0.1` initially. Save bootstrap probability matrices where practical.

## K-Selection and Group Structures

Every method/replicate must compute and record:

- `K_bic`: selected by minimum valid BIC from the existing `AIC_BIC()` helper.
- `K_knee`: selected by Knee-WCSS from existing `find_knee()`.
- `S_true`: true group labels.
- `S_oracle`: `cutree(hc, k = true_K)`.
- `S_star_bic`: `cutree(hc, k = K_bic)`.
- `S_star_knee`: `cutree(hc, k = K_knee)`.
- `ARI_bic`: ARI for `S_star_bic`.
- `ARI_knee`: ARI for `S_star_knee`.
- `oracle_ARI`: ARI for `S_oracle`.

Save S vectors in raw `.rds` files and CSV-safe string columns.

Benchmark `V02` group structures must be explicitly included in benchmark outputs and final comparison outputs.

The selected structures are also inputs to Layer 3 re-estimation. The exact replicate `U` used to produce those structures must remain available for re-estimation; do not regenerate data without matching the original seed and metadata.

## Fixed-Sigma Outputs

Save fixed-Sigma outputs under existing AR_Codex result and plot folders:

```text
results/benchmark/
results/individual_variants/
results/comparison/
plots/benchmark/
plots/individual_variants/
plots/comparison/
```

Required result files include replicate CSVs, summary CSVs, raw `.rds`, distance-separation outputs, mean distance heatmaps, co-clustering heatmaps, K-selection plots, runtime plots, and a V2 report.

For V2 staged execution, fixed-Sigma outputs should distinguish Tier B and Tier A either by separate directories, prefixes, or explicit `tier` columns. Compute artifacts must be written before plot artifacts.

## Random-Rho Unit-Ball Experiment

Run after the fixed-Sigma experiment as a separate stage.

Generate one positive-definite scale/correlation matrix per replicate:

1. Sample latent vectors from a symmetric unit ball.
2. Build a Gram matrix.
3. Normalize to a correlation matrix with unit diagonal.
4. Apply eigen-repair and diagonal jitter until positive definite.

Test only:

- `V05`
- `V07`
- `C02_V05_V07`

Save random-rho outputs separately:

```text
results/random_rho/
plots/random_rho/
```

For every generated matrix, record symmetry check, unit diagonal check, minimum eigenvalue, jitter used, and whether positive definiteness passed.

The random-rho experiment follows the same three-layer compute architecture: persist data and Sigma artifacts first, run BIC through the resumable queue, run selected-structure re-estimation/MAE, and delay plots until compute is complete or marked incomplete.

## Runnable Scripts

The V2 pipeline must run from the project root:

```r
source("scripts/chapter4/AR_Codex/run_all.R")
```

For long target-size runs, `run_all.R` must not be the only production entry point. BIC and re-estimation must have resumable queue runners before full production is attempted.

Stage scripts must remain runnable individually:

```r
source("scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R")
source("scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R")
source("scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R")
source("scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R")
source("scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R")
source("scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R")
```

Additional queue scripts may be added for Layer 1 artifact generation, BIC job creation/execution/merge, and Layer 3 re-estimation/MAE.

## Acceptance Criteria

- `SPEC.md`, `task.md`, and `GOAL_v2_prompt.md` reflect V2.
- Quick mode passes before any full run.
- Tier B runs first with `N = 1000`, `B = 100`, `reps = 5`.
- Tier A runs second with `N = 1000`, `B = 100`, `reps = 20`.
- No `n = 200` tier is added unless explicitly requested later.
- `V02` is the benchmark and its group structures are recorded.
- Active fixed-Sigma summaries contain only `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, and `V09b`.
- `V06`, `V08`, and `V10` are absent from V2 active summaries.
- BIC and Knee-WCSS K-selection metrics are both reported.
- BIC is computed through a resumable/cacheable queue for the full `K_range`; tiny time caps are not used to make final outputs appear complete.
- S vectors are saved in raw and CSV-safe forms.
- The exact replicate data and seed metadata are stored so Layer 3 re-estimation uses the same data as Layer 1.
- `nu_hat` re-estimation outputs and MAE summaries are stored after selected `S_star` structures are available.
- Plotting and final reports happen only after required BIC and re-estimation compute is complete or explicitly marked incomplete.
- Random-rho outputs are separate and include only `V05`, `V07`, and `C02_V05_V07`.
- Existing upstream project code remains unbroken.
