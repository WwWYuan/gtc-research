# AR_Codex V2 Execution Specification

## Project Context

AR_Codex is an isolated experimental module for grouped-t copula group reconstruction. V1 produced a runnable prototype for asymmetry-ratio variants. V2 is a production-scale iteration with larger simulation settings, explicit BIC and Knee-WCSS K-selection, stable variant numbering, benchmark group-structure recording, and a separate random-rho unit-ball experiment.

All new V2 code, scripts, outputs, plots, logs, summaries, and reports must stay inside:

```text
scripts/chapter4/AR_Codex/
```

Do not modify the existing upstream project implementation unless absolutely necessary. Reuse/source existing project functions where possible. Assume execution from the project root.

## V2 Goals

1. Use the old absolute-deviation prototype as the benchmark: `V02 = abs(zeta - 1)` with pseudo-count handling.
2. Run full-mode settings `N = 1000`, `B = 100`, and `replicates = 20`.
3. Use both BIC and Knee-WCSS K-selection.
4. Compare `V01`-`V04` first.
5. Compare all active V2 methods together: `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, `V09b`.
6. Exclude `V06`, `V08`, and `V10` from active V2 runs.
7. Record `S_true`, benchmark `V02` group structures, `S_oracle`, `S_star_bic`, and `S_star_knee`.
8. Run a separate random-rho unit-ball experiment for `V05`, `V07`, and `C02_V05_V07`.

## Git Workflow

Start from a clean `ar-codex/final-comparison` history. Use these V2 branches:

- `ar-codex/v2-spec`
- `ar-codex/v2-core-variants`
- `ar-codex/v2-v09-bootstrap`
- `ar-codex/v2-random-rho`
- `ar-codex/v2-final`

Before each stage, run Git status and update `task.md`. After each coherent runnable checkpoint, run a relevant quick test, update `task.md`, and commit. Never reset, rebase automatically, force-push, delete branches, or overwrite user changes.

## Configuration

Full mode:

```text
n = 1000
B = 100
reps = 20
q = 0.5
K_range = 2:7
linkage = complete
```

Quick mode remains small and is used for smoke tests before full runs.

Active constants:

```text
V09B_EPSILON = 0.1
Q_GRID = c(0.5, 0.6, 0.7, 0.8, 0.85, 0.9)
PSEUDOCOUNT = 0.5
```

If `V09b` is too noisy or ineffective, add a `task.md` TODO to test a larger epsilon.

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

## Runnable Scripts

The V2 pipeline must run from the project root:

```r
source("scripts/chapter4/AR_Codex/run_all.R")
```

Stage scripts must remain runnable individually:

```r
source("scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R")
source("scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R")
source("scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R")
source("scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R")
source("scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R")
source("scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R")
```

## Acceptance Criteria

- `SPEC.md`, `task.md`, and `GOAL_v2_prompt.md` reflect V2.
- Quick mode passes before any full run.
- Full mode uses `N = 1000`, `B = 100`, `reps = 20`.
- `V02` is the benchmark and its group structures are recorded.
- Active fixed-Sigma summaries contain only `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, and `V09b`.
- `V06`, `V08`, and `V10` are absent from V2 active summaries.
- BIC and Knee-WCSS K-selection metrics are both reported.
- S vectors are saved in raw and CSV-safe forms.
- Random-rho outputs are separate and include only `V05`, `V07`, and `C02_V05_V07`.
- Existing upstream project code remains unbroken.
