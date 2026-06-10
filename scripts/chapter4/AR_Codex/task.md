# AR_Codex Task Tracker

## Project Goal

Test 10 individual asymmetry-ratio-based improvements to Method 3 for grouped-t copula group reconstruction, compare each against the current benchmark, then propose and implement an evidence-based combined method. All exploration files are kept under `scripts/chapter4/AR_Codex/`.

## Git Status

- Is this a Git repository? Yes.
- Starting branch: `main`.
- Working tree status before setup: clean (`git status --short --branch` returned `## main`).
- Current setup branch: `ar-codex/setup`.
- Branch strategy chosen: minimum branch strategy.
- Branches:
  - `ar-codex/setup`
  - `ar-codex/individual-variants`
  - `ar-codex/combined-method`
  - `ar-codex/final-comparison`
- Notes about uncommitted user changes: none detected before setup.

## Benchmark

- [ ] Locate current Method 3 benchmark implementation
- [ ] Wrap benchmark in AR_Codex
- [ ] Run quick benchmark test
- [ ] Run full benchmark
- [ ] Save benchmark results
- [ ] Save benchmark plots
- Notes: setup files created only; benchmark implementation has not started.

## Individual Variants

| ID | Variant | Implemented | Quick Test | Full Run | Results Saved | Compared to Benchmark | Notes |
|----|---------|-------------|------------|----------|---------------|------------------------|-------|
| V01 | Reciprocal-balanced ratio transform | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V02 | Simple absolute deviation transform | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V03 | Pseudo-count smoothed log-ratio | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V04 | Variance-adjusted log-ratio distance | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V05 | Multi-q weighted asymmetry profile | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V06 | Folded upper/lower tail asymmetry | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V07 | Correlation-aware region choice | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V08 | Signed asymmetry latent tail-score model | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V09 | Same-group asymmetry test / exchangeability score | [ ] | [ ] | [ ] | [ ] | [ ] | |
| V10 | Asymmetry surface / multi-region profile | [ ] | [ ] | [ ] | [ ] | [ ] | |

## Combined Method

- [ ] Analyze individual variant performance
- [ ] Select components for combined method based on evidence
- [ ] Implement combined method
- [ ] Quick test combined method
- [ ] Full run combined method
- [ ] Compare with benchmark and individual variants
- [ ] Compare with Method 1 and Method 2 if available
- Notes: combined method must wait until individual results are available.

## Result Analysis Checklist

- [ ] ARI comparison
- [ ] Selected K comparison
- [ ] Runtime comparison
- [ ] Failure / NaN / zero-count comparison
- [ ] Within-group vs between-group distance separation
- [ ] Distance heatmaps
- [ ] Co-clustering heatmaps if applicable
- [ ] Final report generated

## Self-Checks

Add timestamped notes answering:

- What changed?
- What was tested?
- What passed?
- What failed?
- What assumptions were made?
- What should be checked next?

### 2026-06-10 Setup Preparation

- What changed? Created AR_Codex preparation folder structure and scaffold files.
- What was tested? Git repository/status were checked before setup; `source("scripts/chapter4/AR_Codex/run_all.R")` was tested with scaffold scripts only.
- What passed? Repository detection passed; working tree was clean before setup; setup branch was created; scaffold scripts sourced successfully.
- What failed? Nothing yet. R emitted locale startup warnings, but the scaffold source completed with exit code 0.
- What assumptions were made? The user-requested lowercase `scripts/chapter4/AR_Codex/` path is authoritative, even though existing project code uses uppercase `Script/`.
- What should be checked next? Inspect existing Method 3, simulator, true labels, evaluation metrics, K-selection, and Method 1/2 entry points.

## TODO / Open Questions

- Confirm whether lowercase `scripts/` should remain the permanent experimental location while sourcing reusable code from existing uppercase `Script/`.
- Inspect whether Method 3 benchmark has a safe source mode or executes long simulations when sourced.
- Identify available package dependencies before running benchmark or variants.

## New Ideas During Experimentation

Record idea, motivation, expected benefit, and whether to test now or later.
