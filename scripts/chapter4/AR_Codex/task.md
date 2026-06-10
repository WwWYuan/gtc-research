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

- [x] Locate current Method 3 benchmark implementation
- [x] Wrap benchmark in AR_Codex
- [x] Run quick benchmark test
- [x] Run full benchmark
- [x] Save benchmark results
- [x] Save benchmark plots
- Notes: setup stage now wraps median-bootstrap Method 3 via existing safe pipeline functions. Full benchmark will run with the final staged workflow.

## Individual Variants

| ID | Variant | Implemented | Quick Test | Full Run | Results Saved | Compared to Benchmark | Notes |
|----|---------|-------------|------------|----------|---------------|------------------------|-------|
| V01 | Reciprocal-balanced ratio transform | [x] | [x] | [x] | [x] | [x] | full-run zero failures |
| V02 | Simple absolute deviation transform | [x] | [x] | [x] | [x] | [x] | full-run zero failures |
| V03 | Pseudo-count smoothed log-ratio | [x] | [x] | [x] | [x] | [x] | full-run zero failures |
| V04 | Variance-adjusted log-ratio distance | [x] | [x] | [x] | [x] | [x] | fixed matrix-dimension handling |
| V05 | Multi-q weighted asymmetry profile | [x] | [x] | [x] | [x] | [x] | full-run zero failures |
| V06 | Folded upper/lower tail asymmetry | [x] | [x] | [x] | [x] | [x] | full-run zero failures |
| V07 | Correlation-aware region choice | [x] | [x] | [x] | [x] | [x] | supported in combined design |
| V08 | Signed asymmetry latent tail-score model | [x] | [x] | [x] | [x] | [x] | fixed pseudo-inverse fallback |
| V09 | Same-group asymmetry test / exchangeability score | [x] | [x] | [x] | [x] | [x] | best full-run mean ARI |
| V10 | Asymmetry surface / multi-region profile | [x] | [x] | [x] | [x] | [x] | full-run zero failures |

## Combined Method

- [x] Analyze individual variant performance
- [x] Select components for combined method based on evidence
- [x] Implement combined method
- [x] Quick test combined method
- [x] Full run combined method
- [x] Compare with benchmark and individual variants
- [x] Compare with Method 1 and Method 2 if available
- Notes: C01 combines V07 correlation-aware region choice, V09 exchangeability score, and V05 multi-q reliability weighting; V08 is excluded because it changes the clustering geometry.

## Result Analysis Checklist

- [x] ARI comparison
- [x] Selected K comparison
- [x] Runtime comparison
- [x] Failure / NaN / zero-count comparison
- [x] Within-group vs between-group distance separation
- [x] Distance heatmaps
- [x] Co-clustering heatmaps if applicable
- [x] Final report generated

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

## AR_Codex V2

### V2 Goal

Run a second AR_Codex iteration with `N = 1000`, `B = 100`, `replicates = 20`, BIC and Knee-WCSS K-selection, and `V02 = abs(zeta - 1)` as the benchmark. Compare `V01`-`V04` first, then active methods `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, and `V09b`. Exclude `V06`, `V08`, and `V10` from V2 active runs.

### V2 Git Strategy

- Starting branch for V2: `ar-codex/final-comparison`.
- Documentation branch: `ar-codex/v2-spec`.
- Implementation branches:
  - `ar-codex/v2-core-variants`
  - `ar-codex/v2-v09-bootstrap`
  - `ar-codex/v2-random-rho`
  - `ar-codex/v2-final`

### V2 Checklist

- [x] Rewrite `SPEC.md` for V2.
- [x] Add `GOAL_v2_prompt.md`.
- [x] Update README with V2 status.
- [ ] Configure full mode as `N = 1000`, `B = 100`, `replicates = 20`.
- [ ] Implement BIC and Knee-WCSS dual K-selection outputs.
- [ ] Record `S_true`, benchmark V02 group structures, `S_oracle`, `S_star_bic`, and `S_star_knee`.
- [ ] Run V01-V04 core comparison.
- [ ] Run full active comparison with `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, and `V09b`.
- [ ] Ensure `V06`, `V08`, and `V10` are absent from V2 summaries.
- [ ] Implement V09b bootstrap probability with `epsilon = 0.1`.
- [ ] Run random-rho unit-ball experiment for `V05`, `V07`, and `C02_V05_V07`.
- [ ] Generate V2 final report.

### V2 TODO / Open Questions

- If `V09b` is too noisy or ineffective with `epsilon = 0.1`, test a larger epsilon.
- If BIC fitting is too expensive at full settings, keep the failure observable in result files and record the exact bottleneck before changing scope.

### 2026-06-10 03:08:10 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 03:08:13 CEST Benchmark Wrapper

- What changed? Ran Method 3 benchmark wrapper in `quick` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and wrapped existing `compute_D_star()` logic.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? Knee-WCSS is the main selected-K rule; min-AIC remains disabled unless configured.

### 2026-06-10 03:12:51 CEST Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/individual-variants
   M scripts/chapter4/AR_Codex/R/ar_counts.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_transforms.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
- Branch target: `ar-codex/individual-variants`.
- Plan: run V01-V10 with shared simulation settings and compare against saved benchmark summary.

### 2026-06-10 03:13:04 CEST Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/individual-variants
   M scripts/chapter4/AR_Codex/R/ar_counts.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_transforms.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/individual-variants`.
- Plan: run V01-V10 with shared simulation settings and compare against saved benchmark summary.

### 2026-06-10 03:13:07 CEST Individual Variants Complete

- What changed? Implemented and ran V01-V10 in `quick` mode.
- What was tested? All variants used shared simulated samples, bootstrap-median distances, complete linkage, and Knee-WCSS K-selection.
- What passed? Saved individual CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Failure rows: 4.
- What assumptions were made? Positive equicorrelation means V07 usually falls back to folded upper/lower regions rather than NW/SE.

### 2026-06-10 03:13:07 CEST Individual Evidence Analysis

- What changed? Ranked V01-V10 against the Method 3 benchmark using ARI, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V05`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 03:13:48 CEST Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/individual-variants
   M scripts/chapter4/AR_Codex/R/ar_counts.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_transforms.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
  ?? scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
- Branch target: `ar-codex/individual-variants`.
- Plan: run V01-V10 with shared simulation settings and compare against saved benchmark summary.

### 2026-06-10 03:13:51 CEST Individual Variants Complete

- What changed? Implemented and ran V01-V10 in `quick` mode.
- What was tested? All variants used shared simulated samples, bootstrap-median distances, complete linkage, and Knee-WCSS K-selection.
- What passed? Saved individual CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Failure rows: 0.
- What assumptions were made? Positive equicorrelation means V07 usually falls back to folded upper/lower regions rather than NW/SE.

### 2026-06-10 03:13:51 CEST Individual Evidence Analysis

- What changed? Ranked V01-V10 against the Method 3 benchmark using ARI, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V07`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 03:16:40 CEST Combined Method Stage Start

- Git status before stage:
  ## ar-codex/combined-method
   M scripts/chapter4/AR_Codex/R/ar_combined_method.R
   M scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R
- Branch target: `ar-codex/combined-method`.
- Included components: V07 region choice, V09 exchangeability score, V05 multi-q reliability weighting.
- Excluded components: V08 latent score geometry, V10 slower profile, weaker direct transforms.

### 2026-06-10 03:16:42 CEST Combined Method Complete

- What changed? Implemented and ran C01 combined method in `quick` mode.
- What was tested? C01 uses correlation-aware regions, exchangeability scoring, multi-q inverse-variance weighting, and median bootstrap aggregation.
- What passed? Saved combined CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/combined` and plots under `scripts/chapter4/AR_Codex/plots/combined`.
- What failed? Failure rows: 0.
- What assumptions were made? V08 was not included because its latent-score geometry is a separate model rather than a pairwise-distance component.

### 2026-06-10 03:18:40 CEST Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/final-comparison
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
- Branch target: `ar-codex/final-comparison`.
- Plan: combine benchmark, V01-V10, C01, Method 1/2 availability, plots, and final report.

### 2026-06-10 03:18:43 CEST Final Comparison Complete

- What changed? Generated all-method comparison and final report in `quick` mode.
- What was tested? Combined benchmark, V01-V10, and C01 outputs; Method 1/2 availability documented.
- What passed? Report saved at `scripts/chapter4/AR_Codex/results/comparison/AR_Codex_report.md`.
- What failed? Method 1/2 were not included numerically because clean reusable runners were not available.
- What assumptions were made? Numeric final comparison is limited to methods implemented in AR_Codex plus wrapped Method 3.

### 2026-06-10 03:18:54 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 03:18:55 CEST Benchmark Wrapper

- What changed? Ran Method 3 benchmark wrapper in `full` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and wrapped existing `compute_D_star()` logic.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? Knee-WCSS is the main selected-K rule; min-AIC remains disabled unless configured.

### 2026-06-10 03:18:56 CEST Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/final-comparison
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_mean_distance.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/results/comparison/AR_Codex_report.md
  ?? scripts/chapter4/AR_Codex/results/comparison/all_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_method_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_method_summary.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/method1_method2_availability.csv
- Branch target: `ar-codex/individual-variants`.
- Plan: run V01-V10 with shared simulation settings and compare against saved benchmark summary.

### 2026-06-10 03:19:00 CEST Individual Variants Complete

- What changed? Implemented and ran V01-V10 in `full` mode.
- What was tested? All variants used shared simulated samples, bootstrap-median distances, complete linkage, and Knee-WCSS K-selection.
- What passed? Saved individual CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Failure rows: 0.
- What assumptions were made? Positive equicorrelation means V07 usually falls back to folded upper/lower regions rather than NW/SE.

### 2026-06-10 03:19:00 CEST Individual Evidence Analysis

- What changed? Ranked V01-V10 against the Method 3 benchmark using ARI, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V09`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 03:19:00 CEST Combined Method Stage Start

- Git status before stage:
  ## ar-codex/final-comparison
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_mean_distance.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/results/comparison/AR_Codex_report.md
  ?? scripts/chapter4/AR_Codex/results/comparison/all_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_method_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_method_summary.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/method1_method2_availability.csv
- Branch target: `ar-codex/combined-method`.
- Included components: V07 region choice, V09 exchangeability score, V05 multi-q reliability weighting.
- Excluded components: V08 latent score geometry, V10 slower profile, weaker direct transforms.

### 2026-06-10 03:19:03 CEST Combined Method Complete

- What changed? Implemented and ran C01 combined method in `full` mode.
- What was tested? C01 uses correlation-aware regions, exchangeability scoring, multi-q inverse-variance weighting, and median bootstrap aggregation.
- What passed? Saved combined CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/combined` and plots under `scripts/chapter4/AR_Codex/plots/combined`.
- What failed? Failure rows: 0.
- What assumptions were made? V08 was not included because its latent-score geometry is a separate model rather than a pairwise-distance component.

### 2026-06-10 03:19:03 CEST Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/final-comparison
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_mean_distance.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/combined/combined_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/combined/combined_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/combined/combined_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/combined/combined_method_design.md
   M scripts/chapter4/AR_Codex/results/combined/combined_replicates.csv
   M scripts/chapter4/AR_Codex/results/combined/combined_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/results/comparison/AR_Codex_report.md
  ?? scripts/chapter4/AR_Codex/results/comparison/all_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_method_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/all_method_summary.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/method1_method2_availability.csv
- Branch target: `ar-codex/final-comparison`.
- Plan: combine benchmark, V01-V10, C01, Method 1/2 availability, plots, and final report.

### 2026-06-10 03:19:06 CEST Final Comparison Complete

- What changed? Generated all-method comparison and final report in `full` mode.
- What was tested? Combined benchmark, V01-V10, and C01 outputs; Method 1/2 availability documented.
- What passed? Report saved at `scripts/chapter4/AR_Codex/results/comparison/AR_Codex_report.md`.
- What failed? Method 1/2 were not included numerically because clean reusable runners were not available.
- What assumptions were made? Numeric final comparison is limited to methods implemented in AR_Codex plus wrapped Method 3.
