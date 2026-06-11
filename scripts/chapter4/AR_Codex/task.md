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

### 2026-06-11 Bootstrap Uncertainty Experiment Start

- Git status before stage:
  `## codex/ar-codex-analysis-v2`
  ` M scripts/chapter4/AR_Codex/plots/analysis_v2/k_selection_ari_fixed_sigma_tier_a.png`
  `?? Script/chapter4/AR_exploration.rmd`
  `?? scripts/chapter4/AR_Codex/logs/Analysis 37c0fa10c7f38091bfd1f63f87541734.md`
  `?? scripts/chapter4/AR_Codex/results/analysis_v2/Analysis.md`
  `?? scripts/chapter4/For AI.zip`
  `?? scripts/chapter4/For AI/`
- What changed? Started a complementary AR_Codex bootstrap-uncertainty stage based on the completed V2 full version.
- What was tested? Not yet; implementation is pending.
- What passed? Documentation and repository status inspection passed.
- What failed? Nothing yet.
- What assumptions were made? New outputs will stay separate under `scripts/chapter4/AR_Codex/results/bootstrap_uncertainty/` and `scripts/chapter4/AR_Codex/plots/bootstrap_uncertainty/`; this stage will not run BIC or nu re-estimation.
- What should be checked next? Implement shared-bootstrap distance storage, run the requested smoke test, verify dimensions/finite summaries/seeds/bootstrap-specific clustering, then run production.

## AR_Codex V2

### V2 Goal

Run a staged AR_Codex V2 iteration with BIC and Knee-WCSS K-selection, and `V02 = abs(zeta - 1)` as the benchmark. Tier B target-size confirmation runs first with `N = 1000`, `B = 100`, `replicates = 5`; Tier A full target production runs second with `N = 1000`, `B = 100`, `replicates = 20`. Compare `V01`-`V04` first, then active methods `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, and `V09b`. Exclude `V06`, `V08`, and `V10` from V2 active runs. Store exact replicate data and selected structures for later degrees-of-freedom re-estimation and MAE computation.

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
- [x] Configure target-size settings around `N = 1000`, `B = 100`; current staged plan runs Tier B with `replicates = 5` before Tier A with `replicates = 20`.
- [x] Implement BIC and Knee-WCSS dual K-selection outputs.
- [x] Record `S_true`, benchmark V02 group structures, `S_oracle`, `S_star_bic`, and `S_star_knee`.
- [x] Run V01-V04 core comparison in quick validation.
- [x] Run active comparison with `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, and `V09b` in quick validation.
- [x] Ensure `V06`, `V08`, and `V10` are absent from V2 summaries.
- [x] Implement V09b bootstrap probability with `epsilon = 0.1`.
- [x] Run random-rho unit-ball experiment for `V05`, `V07`, and `C02_V05_V07` in quick validation.
- [x] Generate V2 final report in quick validation.
- [x] Implement resumable/cacheable Layer 1, BIC queue, and re-estimation queue architecture.
- [x] Run Tier B target-size confirmation with `N = 1000`, `B = 100`, `replicates = 5`.
- [x] Run Tier A full target production with `N = 1000`, `B = 100`, `replicates = 20`.
- [x] Run random-rho Tier A for `V05`, `V07`, and `C02_V05_V07` with BIC/nu incompletes explicitly recorded for hard optimizer cases.

### V2 TODO / Open Questions

- If `V09b` is too noisy or ineffective with `epsilon = 0.1`, test a larger epsilon.
- If BIC fitting is too expensive at target settings, keep the failure observable in result files and record the exact bottleneck before changing scope. The preferred design is a resumable/cacheable BIC queue, not tiny time caps.
- Quick mode skips BIC fitting by default because grouped-t BIC fitting is too slow for smoke tests; set `AR_CODEX_RUN_BIC=true` to force BIC in quick mode. Full mode runs BIC by default.
- BIC fitting in the random-rho quick smoke test stayed CPU-bound for more than 30 minutes after the fixed-Sigma stages completed, so V2 now bounds each `AIC_BIC()` call with `AR_CODEX_BIC_TIMEOUT_SEC` and records timed-out/failed BIC values as `NA`. Full mode defaults to a 30-second cap per BIC fit; override with `AR_CODEX_BIC_TIMEOUT_SEC` if a longer production run is desired.
- The first full-mode restart with the 30-second cap remained in the V02 benchmark stage after about 14 minutes, so the production run in this audit uses `AR_CODEX_BIC_TIMEOUT_SEC=5` to keep BIC attempted but bounded.
- A later audit found the active individual output files had been overwritten by quick-mode validation artifacts, so the remaining full individual/random-rho production stages use `AR_CODEX_BIC_TIMEOUT_SEC=1` to keep BIC attempted while making the full V2 run tractable in this environment.
- Current V2 design supersedes the tiny-cap workaround for future target-size runs: run Tier B (`n = 1000`, `B = 100`, `reps = 5`) first, then Tier A (`n = 1000`, `B = 100`, `reps = 20`). Do not add an `n = 200` tier unless explicitly requested later.
- Use a three-layer compute architecture: Layer 1 stores exact replicate data/seeds, distances, clustering objects, and candidate group structures; Layer 2 runs resumable BIC queue jobs over full `K_range`; Layer 3 re-estimates degrees of freedom from selected `S_star` structures using the same stored `U` and computes MAE.
- Do not plot before BIC and required re-estimation outputs are complete or explicitly marked incomplete.

### 2026-06-11 V2 Queue Architecture Smoke Test

- What changed? Added V2 Layer 1, BIC queue, and nu/MAE queue modules plus runnable stage scripts under `scripts/chapter4/AR_Codex/`.
- What was tested? Ran quick fixed-Sigma Layer 1 for V01-V04, created the BIC queue, ran one real warm-start BIC job with `fitgStudentcopula(scale = NULL)`, merged partial BIC results, created the nu queue, ran one nu job using the identical cached `U`/`S_vector`, and merged partial MAE outputs.
- What passed? Layer 1 wrote 8 method-replicate rows and 40 candidate structures; the BIC queue wrote 38 unique jobs and one successful cache row; BIC merge made missing jobs explicit; nu/MAE merge wrote row-level MAE and 9 variable-level error rows.
- What failed? No smoke-test code failure. Most quick BIC/nu jobs remain intentionally uncomputed because `AR_CODEX_MAX_JOBS=1` was used for the smoke test.
- What assumptions were made? Production BIC strategy remains `warm_joint_default`; limited optimizer output is diagnostic-only unless explicitly selected later.
- What should be checked next? Run Tier B fixed-Sigma Layer 1, then the required BIC optimizer diagnostic before running the full Tier B BIC queue.

### 2026-06-11 Tier B Fixed-Sigma Complete

- What changed? Ran Tier B fixed-Sigma through Layer 1, BIC diagnostic, BIC queue/merge, and selected-structure nu/MAE queue/merge.
- What was tested? Active methods `V01,V02,V03,V04,V05,V07,V09a,V09b` with `n = 1000`, `B = 100`, `reps = 5`, `K_range = 2:7`, complete linkage.
- What passed? Layer 1 wrote 40 method-replicate rows and 240 full-K candidate structures with exact `U` data for all 5 reps; BIC diagnostic wrote 36 successful rows and recommended `warm_joint_default`; production BIC wrote 180 unique successful cache jobs and 240 successful candidate contexts; BIC merge wrote `K_bic`, `S_star_bic`, and `ARI_bic` for all 40 method-replicates; Layer 3 wrote 80 successful selected-structure MAE rows and 720 variable-error rows.
- What failed? No Tier B compute failures.
- What assumptions were made? The successful BIC cache is reused for identical selected `U`/`S_vector` nu estimates, with `fit_source` recorded as `bic_cache`.
- What should be checked next? Run Tier A fixed-Sigma with the same three-layer architecture before starting random-rho.

### 2026-06-11 Tier A Fixed-Sigma Complete

- What changed? Ran Tier A fixed-Sigma through Layer 1, BIC queue/merge, and selected-structure nu/MAE queue/merge.
- What was tested? Active methods `V01,V02,V03,V04,V05,V07,V09a,V09b` with `n = 1000`, `B = 100`, `reps = 20`, `K_range = 2:7`, complete linkage.
- What passed? Layer 1 wrote 160 method-replicate rows and 960 full-K candidate structures with exact `U` data for all 20 reps; production BIC wrote 763 unique successful cache jobs and 960 successful candidate contexts; BIC merge wrote `K_bic`, `S_star_bic`, and `ARI_bic` for all 160 method-replicates; Layer 3 wrote 320 successful selected-structure MAE rows and 2,880 variable-error rows.
- What failed? No Tier A compute failures. An initial 8-worker BIC attempt was stopped because optimizer runtimes increased under contention; completed cache entries were preserved and the queue was resumed with 4 workers.
- What assumptions were made? The Tier B optimizer diagnostic recommendation `warm_joint_default` remains the Tier A production BIC strategy.
- What should be checked next? Run random-rho unit-ball for `V05`, `V07`, and `C02_V05_V07` using Layer 1, BIC queue, and nu/MAE queue.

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

### 2026-06-10 17:40:29 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 17:40:47 CEST V2 Benchmark Wrapper

- What changed? Ran V2 `V02` absolute-deviation benchmark in `quick` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds.

### 2026-06-10 17:40:47 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-core-variants
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/R/ar_combined_method.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_mean_distance.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
   M scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/plots/random_rho/
  ?? scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
  ?? scripts/chapter4/AR_Codex/results/random_rho/
  ?? scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 17:43:08 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 17:43:31 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 17:43:33 CEST V2 Benchmark Wrapper

- What changed? Ran V2 `V02` absolute-deviation benchmark in `quick` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds.

### 2026-06-10 17:43:33 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-core-variants
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/R/ar_combined_method.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_mean_distance.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
   M scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/plots/random_rho/
  ?? scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
  ?? scripts/chapter4/AR_Codex/results/random_rho/
  ?? scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 17:43:37 CEST V2 Individual Variants Complete

- What changed? Ran V2 core and active variants in `quick` mode.
- What was tested? Core methods: `V01, V02, V03, V04`.
- What was tested? Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.
- What passed? Saved V2 CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Active failure rows: 0.
- What assumptions were made? Inactive methods `V06, V08, V10` are excluded from V2 active summaries.

### 2026-06-10 17:43:37 CEST Individual Evidence Analysis

- What changed? Ranked V2 active variants against benchmark `V02` using ARI_knee, ARI_bic, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V09a`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 17:43:37 CEST V2 Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/v2-core-variants
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/R/ar_combined_method.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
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
   M scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
   M scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/plots/random_rho/
  ?? scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
  ?? scripts/chapter4/AR_Codex/results/random_rho/
  ?? scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R
- Branch target: `ar-codex/v2-final`.
- Plan: compare V2 active fixed-Sigma methods and mark V02 as benchmark.

### 2026-06-10 17:43:57 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 17:44:00 CEST V2 Benchmark Wrapper

- What changed? Ran V2 `V02` absolute-deviation benchmark in `quick` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds.

### 2026-06-10 17:44:00 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-core-variants
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/R/ar_combined_method.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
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
   M scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
   M scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/plots/random_rho/
  ?? scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
  ?? scripts/chapter4/AR_Codex/results/random_rho/
  ?? scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 17:44:04 CEST V2 Individual Variants Complete

- What changed? Ran V2 core and active variants in `quick` mode.
- What was tested? Core methods: `V01, V02, V03, V04`.
- What was tested? Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.
- What passed? Saved V2 CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Active failure rows: 0.
- What assumptions were made? Inactive methods `V06, V08, V10` are excluded from V2 active summaries.

### 2026-06-10 17:44:04 CEST Individual Evidence Analysis

- What changed? Ranked V2 active variants against benchmark `V02` using ARI_knee, ARI_bic, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V09a`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 17:44:04 CEST V2 Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/v2-core-variants
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/R/ar_combined_method.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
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
   M scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
   M scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/plots/random_rho/
  ?? scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
  ?? scripts/chapter4/AR_Codex/results/random_rho/
  ?? scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R
- Branch target: `ar-codex/v2-final`.
- Plan: compare V2 active fixed-Sigma methods and mark V02 as benchmark.

### 2026-06-10 17:44:06 CEST V2 Final Comparison Complete

- What changed? Generated V2 fixed-Sigma comparison and report in `quick` mode.
- What was tested? Active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`; benchmark `V02`.
- What passed? Report saved at `scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md`.
- What failed? Inactive method leakage count: 0.
- What assumptions were made? Numeric V2 fixed-Sigma comparison uses active AR_Codex methods only.

### 2026-06-10 17:44:06 CEST V2 Random-Rho Stage Start

- Git status before stage:
  ## ar-codex/v2-core-variants
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/R/ar_combined_method.R
   M scripts/chapter4/AR_Codex/R/ar_distances.R
   M scripts/chapter4/AR_Codex/R/ar_evaluation.R
   M scripts/chapter4/AR_Codex/R/ar_variants.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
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
   M scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R
   M scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/plots/random_rho/
  ?? scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
  ?? scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
  ?? scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
  ?? scripts/chapter4/AR_Codex/results/random_rho/
  ?? scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R
- Branch target: `ar-codex/v2-random-rho`.
- Plan: run random-rho methods `V05, V07, C02_V05_V07`.

### 2026-06-10 17:44:08 CEST V2 Random-Rho Complete

- What changed? Ran random-rho unit-ball experiment in `quick` mode.
- What was tested? Methods `V05, V07, C02_V05_V07`.
- What passed? Saved outputs under `scripts/chapter4/AR_Codex/results/random_rho` and plots under `scripts/chapter4/AR_Codex/plots/random_rho`.
- What failed? Failure rows: 0.
- What assumptions were made? Unit-ball Gram matrices are eigen-repaired to positive-definite correlation matrices before simulation.

### 2026-06-10 17:55:07 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 17:55:24 CEST V2 Benchmark Wrapper

- What changed? Ran V2 `V02` absolute-deviation benchmark in `quick` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds.

### 2026-06-10 17:55:24 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 17:58:38 CEST V2 Individual Variants Complete

- What changed? Ran V2 core and active variants in `quick` mode.
- What was tested? Core methods: `V01, V02, V03, V04`.
- What was tested? Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.
- What passed? Saved V2 CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Active failure rows: 0.
- What assumptions were made? Inactive methods `V06, V08, V10` are excluded from V2 active summaries.

### 2026-06-10 17:58:38 CEST Individual Evidence Analysis

- What changed? Ranked V2 active variants against benchmark `V02` using ARI_knee, ARI_bic, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V04`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 17:58:38 CEST V2 Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-final`.
- Plan: compare V2 active fixed-Sigma methods and mark V02 as benchmark.

### 2026-06-10 17:58:40 CEST V2 Final Comparison Complete

- What changed? Generated V2 fixed-Sigma comparison and report in `quick` mode.
- What was tested? Active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`; benchmark `V02`.
- What passed? Report saved at `scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md`.
- What failed? Inactive method leakage count: 0.
- What assumptions were made? Numeric V2 fixed-Sigma comparison uses active AR_Codex methods only.

### 2026-06-10 17:58:40 CEST V2 Random-Rho Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-random-rho`.
- Plan: run random-rho methods `V05, V07, C02_V05_V07`.

### 2026-06-10 18:29:25 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 18:29:43 CEST V2 Benchmark Wrapper

- What changed? Ran V2 `V02` absolute-deviation benchmark in `quick` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds.

### 2026-06-10 18:29:43 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 18:32:54 CEST V2 Individual Variants Complete

- What changed? Ran V2 core and active variants in `quick` mode.
- What was tested? Core methods: `V01, V02, V03, V04`.
- What was tested? Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.
- What passed? Saved V2 CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Active failure rows: 0.
- What assumptions were made? Inactive methods `V06, V08, V10` are excluded from V2 active summaries.

### 2026-06-10 18:32:54 CEST Individual Evidence Analysis

- What changed? Ranked V2 active variants against benchmark `V02` using ARI_knee, ARI_bic, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V04`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 18:32:54 CEST V2 Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-final`.
- Plan: compare V2 active fixed-Sigma methods and mark V02 as benchmark.

### 2026-06-10 18:32:57 CEST V2 Final Comparison Complete

- What changed? Generated V2 fixed-Sigma comparison and report in `quick` mode.
- What was tested? Active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`; benchmark `V02`.
- What passed? Report saved at `scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md`.
- What failed? Inactive method leakage count: 0.
- What assumptions were made? Numeric V2 fixed-Sigma comparison uses active AR_Codex methods only.

### 2026-06-10 18:32:57 CEST V2 Random-Rho Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-random-rho`.
- Plan: run random-rho methods `V05, V07, C02_V05_V07`.

### 2026-06-10 18:34:11 CEST V2 Random-Rho Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-random-rho`.
- Plan: run random-rho methods `V05, V07, C02_V05_V07`.

### 2026-06-10 18:35:13 CEST V2 Random-Rho Complete

- What changed? Ran random-rho unit-ball experiment in `quick` mode.
- What was tested? Methods `V05, V07, C02_V05_V07`.
- What passed? Saved outputs under `scripts/chapter4/AR_Codex/results/random_rho` and plots under `scripts/chapter4/AR_Codex/plots/random_rho`.
- What failed? Failure rows: 0.
- What assumptions were made? Unit-ball Gram matrices are eigen-repaired to positive-definite correlation matrices before simulation.

### 2026-06-10 18:35:24 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 18:35:43 CEST V2 Benchmark Wrapper

- What changed? Ran V2 `V02` absolute-deviation benchmark in `quick` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds.

### 2026-06-10 18:35:43 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/results/random_rho/AR_Codex_V2_random_rho_report.md
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_replicates.csv
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 18:39:24 CEST V2 Individual Variants Complete

- What changed? Ran V2 core and active variants in `quick` mode.
- What was tested? Core methods: `V01, V02, V03, V04`.
- What was tested? Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.
- What passed? Saved V2 CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Active failure rows: 0.
- What assumptions were made? Inactive methods `V06, V08, V10` are excluded from V2 active summaries.

### 2026-06-10 18:39:24 CEST Individual Evidence Analysis

- What changed? Ranked V2 active variants against benchmark `V02` using ARI_knee, ARI_bic, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V09a`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 18:39:24 CEST V2 Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/results/random_rho/AR_Codex_V2_random_rho_report.md
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_replicates.csv
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-final`.
- Plan: compare V2 active fixed-Sigma methods and mark V02 as benchmark.

### 2026-06-10 18:39:26 CEST V2 Final Comparison Complete

- What changed? Generated V2 fixed-Sigma comparison and report in `quick` mode.
- What was tested? Active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`; benchmark `V02`.
- What passed? Report saved at `scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md`.
- What failed? Inactive method leakage count: 0.
- What assumptions were made? Numeric V2 fixed-Sigma comparison uses active AR_Codex methods only.

### 2026-06-10 18:39:26 CEST V2 Random-Rho Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/R/ar_clustering.R
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/results/random_rho/AR_Codex_V2_random_rho_report.md
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_replicates.csv
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-random-rho`.
- Plan: run random-rho methods `V05, V07, C02_V05_V07`.

### 2026-06-10 18:43:44 CEST V2 Random-Rho Complete

- What changed? Ran random-rho unit-ball experiment in `quick` mode.
- What was tested? Methods `V05, V07, C02_V05_V07`.
- What passed? Saved outputs under `scripts/chapter4/AR_Codex/results/random_rho` and plots under `scripts/chapter4/AR_Codex/plots/random_rho`.
- What failed? Failure rows: 0.
- What assumptions were made? Unit-ball Gram matrices are eigen-repaired to positive-definite correlation matrices before simulation.

### 2026-06-10 18:44:21 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 18:51:34 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 19:06:06 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 19:16:51 CEST V2 Benchmark Wrapper

- What changed? Ran V2 `V02` absolute-deviation benchmark in `full` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds.

### 2026-06-10 19:16:51 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_mean_distance.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 22:21:36 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_coclustering_bic.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_mean_distance.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 22:23:56 CEST V2 Individual Variants Complete

- What changed? Ran V2 core and active variants in `quick` mode.
- What was tested? Core methods: `V01, V02, V03, V04`.
- What was tested? Active-only methods after core reuse: `V05, V07, V09a, V09b`.
- What was tested? Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.
- What passed? Saved V2 CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Active failure rows: 0.
- What assumptions were made? Inactive methods `V06, V08, V10` are excluded from V2 active summaries.

### 2026-06-10 22:24:42 CEST Setup Inventory

- What changed? Wrote `logs/codebase_inventory.txt` with Method 3, simulation, label, metric, K-selection, and Method 1/2 inventory.
- What was tested? Script completed from project root.
- What passed? Inventory file generated under AR_Codex logs.
- What failed? No reusable Method 1 runner found; Method 2 exists mainly as exploratory Rmd/script outputs.
- What assumptions were made? Median-bootstrap Method 3 with D1/complete linkage is the benchmark wrapper target.

### 2026-06-10 22:35:28 CEST V2 Benchmark Wrapper

- What changed? Ran V2 `V02` absolute-deviation benchmark in `full` mode.
- What was tested? Benchmark generated data through existing `sim_grouped_t_copula()` and used the AR_Codex V02 distance wrapper.
- What passed? Saved benchmark CSV/RDS/plots under `scripts/chapter4/AR_Codex/results/benchmark` and `scripts/chapter4/AR_Codex/plots/benchmark`.
- What failed? No benchmark wrapper failures recorded in the summary unless `failure` rows are present.
- What assumptions were made? V2 records both BIC and Knee-WCSS group structures when BIC fitting succeeds.

### 2026-06-10 22:35:28 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 23:08:39 CEST V2 Individual Variants Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-core-variants`.
- Plan: run core methods `V01, V02, V03, V04` first, then active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-10 23:32:42 CEST V2 Individual Variants Complete

- What changed? Ran V2 core and active variants in `full` mode.
- What was tested? Core methods: `V01, V02, V03, V04`.
- What was tested? Active-only methods after core reuse: `V05, V07, V09a, V09b`.
- What was tested? Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.
- What passed? Saved V2 CSV/RDS outputs under `scripts/chapter4/AR_Codex/results/individual_variants` and plots under `scripts/chapter4/AR_Codex/plots/individual_variants`.
- What failed? Active failure rows: 0.
- What assumptions were made? Inactive methods `V06, V08, V10` are excluded from V2 active summaries.

### 2026-06-10 23:33:13 CEST Individual Evidence Analysis

- What changed? Ranked V2 active variants against benchmark `V02` using ARI_knee, ARI_bic, oracle ARI, distance separation, and failure rate.
- What was tested? Read benchmark and individual summary CSVs and wrote evidence CSV/Markdown.
- What passed? Evidence outputs saved to `scripts/chapter4/AR_Codex/results/individual_variants`.
- What failed? No analysis failure; top evidence variant is `V09b`.
- What assumptions were made? Combined-method design will favor positive delta ARI first, then oracle ARI and separation.

### 2026-06-10 23:33:13 CEST V2 Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-final`.
- Plan: compare V2 active fixed-Sigma methods and mark V02 as benchmark.

### 2026-06-10 23:33:16 CEST V2 Final Comparison Complete

- What changed? Generated V2 fixed-Sigma comparison and report in `full` mode.
- What was tested? Active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`; benchmark `V02`.
- What passed? Report saved at `scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md`.
- What failed? Inactive method leakage count: 0.
- What assumptions were made? Numeric V2 fixed-Sigma comparison uses active AR_Codex methods only.

### 2026-06-10 23:33:52 CEST V2 Random-Rho Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-random-rho`.
- Plan: run random-rho methods `V05, V07, C02_V05_V07`.

### 2026-06-10 23:48:42 CEST V2 Random-Rho Complete

- What changed? Ran random-rho unit-ball experiment in `full` mode.
- What was tested? Methods `V05, V07, C02_V05_V07`.
- What passed? Saved outputs under `scripts/chapter4/AR_Codex/results/random_rho` and plots under `scripts/chapter4/AR_Codex/plots/random_rho`.
- What failed? Failure rows: 0.
- What assumptions were made? Unit-ball Gram matrices are eigen-repaired to positive-definite correlation matrices before simulation.

### 2026-06-10 23:50:11 CEST V2 Final Comparison Stage Start

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/logs/codebase_inventory.txt
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/benchmark/benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_replicates.csv
   M scripts/chapter4/AR_Codex/results/comparison/v2_benchmark_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_evidence_analysis.md
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/individual_variant_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_active_only_variants_summary.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_replicates.csv
   M scripts/chapter4/AR_Codex/results/individual_variants/v2_core_variants_summary.csv
   M scripts/chapter4/AR_Codex/results/random_rho/AR_Codex_V2_random_rho_report.md
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_coclustering_long.csv
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_distance_separation.csv
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_mean_distances_long.csv
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_replicates.csv
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_sigma_diagnostics.csv
   M scripts/chapter4/AR_Codex/results/random_rho/random_rho_summary.csv
   M scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R
   M scripts/chapter4/AR_Codex/scripts/06_run_random_rho_experiment.R
   M scripts/chapter4/AR_Codex/task.md
- Branch target: `ar-codex/v2-final`.
- Plan: compare V2 active fixed-Sigma methods and mark V02 as benchmark.

### 2026-06-10 23:50:13 CEST V2 Final Comparison Complete

- What changed? Generated V2 fixed-Sigma comparison and report in `full` mode.
- What was tested? Active methods `V01, V02, V03, V04, V05, V07, V09a, V09b`; benchmark `V02`.
- What passed? Report saved at `scripts/chapter4/AR_Codex/results/comparison/AR_Codex_V2_report.md`.
- What failed? Inactive method leakage count: 0.
- What assumptions were made? Numeric V2 fixed-Sigma comparison uses active AR_Codex methods only.

### 2026-06-11 01:17:39 CEST V2 Layer 1 Fixed-Sigma Start Tier quick

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/GOAL_v2_prompt.md
   M scripts/chapter4/AR_Codex/README.md
   M scripts/chapter4/AR_Codex/SPEC.md
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/R/ar_bic_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_nu_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_v2_layer1.R
  ?? scripts/chapter4/AR_Codex/scripts/10_layer1_fixed_sigma.R
  ?? scripts/chapter4/AR_Codex/scripts/11_layer1_random_rho.R
  ?? scripts/chapter4/AR_Codex/scripts/20_bic_diagnostic.R
  ?? scripts/chapter4/AR_Codex/scripts/21_bic_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/v2_load.R
- Experiment: `fixed_sigma_tier_quick`.
- Settings: n = 80, B = 4, reps = 2, K_range = `2,3,4,5,6`.
- Methods: `V01, V02, V03, V04`.

### 2026-06-11 01:17:39 CEST V2 Layer 1 Fixed-Sigma Complete Tier quick

- What changed? Stored exact fixed-Sigma U data, AR distances, hclust state, WCSS/Knee outputs, S_oracle, S_star_knee, and full K_range candidate structures for `fixed_sigma_tier_quick`.
- What was tested? Methods `V01, V02, V03, V04` with n = 80, B = 4, reps = 2.
- What passed? Layer 1 artifacts saved under `scripts/chapter4/AR_Codex/results/layer1/fixed_sigma_tier_quick`.
- What failed? Failure rows: 0.
- What assumptions were made? BIC remains decoupled and is not computed in Layer 1.

### 2026-06-11 01:17:50 CEST V2 BIC Queue Created fixed_sigma_tier_quick

- What changed? Created BIC candidate map and unique job queue under `scripts/chapter4/AR_Codex/results/bic_queue/fixed_sigma_tier_quick`.
- What was tested? Candidate rows: 40; unique `(experiment, rep, S_vector)` jobs: 38.
- What passed? Queue creation completed without screening K values.
- What failed? No queue creation failure.
- What assumptions were made? Duplicate structures across methods/K are cached through the shared `cache_key`.

### 2026-06-11 01:18:07 CEST V2 BIC Queue Merged fixed_sigma_tier_quick

- What changed? Merged BIC cache/shards and wrote selected BIC structures for `fixed_sigma_tier_quick`.
- What was tested? Candidate BIC rows: 40; selected rows: 8.
- What passed? Outputs saved under `scripts/chapter4/AR_Codex/results/bic_queue/fixed_sigma_tier_quick` and Layer 1 `layer1_replicates_with_bic.csv` was updated.
- What failed? Rows without successful BIC selection: 7.
- What assumptions were made? BIC production strategy is `warm_joint_default` with `fitgStudentcopula(scale = NULL)`.

### 2026-06-11 01:18:14 CEST V2 Nu Queue Created fixed_sigma_tier_quick

- What changed? Created selected-structure nu/MAE queue under `scripts/chapter4/AR_Codex/results/nu_queue/fixed_sigma_tier_quick`.
- What was tested? Selection-map rows: 9; unique `(experiment, rep, S_vector)` jobs: 9.
- What passed? Queue creation included available `S_star_knee` and `S_star_bic` structures.
- What failed? No queue creation failure.
- What assumptions were made? Missing BIC selections are skipped until BIC merge provides `S_star_bic`.

### 2026-06-11 01:18:26 CEST V2 Nu Queue Merged fixed_sigma_tier_quick

- What changed? Merged selected-structure nu_hat and MAE outputs for `fixed_sigma_tier_quick`.
- What was tested? MAE rows: 9; variable-error rows: 9.
- What passed? Outputs saved under `scripts/chapter4/AR_Codex/results/nu_queue/fixed_sigma_tier_quick`.
- What failed? Rows without successful nu estimates: 8.
- What assumptions were made? When available, Layer 3 may reuse successful BIC cache fits for the identical stored U and S_vector; this is recorded in `fit_source`.

### 2026-06-11 01:18:54 CEST V2 Layer 1 Fixed-Sigma Start Tier B

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/GOAL_v2_prompt.md
   M scripts/chapter4/AR_Codex/README.md
   M scripts/chapter4/AR_Codex/SPEC.md
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/R/ar_bic_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_nu_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_v2_layer1.R
  ?? scripts/chapter4/AR_Codex/results/bic_queue/
  ?? scripts/chapter4/AR_Codex/results/layer1/
  ?? scripts/chapter4/AR_Codex/results/nu_queue/
  ?? scripts/chapter4/AR_Codex/scripts/10_layer1_fixed_sigma.R
  ?? scripts/chapter4/AR_Codex/scripts/11_layer1_random_rho.R
  ?? scripts/chapter4/AR_Codex/scripts/20_bic_diagnostic.R
  ?? scripts/chapter4/AR_Codex/scripts/21_bic_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/v2_load.R
- Experiment: `fixed_sigma_tier_b`.
- Settings: n = 1000, B = 100, reps = 5, K_range = `2,3,4,5,6,7`.
- Methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-11 01:19:54 CEST V2 Layer 1 Fixed-Sigma Complete Tier B

- What changed? Stored exact fixed-Sigma U data, AR distances, hclust state, WCSS/Knee outputs, S_oracle, S_star_knee, and full K_range candidate structures for `fixed_sigma_tier_b`.
- What was tested? Methods `V01, V02, V03, V04, V05, V07, V09a, V09b` with n = 1000, B = 100, reps = 5.
- What passed? Layer 1 artifacts saved under `scripts/chapter4/AR_Codex/results/layer1/fixed_sigma_tier_b`.
- What failed? Failure rows: 0.
- What assumptions were made? BIC remains decoupled and is not computed in Layer 1.

### 2026-06-11 01:20:07 CEST V2 BIC Diagnostic Start fixed_sigma_tier_b

- Git status before diagnostic:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/GOAL_v2_prompt.md
   M scripts/chapter4/AR_Codex/README.md
   M scripts/chapter4/AR_Codex/SPEC.md
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/R/ar_bic_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_nu_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_v2_layer1.R
  ?? scripts/chapter4/AR_Codex/results/bic_queue/
  ?? scripts/chapter4/AR_Codex/results/layer1/
  ?? scripts/chapter4/AR_Codex/results/nu_queue/
  ?? scripts/chapter4/AR_Codex/scripts/10_layer1_fixed_sigma.R
  ?? scripts/chapter4/AR_Codex/scripts/11_layer1_random_rho.R
  ?? scripts/chapter4/AR_Codex/scripts/20_bic_diagnostic.R
  ?? scripts/chapter4/AR_Codex/scripts/21_bic_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/v2_load.R
- Diagnostic strategies: current joint-MLE, groupwise warm-start joint-MLE, and warm-start limited-optimizer joint-MLE.
- Timeout floor: `300` seconds.

### 2026-06-11 01:33:04 CEST V2 BIC Diagnostic Complete fixed_sigma_tier_b

- What changed? Wrote optimizer diagnostic rows to `scripts/chapter4/AR_Codex/results/bic_queue/fixed_sigma_tier_b/bic_optimizer_diagnostic.csv`.
- What was tested? Compared default joint-MLE, warm-start joint-MLE, and warm-start limited optimizer on full candidate K values for the configured diagnostic methods.
- What passed? New diagnostic rows processed: 36.
- What failed? Check `status` and `error` columns in the diagnostic CSV for fit-level failures.
- What assumptions were made? Production BIC strategy remains `warm_joint_default`; limited optimizer remains diagnostic-only unless explicitly chosen later.

### 2026-06-11 01:33:35 CEST V2 BIC Diagnostic Start fixed_sigma_tier_b

- Git status before diagnostic:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/GOAL_v2_prompt.md
   M scripts/chapter4/AR_Codex/README.md
   M scripts/chapter4/AR_Codex/SPEC.md
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/R/ar_bic_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_nu_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_v2_layer1.R
  ?? scripts/chapter4/AR_Codex/results/bic_queue/
  ?? scripts/chapter4/AR_Codex/results/layer1/
  ?? scripts/chapter4/AR_Codex/results/nu_queue/
  ?? scripts/chapter4/AR_Codex/scripts/10_layer1_fixed_sigma.R
  ?? scripts/chapter4/AR_Codex/scripts/11_layer1_random_rho.R
  ?? scripts/chapter4/AR_Codex/scripts/20_bic_diagnostic.R
  ?? scripts/chapter4/AR_Codex/scripts/21_bic_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/v2_load.R
- Diagnostic strategies: current joint-MLE, groupwise warm-start joint-MLE, and warm-start limited-optimizer joint-MLE.
- Timeout floor: `300` seconds.

### 2026-06-11 01:33:35 CEST V2 BIC Diagnostic Complete fixed_sigma_tier_b

- What changed? Wrote optimizer diagnostic rows to `scripts/chapter4/AR_Codex/results/bic_queue/fixed_sigma_tier_b/bic_optimizer_diagnostic.csv`.
- What was tested? Compared default joint-MLE, warm-start joint-MLE, and warm-start limited optimizer on full candidate K values for the configured diagnostic methods.
- What passed? New diagnostic rows processed: 0.
- What failed? Check `status` and `error` columns in the diagnostic CSV for fit-level failures.
- What assumptions were made? Production BIC strategy recommendation is `warm_joint_default`; limited optimizer remains diagnostic-only unless explicitly chosen later.

### 2026-06-11 01:33:42 CEST V2 BIC Queue Created fixed_sigma_tier_b

- What changed? Created BIC candidate map and unique job queue under `scripts/chapter4/AR_Codex/results/bic_queue/fixed_sigma_tier_b`.
- What was tested? Candidate rows: 240; unique `(experiment, rep, S_vector)` jobs: 180.
- What passed? Queue creation completed without screening K values.
- What failed? No queue creation failure.
- What assumptions were made? Duplicate structures across methods/K are cached through the shared `cache_key`.

### 2026-06-11 01:56:59 CEST V2 BIC Queue Merged fixed_sigma_tier_b

- What changed? Merged BIC cache/shards and wrote selected BIC structures for `fixed_sigma_tier_b`.
- What was tested? Candidate BIC rows: 240; selected rows: 40.
- What passed? Outputs saved under `scripts/chapter4/AR_Codex/results/bic_queue/fixed_sigma_tier_b` and Layer 1 `layer1_replicates_with_bic.csv` was updated.
- What failed? Rows without successful BIC selection: 0.
- What assumptions were made? BIC production strategy is `warm_joint_default` with `fitgStudentcopula(scale = NULL)`.

### 2026-06-11 01:57:16 CEST V2 Nu Queue Created fixed_sigma_tier_b

- What changed? Created selected-structure nu/MAE queue under `scripts/chapter4/AR_Codex/results/nu_queue/fixed_sigma_tier_b`.
- What was tested? Selection-map rows: 80; unique `(experiment, rep, S_vector)` jobs: 62.
- What passed? Queue creation included available `S_star_knee` and `S_star_bic` structures.
- What failed? No queue creation failure.
- What assumptions were made? Missing BIC selections are skipped until BIC merge provides `S_star_bic`.

### 2026-06-11 01:57:30 CEST V2 Nu Queue Merged fixed_sigma_tier_b

- What changed? Merged selected-structure nu_hat and MAE outputs for `fixed_sigma_tier_b`.
- What was tested? MAE rows: 80; variable-error rows: 720.
- What passed? Outputs saved under `scripts/chapter4/AR_Codex/results/nu_queue/fixed_sigma_tier_b`.
- What failed? Rows without successful nu estimates: 0.
- What assumptions were made? When available, Layer 3 may reuse successful BIC cache fits for the identical stored U and S_vector; this is recorded in `fit_source`.

### 2026-06-11 01:57:54 CEST V2 Layer 1 Fixed-Sigma Start Tier A

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/GOAL_v2_prompt.md
   M scripts/chapter4/AR_Codex/README.md
   M scripts/chapter4/AR_Codex/SPEC.md
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/R/ar_bic_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_nu_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_v2_layer1.R
  ?? scripts/chapter4/AR_Codex/results/bic_queue/
  ?? scripts/chapter4/AR_Codex/results/layer1/
  ?? scripts/chapter4/AR_Codex/results/nu_queue/
  ?? scripts/chapter4/AR_Codex/scripts/10_layer1_fixed_sigma.R
  ?? scripts/chapter4/AR_Codex/scripts/11_layer1_random_rho.R
  ?? scripts/chapter4/AR_Codex/scripts/20_bic_diagnostic.R
  ?? scripts/chapter4/AR_Codex/scripts/21_bic_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/v2_load.R
- Experiment: `fixed_sigma_tier_a`.
- Settings: n = 1000, B = 100, reps = 20, K_range = `2,3,4,5,6,7`.
- Methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`.

### 2026-06-11 02:01:45 CEST V2 Layer 1 Fixed-Sigma Complete Tier A

- What changed? Stored exact fixed-Sigma U data, AR distances, hclust state, WCSS/Knee outputs, S_oracle, S_star_knee, and full K_range candidate structures for `fixed_sigma_tier_a`.
- What was tested? Methods `V01, V02, V03, V04, V05, V07, V09a, V09b` with n = 1000, B = 100, reps = 20.
- What passed? Layer 1 artifacts saved under `scripts/chapter4/AR_Codex/results/layer1/fixed_sigma_tier_a`.
- What failed? Failure rows: 0.
- What assumptions were made? BIC remains decoupled and is not computed in Layer 1.

### 2026-06-11 02:01:52 CEST V2 BIC Queue Created fixed_sigma_tier_a

- What changed? Created BIC candidate map and unique job queue under `scripts/chapter4/AR_Codex/results/bic_queue/fixed_sigma_tier_a`.
- What was tested? Candidate rows: 960; unique `(experiment, rep, S_vector)` jobs: 763.
- What passed? Queue creation completed without screening K values.
- What failed? No queue creation failure.
- What assumptions were made? Duplicate structures across methods/K are cached through the shared `cache_key`.

### 2026-06-11 03:38:33 CEST V2 BIC Queue Merged fixed_sigma_tier_a

- What changed? Merged BIC cache/shards and wrote selected BIC structures for `fixed_sigma_tier_a`.
- What was tested? Candidate BIC rows: 960; selected rows: 160.
- What passed? Outputs saved under `scripts/chapter4/AR_Codex/results/bic_queue/fixed_sigma_tier_a` and Layer 1 `layer1_replicates_with_bic.csv` was updated.
- What failed? Rows without successful BIC selection: 0.
- What assumptions were made? BIC production strategy is `warm_joint_default` with `fitgStudentcopula(scale = NULL)`.

### 2026-06-11 03:38:51 CEST V2 Nu Queue Created fixed_sigma_tier_a

- What changed? Created selected-structure nu/MAE queue under `scripts/chapter4/AR_Codex/results/nu_queue/fixed_sigma_tier_a`.
- What was tested? Selection-map rows: 320; unique `(experiment, rep, S_vector)` jobs: 250.
- What passed? Queue creation included available `S_star_knee` and `S_star_bic` structures.
- What failed? No queue creation failure.
- What assumptions were made? Missing BIC selections are skipped until BIC merge provides `S_star_bic`.

### 2026-06-11 03:39:03 CEST V2 Nu Queue Merged fixed_sigma_tier_a

- What changed? Merged selected-structure nu_hat and MAE outputs for `fixed_sigma_tier_a`.
- What was tested? MAE rows: 320; variable-error rows: 2880.
- What passed? Outputs saved under `scripts/chapter4/AR_Codex/results/nu_queue/fixed_sigma_tier_a`.
- What failed? Rows without successful nu estimates: 0.
- What assumptions were made? When available, Layer 3 may reuse successful BIC cache fits for the identical stored U and S_vector; this is recorded in `fit_source`.

### 2026-06-11 03:40:40 CEST V2 Layer 1 Random-Rho Start Tier A

- Git status before stage:
  ## ar-codex/v2-final
   M scripts/chapter4/AR_Codex/GOAL_v2_prompt.md
   M scripts/chapter4/AR_Codex/README.md
   M scripts/chapter4/AR_Codex/SPEC.md
   M scripts/chapter4/AR_Codex/config/experiment_config.R
   M scripts/chapter4/AR_Codex/run_all.R
   M scripts/chapter4/AR_Codex/task.md
  ?? scripts/chapter4/AR_Codex/R/ar_bic_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_nu_queue.R
  ?? scripts/chapter4/AR_Codex/R/ar_v2_layer1.R
  ?? scripts/chapter4/AR_Codex/results/bic_queue/
  ?? scripts/chapter4/AR_Codex/results/layer1/
  ?? scripts/chapter4/AR_Codex/results/nu_queue/
  ?? scripts/chapter4/AR_Codex/scripts/10_layer1_fixed_sigma.R
  ?? scripts/chapter4/AR_Codex/scripts/11_layer1_random_rho.R
  ?? scripts/chapter4/AR_Codex/scripts/20_bic_diagnostic.R
  ?? scripts/chapter4/AR_Codex/scripts/21_bic_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R
  ?? scripts/chapter4/AR_Codex/scripts/v2_load.R
- Experiment: `random_rho_tier_a`.
- Settings: n = 1000, B = 100, reps = 20, K_range = `2,3,4,5,6,7`.
- Methods: `V05, V07, C02_V05_V07`.

### 2026-06-11 03:47:50 CEST V2 Layer 1 Random-Rho Complete Tier A

- What changed? Stored random-rho Sigma diagnostics, exact U data, AR distances, hclust state, WCSS/Knee outputs, S_oracle, S_star_knee, and full K_range candidate structures for `random_rho_tier_a`.
- What was tested? Methods `V05, V07, C02_V05_V07` with n = 1000, B = 100, reps = 20.
- What passed? Layer 1 artifacts saved under `scripts/chapter4/AR_Codex/results/layer1/random_rho_tier_a`.
- What failed? Failure rows: 0.
- What assumptions were made? Random-rho BIC and nu/MAE remain in separate queues.

### 2026-06-11 03:48:02 CEST V2 BIC Queue Created random_rho_tier_a

- What changed? Created BIC candidate map and unique job queue under `scripts/chapter4/AR_Codex/results/bic_queue/random_rho_tier_a`.
- What was tested? Candidate rows: 360; unique `(experiment, rep, S_vector)` jobs: 360.
- What passed? Queue creation completed without screening K values.
- What failed? No queue creation failure.
- What assumptions were made? Duplicate structures across methods/K are cached through the shared `cache_key`.

### 2026-06-11 05:26:48 CEST V2 BIC Queue Merged random_rho_tier_a

- What changed? Merged BIC cache/shards and wrote selected BIC structures for `random_rho_tier_a`.
- What was tested? Candidate BIC rows: 360; selected rows: 60.
- What passed? Outputs saved under `scripts/chapter4/AR_Codex/results/bic_queue/random_rho_tier_a` and Layer 1 `layer1_replicates_with_bic.csv` was updated.
- What failed? Rows without successful BIC selection: 18.
- What assumptions were made? BIC production strategy is `warm_joint_default` with `fitgStudentcopula(scale = NULL)`.

### 2026-06-11 05:27:43 CEST V2 Nu Queue Created random_rho_tier_a

- What changed? Created selected-structure nu/MAE queue under `scripts/chapter4/AR_Codex/results/nu_queue/random_rho_tier_a`.
- What was tested? Selection-map rows: 102; unique `(experiment, rep, S_vector)` jobs: 95.
- What passed? Queue creation included available `S_star_knee` and `S_star_bic` structures.
- What failed? No queue creation failure.
- What assumptions were made? Missing BIC selections are skipped until BIC merge provides `S_star_bic`.

### 2026-06-11 05:27:59 CEST V2 Nu Queue Merged random_rho_tier_a

- What changed? Merged selected-structure nu_hat and MAE outputs for `random_rho_tier_a`.
- What was tested? MAE rows: 102; variable-error rows: 756.
- What passed? Outputs saved under `scripts/chapter4/AR_Codex/results/nu_queue/random_rho_tier_a`.
- What failed? Rows without successful nu estimates: 18.
- What assumptions were made? When available, Layer 3 may reuse successful BIC cache fits for the identical stored U and S_vector; this is recorded in `fit_source`.

### 2026-06-11 05:28:23 CEST Random-Rho Tier A Explicit Incomplete Audit

- What changed? Completed the random-rho three-layer pass for `V05`, `V07`, and `C02_V05_V07`, with hard default joint-MLE BIC cases explicitly marked incomplete rather than changing the random-rho generator, using limited optimizer settings as production, or lowering the BIC timeout.
- What was tested? `random_rho_tier_a` with `n = 1000`, `B = 100`, `reps = 20`, `K_range = 2:7`, and `AR_CODEX_BIC_TIMEOUT_SEC = 900` for retry passes after initial 300-second timeouts.
- What passed? Layer 1 wrote 60 method-replicate rows, 360 candidate structures, and 20 Sigma diagnostics. BIC cache manifest has 360 rows: 252 `success`, 9 observed `failed` timeout rows, and 99 explicit `incomplete` rows. BIC merge wrote 42 successful `S_star_bic` selections and 18 `missing_or_failed` selections. Layer 3 wrote 102 MAE rows: 42 successful `S_star_bic`, 42 successful `S_star_knee`, and 18 incomplete `S_star_knee`; variable-level MAE rows: 756.
- What failed? Random-rho reps `7`, `13`, `14`, `16`, `17`, and `18` did not get usable BIC selections. Reps `7`, `14`, `16`, and `18` are near-singular random-rho Sigma cases recorded in `results/bic_queue/random_rho_tier_a/random_rho_bic_incomplete_replicates.csv`; reps `13` and `17` produced representative 900-second `warm_joint_default` timeout failures. No plots or final reports were generated.
- What assumptions were made? Non-success BIC cache rows for the exact selected `U`/`S_vector` are reused by Layer 3 as explicit incomplete nu rows with `fit_source = bic_cache_non_success`, so Layer 3 does not repeat known default joint-MLE timeout cases.

### 2026-06-11 23:55:34 CEST Bootstrap Uncertainty smoke Run Start

- What changed? Started the separate bootstrap-uncertainty runner.
- What was tested? Pending run with `N = 80`, `B = 4`, `reps = 2`, variants `V01,V03,V04,V07,V09a`.
- Sigma scenarios: `equicorr_030`.
- Nu gaps: `small_gap`.
- What passed? Source loading and configuration completed.
- What failed? Nothing yet.
- What assumptions were made? BIC and nu re-estimation are intentionally not part of this complementary experiment.
- What should be checked next? Raw files and summaries under `scripts/chapter4/AR_Codex/results/bootstrap_uncertainty/smoke`.

### 2026-06-11 23:55:36 CEST Bootstrap Uncertainty smoke Run Complete

- What changed? Completed compute and analysis for `smoke` mode.
- What was tested? `N = 80`, `B = 4`, `reps = 2`, `2` raw scenario/gap/rep files.
- What passed? D-array dimensions, finite distance summaries, shared bootstrap-index dimensions, and bootstrap-specific true-K clustering all passed validation.
- What failed? No validation failures.
- What assumptions were made? Variant beat probabilities rank methods by matched-bootstrap between-minus-within distance separation.
- What should be checked next? Review CSV/RDS summaries in `scripts/chapter4/AR_Codex/results/bootstrap_uncertainty/smoke` and plots in `scripts/chapter4/AR_Codex/plots/bootstrap_uncertainty/smoke`.

### 2026-06-11 23:55:57 CEST Bootstrap Uncertainty production Run Start

- What changed? Started the separate bootstrap-uncertainty runner.
- What was tested? Pending run with `N = 1000`, `B = 100`, `reps = 20`, variants `V01,V03,V04,V07,V09a`.
- Sigma scenarios: `equicorr_030`, `equicorr_085`, `ar1_075`, `block_075_025`.
- Nu gaps: `small_gap`, `medium_gap`, `large_gap`.
- What passed? Source loading and configuration completed.
- What failed? Nothing yet.
- What assumptions were made? BIC and nu re-estimation are intentionally not part of this complementary experiment.
- What should be checked next? Raw files and summaries under `scripts/chapter4/AR_Codex/results/bootstrap_uncertainty/production`.

### 2026-06-12 00:38:21 CEST Bootstrap Uncertainty production Run Complete

- What changed? Completed compute and analysis for `production` mode.
- What was tested? `N = 1000`, `B = 100`, `reps = 20`, `240` raw scenario/gap/rep files.
- What passed? D-array dimensions, finite distance summaries, shared bootstrap-index dimensions, and bootstrap-specific true-K clustering all passed validation.
- What failed? No validation failures.
- What assumptions were made? Variant beat probabilities rank methods by matched-bootstrap between-minus-within distance separation.
- What should be checked next? Review CSV/RDS summaries in `scripts/chapter4/AR_Codex/results/bootstrap_uncertainty/production` and plots in `scripts/chapter4/AR_Codex/plots/bootstrap_uncertainty/production`.
