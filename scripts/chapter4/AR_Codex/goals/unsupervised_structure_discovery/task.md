# Task Log: Unsupervised Grouped-t Structure Discovery

## 2026-06-28 Initial Inspection

- Started from `/Users/wei/Documents/Projects/Grouped_t_copula`.
- Ran `git status --short --branch` before editing.
- Repository state:
  - branch `codex/ar-codex-analysis-v2`
  - modified: `scripts/chapter4/AR_Codex/report/method3_exploration_synthesis_codex.tex`
  - untracked: `Script/chapter4/AR3/`, `others/next-week-plan_260624.md`, `scripts/chapter3/`, `scripts/chapter4/AR_Codex/goals/`, `scripts/chapter4/v3_ConsensusEntropy/`
- Read required files:
  - `AGENTS.md`
  - `scripts/chapter4/AR_Codex/README.md`
  - `scripts/chapter4/AR_Codex/report/method3_exploration_synthesis_codex.tex`
  - `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/experiment_contract.md`
  - `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/scenario_grid.csv`
- Existing goal folder was only a scaffold: scripts existed, but `R/`, `report/`, and `results/` did not.

## 2026-06-28 Pre-Coding Probes

- Checked R package availability with `Rscript`; `nvmix`, `copula`, `mclust`, `cluster`, `ggplot2`, `dplyr`, `tidyr`, `rmarkdown`, and `knitr` are available. `igraph` is not available, so graph/community methods must use base R clustering or avoid an `igraph` dependency.
- Probe: saturated `fitgStudentcopula(groupings = 1:d)` on one `N = 500`, `equicorr_070`, grouped-t replicate.
  - Runtime about 14 seconds for saturated fit.
  - Estimated per-variable df did not cleanly separate all true groups.
  - Oracle clustering from `log(df_hat)` had low ARI, roughly `0.12` at `K = 4`.
- Probe: bivariate grouped-t-vs-t BIC on all 36 pairs for one `N = 500` replicate.
  - Runtime about 152 seconds for one dataset.
  - Pairwise evidence was noisy and had larger mean evidence within true groups than between true groups in that replicate.
  - Decision: document as a rejected direct pilot candidate; keep only the cheaper grouped-t evidence score from saturated-vs-one-group BIC.
- Probe: existing AR variants V01/V04/V07/V08/V09 on one `N = 500`, `equicorr_070` grouped-t replicate.
  - All had low oracle recovery; best observed ARI was about `0.16`.
- Probe: signed multi-quantile AR score.
  - It recovered a low-vs-high df axis in stronger correlation settings.
  - It did not reliably split all four groups; observed `K = 4` ARI about `0.25` in the first probe.
- Probe: Gaussian-calibrated tail-excess profile.
  - Weak recovery in quick probes; retained as the required non-AR candidate.

## Stage-Gate Self-Check: Design Gate

- Candidate set must include at least five methods per iteration.
- Include:
  - one plain AR_Codex baseline;
  - one null-calibrated grouped-t evidence score;
  - one method that is not direct AR distance-to-hclust reuse.
- Do not run production unless a pilot passes:
  - grouped cases with `N >= 500`: mean selected-structure ARI >= 0.8;
  - null cases: grouped false positive rate <= 0.10.
- If three pilot-design cycles fail, stop with blocked report instead of forcing production.

## 2026-06-28 19:06:36 CEST Run Start: smoke_cycle1

- Stage: `smoke`; cycle: `1`.
- Methods: `ar_v04_boot`, `ar_c02_region_boot`, `signed_ar_score`, `tail_gaussian_residual`, `df_profile_bic`.
- Truths: `gt_gap_2_5_8_15`, `t_nu5`, `gaussian`.
- Sigmas: `equicorr_070`.
- N values: `80`; B: `5`; R: `2`.

## 2026-06-28 19:07:24 CEST Run Start: smoke_cycle1

- Stage: `smoke`; cycle: `1`.
- Methods: `ar_v04_boot`, `ar_c02_region_boot`, `signed_ar_score`, `tail_gaussian_residual`, `df_profile_bic`.
- Truths: `gt_gap_2_5_8_15`, `t_nu5`, `gaussian`.
- Sigmas: `equicorr_070`.
- N values: `80`; B: `5`; R: `2`.

## 2026-06-28 19:07:54 CEST Run End: smoke_cycle1

- Wrote `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/smoke/smoke_cycle1_replicate_rows.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/smoke/smoke_cycle1_summary.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/smoke/smoke_cycle1_gate.csv`.
- No gate rows were produced.

## 2026-06-28 19:08:16 CEST Run Start: pilot_cycle1

- Stage: `pilot`; cycle: `1`.
- Methods: `ar_v04_boot`, `ar_c02_region_boot`, `signed_ar_score`, `tail_gaussian_residual`, `df_profile_bic`.
- Truths: `gt_gap_2_5_8_15`, `t_nu5`, `gaussian`.
- Sigmas: `equicorr_070`, `ar1_neg_075`.
- N values: `200, 500`; B: `25`; R: `5`.

## 2026-06-28 19:23:04 CEST Run End: pilot_cycle1

- Wrote `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle1_replicate_rows.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle1_summary.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle1_gate.csv`.
- Best N>=500 row: cycle `1`, method `tail_gaussian_residual`, N `500`, selected ARI `0.062`, oracle ARI `0.084`, null FP `0.100`, pass `FALSE`.

## 2026-06-28 19:23:04 CEST Run Start: pilot_cycle2

- Stage: `pilot`; cycle: `2`.
- Methods: `ar_v04_boot`, `ar_c02_region_boot`, `signed_ar_score`, `signed_ar_gap`, `tail_gaussian_residual`, `df_profile_bic`.
- Truths: `gt_gap_2_5_8_15`, `t_nu5`, `gaussian`.
- Sigmas: `equicorr_070`, `ar1_neg_075`.
- N values: `200, 500`; B: `25`; R: `5`.

## 2026-06-28 19:23:53 CEST Cycle 1 Failure Diagnosis

- Gate result: no method passed at N >= 500.
- Null calibration controlled false grouped rate at 0.10 for all cycle-1 methods.
- Best calibrated selected ARI at N = 500 was 0.062 for `tail_gaussian_residual`.
- Best oracle-K ARI at N = 500 was 0.202 for `df_profile_bic`.
- Diagnosis layer: primary failure is distance/tree recovery; K selection and null calibration are secondary because oracle-K ARI is also far below 0.8.
- Cycle 2 modification: add `signed_ar_gap`, changing the signed AR method component from silhouette-plus-gap K selection to gap-dominant K selection while keeping the five required baseline/evidence/non-AR candidates.

## 2026-06-28 19:40:06 CEST Run End: pilot_cycle2

- Wrote `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle2_replicate_rows.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle2_summary.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle2_gate.csv`.
- Best N>=500 row: cycle `2`, method `signed_ar_gap`, N `500`, selected ARI `0.104`, oracle ARI `0.134`, null FP `0.100`, pass `FALSE`.

## 2026-06-28 19:40:06 CEST Run Start: pilot_cycle3

- Stage: `pilot`; cycle: `3`.
- Methods: `ar_v04_boot`, `ar_c02_region_boot`, `signed_ar_score`, `signed_ar_gap`, `tail_gaussian_residual`, `hybrid_signal`.
- Truths: `gt_gap_2_5_8_15`, `t_nu5`, `gaussian`.
- Sigmas: `equicorr_070`, `ar1_neg_075`.
- N values: `200, 500`; B: `25`; R: `5`.

## 2026-06-28 19:40:37 CEST Cycle 2 Failure Diagnosis

- Gate result: no method passed at N >= 500.
- Best calibrated selected ARI at N = 500 improved only to 0.104 for `signed_ar_gap`.
- Best oracle-K ARI at N = 500 was 0.296 for `df_profile_bic`; best-over-K ARI was 0.376 for `df_profile_bic`.
- Null false grouped rate remained calibrated at 0.10.
- Diagnosis layer: K-selection modification helped marginally, but tree recovery and model-profile signal remain far below the 0.8 selected-ARI target.
- Cycle 3 modification: replace slow `df_profile_bic` with `hybrid_signal`, combining C02 AR distance, signed AR score distance, and Gaussian tail-residual distance.

## 2026-06-28 19:43:29 CEST Run End: pilot_cycle3

- Wrote `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle3_replicate_rows.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle3_summary.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/pilot/pilot_cycle3_gate.csv`.
- Best N>=500 row: cycle `3`, method `tail_gaussian_residual`, N `500`, selected ARI `0.078`, oracle ARI `0.222`, null FP `0.100`, pass `FALSE`.

## 2026-06-28 19:43:29 CEST Pilot Gate Blocked After Three Cycles

- No method satisfied selected-structure ARI >= 0.8 at N >= 500 and null false positive rate <= 0.10.
- Best selected ARI observed: `0.104`.
- Best oracle-K ARI observed: `0.296`.
- Production remains blocked by the experiment contract.

## 2026-06-28 19:43:58 CEST Cycle 3 Failure Diagnosis And Blocked Pilot Gate

- Gate result: no method passed after three pilot-design cycles.
- Best calibrated selected ARI at N = 500 was 0.104 for `signed_ar_gap` from cycle 2.
- Best oracle-K ARI at N = 500 was 0.296 for `df_profile_bic` from cycle 2.
- Best-over-K ARI reached 0.376 for `df_profile_bic`, still far below the 0.8 target.
- Cycle 3 hybrid did not improve recovery; `hybrid_signal` selected ARI was 0.004 at N = 500.
- Null false grouped rates were calibrated to 0.10 for the best rows, but grouped structure recovery failed decisively.
- Production remains blocked by the experiment contract; no `method_freeze.csv` was written.

## 2026-06-28 19:45:13 CEST Run Start: smoke_rmd

- Stage: `smoke`; cycle: `1`.
- Methods: `ar_v04_boot`, `ar_c02_region_boot`, `signed_ar_score`, `tail_gaussian_residual`, `df_profile_bic`.
- Truths: `gt_gap_2_5_8_15`, `t_nu5`, `gaussian`.
- Sigmas: `equicorr_070`.
- N values: `80`; B: `5`; R: `2`.

## 2026-06-28 19:45:54 CEST Run End: smoke_rmd

- Wrote `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/smoke/smoke_rmd_replicate_rows.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/smoke/smoke_rmd_summary.csv`, `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/smoke/smoke_rmd_gate.csv`.
- No gate rows were produced.
