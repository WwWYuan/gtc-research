# Thesis State

## Purpose

This file tracks the dynamic research state for the master's thesis project on grouped-t copulas. `AGENTS.md` defines how Codex should work in this repository; this file records what the thesis is currently trying to prove, what evidence exists, what experiments are in progress, and what still needs validation.

## Research Goal

Develop, evaluate, and explain methods for recovering grouped degrees-of-freedom structures in grouped-t copula data.

The current work focuses on:

- Simulation from grouped-t copulas using `nvmix::rgStudentcopula()`.
- Fitting grouped-t copula models with `nvmix::fitgStudentcopula()`.
- Selecting the number of groups `K`.
- Recovering the group structure vector `S`.
- Estimating grouped degrees of freedom `nu` conditional on a candidate structure.
- Comparing hierarchical clustering, asymmetry-ratio based distances, bootstrap procedures, and model-selection criteria.

## Working Thesis Story

Grouped-t copulas can represent heterogeneous tail dependence through group-specific degrees of freedom. The practical problem is not only estimating parameters when the grouping is known, but recovering the latent grouped structure from data.

The intended story is:

1. Explain why grouped degrees of freedom matter for dependence modeling.
2. Show the statistical challenge: group structure is latent and can be difficult to recover from finite samples.
3. Build or evaluate a pipeline that converts simulated copula samples into pairwise evidence of asymmetric tail behavior.
4. Use this evidence to construct a dissimilarity matrix and recover groups through hierarchical clustering.
5. Select `K` using criteria such as WCSS knee detection, AIC/BIC, or bootstrap stability.
6. Validate the method through simulation settings where the true grouping is known.
7. Discuss where the method succeeds, where it fails, and which assumptions limit the conclusions.

## Current Project Map

Key project files and directories:

- `Script/Functions/`: reusable helper functions.
- `Script/chapter 3/`: estimation simulations and fit-method comparisons.
- `Script/chapter4/`: main group-selection, bootstrap, clustering, and asymmetry-ratio work.
- `Script/chapter4/AR method pipline script.R`: reusable AR-to-distance-to-clustering helpers.
- `Script/chapter4/Bootstrap_AR_consensus.R`: consensus-matrix bootstrap clustering, source-safe with `run_mode <- "none"`.
- `Script/chapter4/Bootstrap_AR_median.R`: median-distance bootstrap variant.
- `Script/chapter4/run_chapter4_repetitive_bootstrap.R`: repeated bootstrap runner.
- `Output/`: generated research artifacts.
- `ReportWorking_VScode/overleaf_69ef5e102821ba3b510635fd/`: LaTeX thesis/report draft, also a nested git repository.
- `literature/`: literature notes and papers.
- `scripts/chapter4/AR_Codex/`: recent Codex-assisted chapter 4 analysis artifacts.

## Reproducible Research Preferences

Use R/RStudio workflows by default. Prefer `.R`, `.Rmd`, or `.qmd` over Jupyter unless explicitly requested.

When adding or revising analysis:

- Preserve random seeds and document why a seed changes.
- Run small verification settings before production-sized simulations.
- Keep generated plots, RDS files, and CSV outputs separate from source code.
- Prefer project-relative paths via `file.path()` instead of absolute paths.
- Record package dependencies when a new package is required.
- Do not install packages globally without explicit approval.
- Avoid broad refactors of exploratory `.Rmd` files unless the task explicitly targets cleanup.

Recommended future reproducibility improvements:

- Add `renv` once the package set is stable.
- Consider a `targets` or Makefile-style pipeline for chapter 4 production analyses.
- Maintain a clear mapping from each figure/table to the script and input data that generated it.
- Keep simulation settings in named config objects or data frames rather than scattered constants.

## Claim-Evidence Matrix

Use this table to keep claims honest. Every major thesis claim should eventually link to literature, simulation evidence, figures/tables, and limitations.

Reviewed against `/Users/wei/Documents/Projects/Grouped_t_copula_writing/main.pdf` on 2026-07-04. As of that
draft, Chapter 5 ("Simulation and Experiments") and Chapter 6 ("Conclusion and Discussion") are empty
placeholders (title only, no body text) — several rows below are therefore load-bearing claims that currently
live only in Chapter 3/4 prose and have not yet been promoted to a dedicated results chapter.

| Claim | Evidence Needed | Current Evidence | Figure/Table | Status | Limitations |
| --- | --- | --- | --- | --- | --- |
| Grouped-t copulas can represent heterogeneous tail dependence through group-specific degrees of freedom. | Literature support; model definition; illustrative simulation. | `nvmix` grouped-t functions; construction and stochastic representation in thesis §2.4.1; proof that each group's marginal is itself a (group) t copula. | main.pdf Eq. 2.14-2.18, Fig 2.6-2.7 | Drafted | Notation gap: §4.5 cross-references "Chapter ??" (broken ref) for the AR intuition; needs fixing before submission. |
| Choosing the wrong copula family carries quantifiable model risk in tail-risk measures. | Literature values for ES/VaR misspecification error. | Cited: 2-dim Gaussian/t misspecification underestimates ES0.99 by 15.2% (Gaussian margin) / 28.2% (t margin) vs true grouped-t [LS10]; 92-factor credit portfolio ES0.99 10.8% higher under grouped-t than Gaussian [Dau+03]. | main.pdf Ch.1 (Introduction) | Cited (literature only) | These are literature numbers, not this thesis's own simulation; no thesis-original VaR/ES experiment yet (flagged as future work in §4.6.3). |
| The asymmetry ratio `ζ_q` is a valid diagnostic for degrees-of-freedom heterogeneity: `\|ζ_0.5 - 1\|` increases monotonically in `\|ν_i - ν_j\|`, while `ζ_0.99` is more sensitive but numerically unstable at finite `N`. | Theoretical/MC-derived `ζ_q` curves across `ν` and `q`; sample-size sensitivity check. | thesis §2.4.2 MC study (10M samples) confirms monotonicity of `ζ_0.5` and non-monotonicity/instability of `ζ_0.99`; §2.4.2 recommends `N ≳ 2000` (`N/d ≈ 1000`) for a single bivariate pair to get a stable `ζ_q`. | main.pdf Fig 2.11, Fig 2.12 (=Fig 4.18) | Established (theory + MC) | Only characterized for `ρ ≥ 0`; `ρ<0` case notes `ζ_q` "easily yields NaN or 0" and recommends `ζ^NW`/`η^SE` instead — not yet used operationally in Method 3. |
| Kendall's tau and the tail-dependence coefficient (TDC) behave differently across Gaussian/t/grouped-t; only the asymmetry ratio is defined for grouped-t among the three. | Comparison table with analytical forms. | thesis Table 3.1 comparison; grouped-t Kendall's tau depends on both `ν_1,ν_2` (not just `ρ`), unlike elliptical copulas. | main.pdf Table 3.1 | Established | Grouped-t Kendall's tau has no simple closed form (`≈` only); reliability of the Kendall-tau-to-scale-matrix approximation depends on `\|ν_1-ν_2\|` and `ρ` [HHL20], not fully quantified here. |
| For estimating group-wise `ν`, 2-step MLE has lower MSE than group-wise MLE at small/moderate `N`, but the gap closes by `N≥500` while group-wise MLE stays much faster. | Simulation comparing estimators across `N`, with fixed known group structure. | thesis §3.2 simulation, `ν=(2,2,5,5,8,8,15,15,15)`, `ρ=0.7`; conclusion in §3.2.6 with practical `N`-dependent recommendation table. | main.pdf §3.2, Figs 3.x | Established | Specific to this one `(ν,Σ)` design (§3.2.5 "Composition of Group Structure" is explicitly still an open research note, not resolved). |
| Bootstrap resampling reduces MSE of `ν̂` (mainly by reducing variance), especially for `N<500`; the bootstrap median is a more reliable summary than the mean or a bias-corrected estimate. | Repeated bootstrap experiments across `N`, `B`; bias/SD/MSE trajectories. | thesis §3.3.2 Experiments 1-2: `B=200` sufficient at `N=200`, `B=100` sufficient at `N=500`; median preferred, consistent with [Bri+18]. | main.pdf Figs 3.8-3.11 | Established | Bootstrap does not remove intrinsic bias for large `ν` (e.g. `ν=15` stays over-estimated); three bias sources listed in §3.3 Discussion but not individually quantified. |
| Finite-sample tests (AIC/BIC/LR) can distinguish Gaussian from t copula at moderate `N`, but distinguishing ordinary-t from grouped-t is much harder and not yet cleanly presented. | Simulation grid over `ν`, `ρ`, `N`; rejection-rate summaries. | thesis §3.4.1: at `N=500` can reject Gaussian for `ν≤5`; at `N=1000` for `ν≤10`. §3.4.2 (t vs grouped-t): results currently sit in an external Excel file, no table/plot in the manuscript yet; exchangeability test "does not work here". | main.pdf §3.4 (marked "to be revised next week" in-text) | In progress / acknowledged gap | Author's own note: §3.4 needs to be split into Ch.2 (theory) / Ch.3 (estimation) / Ch.4 (AR diagnostics) — matches `others/next-week-plan_260624.md`. |
| Hierarchical clustering directly on estimated `ν̂` (Method 1, [Bri+18] baseline) recovers the true grouping poorly except for the most separated (lowest-`ν`) group. | ARI across repeated samples; per-variable estimation-error plot. | thesis §4.3: at `N≤1000`, only the `ν=2` pair separates cleanly; `ν∈{5,8,15}` estimates collapse into one indistinguishable band `[3.5,7.5]` even at `N=1000` (flat-likelihood effect for large `ν`). | main.pdf Fig 4.4 | Established (baseline) | Confirms the reason more elaborate Methods 2/3 were pursued; not itself a novel-method claim. |
| Consensus-matrix clustering (Method 2, thesis-original) improves stability and ARI over Method 1. | ARI distribution and co-clustering heatmap across repeated samples. | thesis §4.4 (`N=200,B=200`); ARI referenced elsewhere as "≈0.5–0.8" range vs. Method 1/3 in the §4.5 critical discussion. | main.pdf Fig 4.11, Fig 4.14, Fig 4.15 | Established (best-performing of the 3 thesis methods) | Computationally heavier (bootstrap + double clustering); not yet tested outside the single `(ν,Σ)` design. |
| Asymmetry-ratio-based clustering (Method 3) recovers the low-`ν` group well but struggles on the intermediate/high-`ν` groups; overall recovery is modest and highly variable even at large `N`. | Repeated-sample ARI distribution; co-clustering heatmap; `K*` stability check. | thesis §4.5 Example 4 (`N=1500`, `B=200`, `R=20`, symmetrized log-ratio distance `d*`, complete/average linkage): median ARI ≈0.15 (WCSS-knee `K*`) / ≈0.24 (min-AIC `K*`); one perfect (`ARI=1`) sample confirms the method *can* recover truth but is unreliable; min-AIC picked degenerate `K*=8` in 3/20 samples. | main.pdf Fig 4.20, Fig 4.21, Fig 4.23, Fig 4.24 | Established negative/mixed result — thesis's own explicit "Critical Discussion" flags median ARI (≈0.24) as "far below" Method 2 despite `N` being ~7x larger. | See dedicated follow-on evidence row below; this result is the direct antecedent of `scripts/chapter4/AR_Codex/` and `scripts/chapter4/v3_ConsensusEntropy/`. |
| Follow-on AR-distance exploration (post-thesis-draft) confirms Method 3's weakness is systematic and quantifies it as a monotonic decay in `ν`, not a uniform ceiling. | Independent re-implementations/variants tested for oracle-`K` and selected-`K` ARI, plus a direct within/between distance-separation diagnostic. | Three independent attempts converge on oracle-`K` ARI in the 0.02-0.38 range: (1) thesis Method 3 median ARI≈0.24 (`N=1500`); (2) `AR_Codex/goals/unsupervised_structure_discovery` goal package, 5-6 variants incl. V01-V09/C01/C02 family, best oracle-`K` ARI 0.296-0.376, best selected-`K` ARI 0.104, blocked after 3 design cycles; (3) `v3_ConsensusEntropy` pilot (`N`=200/500/1000, `R`=10, `B`=200), oracle-`K` ARI 0.02-0.24, `K*` mechanically over-selected (~8/9) due to a monotonic bias in the `StableBlockScore_K` K-selection rule. A 2026-07-04 re-analysis of (3)'s raw output (no new simulation) found: fixing the K-selection confound raises selected-`K` ARI by only 0.02-0.07 (not enough alone), and the bootstrap-consensus within/between distance gap decays monotonically with `ν` — strong at `ν=2` (gap≈0.32-0.46), real at `ν=5` (≈0.10-0.18), marginal at `ν=8` (≈0.04-0.06), absent at `ν=15` (≈0). | See `scripts/chapter4/ar_distance_research_log.md` (attempt 5, 2026-07-04) | In progress — negative result well-established, now precisely characterized as `ν`-dependent decay rather than a flat ceiling | Distance/tree quality (not K-selection) remains the dominant bottleneck and specifically runs out around `ν≥8`. Recommended next step: test `df_profile_bic` as a hybrid base distance targeting `ν≥8`, under the fixed K-selection wrapper — requires new simulation and its own contract, not yet run. |
| Model-selection criteria for choosing `K` (WCSS-knee vs AIC vs BIC) behave inconsistently across methods and `N`. | Controlled comparison of selected `K` vs true `K` across criteria. | thesis §4.1.2 theory + §4.5 example: WCSS-knee systematically over-splits; min-AIC under-penalizes at large `N` (chooses `K*` near `d`); thesis recommends trying BIC or min-SE(AIC). `v3_ConsensusEntropy`'s consensus-entropy `StableBlockScore_K` also over-splits, for a related but distinct mechanical reason (entropy trivially decays as `K→d`). | main.pdf Fig 4.21, Fig 4.22 | In progress | No criterion has yet been shown to reliably select `K*=K_true` in the harder (mid/high-`ν`) part of the design; BIC-based K-selection not yet implemented for Method 3. |
| A cheap pairwise-asymmetry screening test (repositioned from structure recovery) can detect grouped-t structure with controlled worst-case size, though power at the target `n=200` remains below the 0.90 bar. | Full `ν×ρ×scale` null-grid size calibration; power grid across grouped-t alternatives and `N`; comparison to an existing exchangeability-style baseline. | `scripts/chapter4/v4_GTCScreening/results/exp1_size_pivotal.csv` (worst-case size 0.076 for frozen `(C02,T_chi2)` at the nominal-0.05 pivotal threshold, over 48 `ν×ρ×scale×N` cells); `exp2_power.csv` (power 0.200/0.576/0.872 at N=200/500/1000 for the most favorable alternative `alt_reference` ρ=0.7; false-positive-floor collapse for `alt_no_low_nu`/`alt_small_gap`); `exp1b_tzsum_calibration.csv`/`exp1_size_targeted.csv`/`exp2_power_tzsum.csv` (T_zsum escalation, no decisive power gain); Chapter 3 CvM/exchangeability comparison via `ch3_smoke_tail_reportv3.html` Section 5 / `ch3_pilot_results.rds`. | `scripts/chapter4/v4_GTCScreening/report/v4_screening_report.html` (all 6 sections) | Established negative/mixed result | Power shortfall at the target `n=200` for every alternative tested (best case 0.200, well under the 0.90 target); `T_zsum`'s size-validity rests on only a 6-cell spot-check, not a full grid; evaluated only at a single `d=9`, `S0=(1,1,2,2,3,3,4,4,4)` design; CvM comparison is not strictly apples-to-apples (per-pair vs. whole-dataset decision, `d=6` vs `d=9`). **2026-07-13 update**: the oracle-LRT ceiling check (`oracle_azure_results_20260713/`, see Experiment Log row below) shows the shortfall is a statistic-*extraction* limit, not an information limit — oracle power ≈1.000 at N=500,(2,8) vs. `T_chi2_C02`'s 0.101-0.529 there. A cross-fitted external-donor directional-weighting statistic recovers a real (validated) power gain over `T_chi2_C02` in that regime but is scoped to detection power only, not yet a replacement or a structure-recovery result. |

## Experiment Log

Add one entry per meaningful experiment or analysis revision.

| Date | Question | Script / Rmd | Inputs | Outputs | Result | Decision |
| --- | --- | --- | --- | --- | --- | --- |
| 2026-06-13 | Establish thesis workflow state and reproducibility checklist. | `THESIS_STATE.md` | `AGENTS.md`; current project layout | `THESIS_STATE.md` | Project-level research state initialized. | Use this file as the dynamic dashboard for future Codex sessions. |
| (thesis draft, Method 3 §4.5) | Can AR-based dissimilarity (symmetrized log-ratio `d*`) recover `S_true` via hierarchical clustering? | thesis §4.5 Example 4 (Algorithm 3) | `N=1500`, `B=200`, `R=20` reps, `ν=(2,2,5,5,8,8,15,15,15)`, `ρ=0.7`, `K∈{2..7}` | Fig 4.20-4.24 in main.pdf | Median ARI ≈0.15 (WCSS-knee) / ≈0.24 (min-AIC); low-`ν` pair recovers well, mid/high-`ν` groups do not; min-AIC chose degenerate `K*=8` in 3/20 reps. | Documented as an explicit "Critical Discussion" negative/mixed result in the thesis; motivated the `AR_Codex/` and `v3_ConsensusEntropy/` follow-on work. |
| 2026-06-28 | Can a null-calibrated, unsupervised AR/BIC/hybrid method reach selected-structure ARI ≥0.8 at `N≥500` while keeping t/Gaussian null false-positive rate ≤0.10? | `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/scripts/run_all_pilot_cycles.R` (5-6 methods incl. AR V04/C02 boot, signed-AR score/gap, tail-Gaussian residual, `df_profile_bic`, hybrid) | `N=200,500`, `B=25`, `R=5`, 2 Sigmas, grouped-t + t-null + Gaussian-null truths | `results/pilot/pilot_cycle{1,2,3}_summary.csv`, `task.md` | Best selected-`K` ARI 0.104 (`signed_ar_gap`); best oracle-`K` ARI 0.296-0.376 (`df_profile_bic`); null FP rate calibrated to 0.10 in all cycles — diagnosis is a distance/tree-recovery failure, not a K-selection or null-calibration failure. | Pilot gate blocked after 3 design cycles per the experiment contract; production run withheld; still untracked in git as of 2026-07-04. |
| 2026-06-30 | Does wrapping the existing `C02_V07_V04` AR distance with bootstrap consensus-entropy `K`-selection recover `S_true=(1,1,2,2,3,3,4,4,4)`? | `scripts/chapter4/v3_ConsensusEntropy/run_pilot_consensus_entropy.R pilot` | `N=200,500,1000`, `R=10`, `B=200`, `ν0=(2,5,8,15)`, `ρ=0.7`, `K∈1:9`, complete linkage | `results/replicate_summary.csv`, `results/k_metrics.csv`, `analyze_pilot_consensus_entropy.html` | Oracle-`K4` ARI 0.02-0.24 across `N`; `K*` mechanically selects ≈8/9 at every `N` because `StableBlockScore_K` is confounded (`MeanEntropy_K` decays toward 0 as `K→d` regardless of true block validity) — found via post-hoc aggregation of `k_metrics.csv`, 2026-07-04. | Same qualitative failure as the `AR_Codex/goals` pilot; next step is to fix/replace the K-selection confound before concluding the AR distance itself is uninformative. See `scripts/chapter4/ar_distance_research_log.md`. |
| 2026-07-04 | Re-analysis (no new simulation) of the 2026-06-30 pilot's raw output: (a) does a non-monotonic, permutation-null-calibrated K-selection rule close the ARI gap? (b) does the AR distance carry genuine signal beyond the `ν=2` block? | `scripts/chapter4/v3_ConsensusEntropy/analyze_kselection_fix.R`, `analyze_distance_separation.R` | Existing `results/raw/*.rds` (30 replicates), `results/k_metrics.csv`, `results/replicate_summary.csv` | `results/kselection_fix_comparison.csv`, `results/distance_separation_summary.csv`, `results/distance_separation_by_rep.csv`, `results/distance_separation_null.csv` | (a) Confound confirmed but secondary: fixed criterion still selects `K=8` in 8-10/10 reps per `N`; mean selected-`K` ARI rises only 0.02-0.07. (b) Bootstrap-consensus within/between gap decays monotonically with `ν`: ≈0.32-0.46 (`ν=2`), ≈0.10-0.18 (`ν=5`, real signal), ≈0.04-0.06 (`ν=8`, marginal), ≈0 (`ν=15`, absent). Distance/tree quality remains the dominant bottleneck, and it runs out around `ν≥8`, not immediately after `ν=2`. | K-selection fix alone will not reach the 0.8 ARI target. Recommended next step (not yet run, needs its own contract): test `df_profile_bic` as a hybrid base distance under the fixed K-selection wrapper, targeting `ν≥8` where AR alone is weak/absent — see `ar_distance_research_log.md` attempt 5 and updated "Suggested next direction". |
| 2026-07-04 | REPOSITIONED goal (structure recovery frozen): can the cheap pairwise C02 distance (no bootstrap, no MLE) act as a SCREENING test that separates gtc OUT from ordinary-t and Gaussian, with Type I & II ≤0.10, and beat a correlation/exchangeability baseline? | `scripts/chapter4/v4_GTCScreening/smoke_screening_detection.R` (feasibility smoke) | Reference design `d=9,ρ=0.7`, gtc `ν0=(2,5,8,15)`; nulls t(`ν=5`), t(`ν=8`), Gaussian; `R=100`, `N∈{200,500,1000,2000}` | `results/smoke_detection_{raw,auc,error_rates}.csv`, `feasibility_report.md` | Feasible, N-limited. Best statistic `T_chi2`≈`T_sum`; oracle-threshold worst gtc-vs-t error: 0.37 (N=200), 0.145 (N=500), 0.085 (N=1000), 0.01 (N=2000). gtc-vs-Gaussian always ≤ that. Correlation-only baseline `B_tausd` stuck ≥0.30 even at N=2000 → AR clearly beats a correlation/exchangeability view. Runtime ~0.05s/dataset. | Target (both errors ≤0.10) met at N≥1000 (oracle); budget N≈1500-2000 for a deployable null-calibrated threshold. Scope claim to "gtc containing a low/moderate-ν group". Next (each needs own contract): real CvM exchangeability head-to-head; null-calibrated (non-oracle) threshold; high-ν-only design-sensitivity. See `v4_GTCScreening/feasibility_report.md`. |
| 2026-07-06 | Follow-up to the 2026-07-04 repositioning: with a real (non-oracle) null-calibrated threshold, does the screening test control worst-case size across the full `H0` grid and reach `β≥0.90` at `n=200`, and how does it compare to the Chapter 3 CvM/exchangeability diagnostic? | `scripts/chapter4/v4_GTCScreening/run_exp1_size.R`, `run_exp1b_tzsum.R`, `run_exp2_power.R`, `run_exp2_stageB_tzsum.R` (compute, Experiments 1-2); `report/v4_screening_report.Rmd` (Stage C analysis, zero new simulation) | `results/exp1_size_pivotal.csv`, `exp1_timing.csv`, `exp1_nwse_unittest.csv`, `exp2_power.csv`, `exp1b_tzsum_calibration.csv`, `exp1_size_targeted.csv`, `exp2_power_tzsum.csv`; `scripts/chapter3/ch3_smoke_tail_reportv3.html` Section 5 + `scripts/chapter3/data/ch3_pilot_results.rds` | `report/v4_screening_report.{Rmd,html}`, `v4_GTCScreening/task.md` (G0-G3 all PASS) | Calibration route: precomputed pivotal reference (`M=2000`/`N`, canonical ordinary-t `ν=5,ρ=0.7`), operated at the threshold *labeled* nominal-α=0.05 (which controls real worst-case size, not the nominal-0.10 label, which is miscalibrated the other way). Frozen triple: `(distance=C02, statistic=T_chi2, B=N/A)` — worst-case size 0.076 over the full 48-cell `ν×ρ×scale×N` grid (meets ≤0.10, misses ≤0.05 preferred); C01 disqualified purely on size (worst-case 0.453) independent of power. Honest power result: `β≥0.90` at `n=200` NOT met for any alternative (best case `alt_reference` ρ=0.7: 0.200 at N=200, 0.576 at N=500, 0.872 at N=1000); `alt_no_low_nu`/`alt_small_gap` collapse to the ~0.05-0.08 false-positive floor at all N. A bootstrap-studentized `T_zsum` was built mid-experiment on evidence of underpowering but gave no decisive power gain over `T_chi2_C02` (differences within MC noise) at ~200x compute cost and only 6-cell spot-check size validation, so was not adopted. CvM/exchangeability diagnostic (Ch.3, per-pair, d=6) shows near-zero per-pair rejection rates even under GTC alternatives at matched N, directionally far less sensitive than the aggregate AR statistic (not strictly apples-to-apples: per-pair vs. whole-dataset, d=6 vs d=9). | Screening test frozen as `(C02, T_chi2)` with the pivotal calibration recipe above; reported as a valid negative/scoped result (size-controlled, but power at the target n=200 falls short) per `experiment2_contract.md` Acceptance Gate 4 — not tuned around reactively. See `v4_GTCScreening/task.md` G0-G3 decision log for full detail. |
| 2026-07-09 | Power-improvement round (experiment3_contract.md, revised target β≥0.90 at N=500): can a different scalarization of the per-pair C02 z-scores (top-K, signed rowsum, |ρ|-weighted, Mahalanobis) recover the missing power, why exactly did T_zsum fail, and does a closed-form null threshold exist? | `scripts/chapter4/v4_GTCScreening/run_exp3_stats_shootout.R`, `run_exp5_tzsum_autopsy.R`, `run_exp5b_chisq_approx.R`; unit tests `tests/test_exp3_stats.R`; report sections 7-9 of `report/v4_screening_report.Rmd` | Seed-pinned (BASE 20260709); `exp3_shootout_{raw,auc}.csv`, `exp3_null_reference.csv` (full M=2000 pivotal samples, first time persisted), `exp3_null_zmoments_N*.csv`, `exp3_size_pivotal.csv`, `exp3_power.csv`, `exp5_tzsum_autopsy_{pairs,aggregate}.csv`, `exp5b_chisq_approx.csv` | Same durable CSVs + task.md G3-A/B/C entries | G3-A: only T_rowsum advanced (ΔAUC +0.013±0.004 best cell); top-K/max lose (signal not ultra-sparse), T_mahal much worse (decorrelation destroys signal alignment). G3-B: T_rowsum size-valid (worst-case 0.098; T_chi2 re-validated at 0.082, Exp-1 thresholds reproduced). G3-C NOT MET: best β at N=500 = 0.530 (T_rowsum) vs 0.510 (T_chi2) — indistinguishable; N=1000 ≈0.87 both; collapsed alternatives stay at the size floor. Autopsy verdict: signal-limited + pair dilution (bootstrap SD ≡ analytic SE ratio 1.00-1.01, bias ≈0, thresholds equal; only the 14 ν=2-involving pairs carry signal, AUC 0.71-0.75 at N=500). Exp 5b: null of every candidate ≈ c·χ²(ν_eff) by moment matching, thresholds within ±1.7%; T_chi2_C02 ≈ 1.9·χ²(18) stable in N. | `(C02, T_chi2, B=N/A)` stays frozen (contract outcome 3); thesis power boundary moves to N=1000; aggregation ruled out as the binding constraint — future gains require signal-side levers (q re-opening / continuous-weight primitives / oracle-LRT ceiling), each under a new contract; deferred decision-relevance experiment (run_exp4_relevance.R design) remains the planned defense of the undetectable region. |
| 2026-07-13 to 2026-07-18 | Oracle-LRT ceiling kill-criterion check (does N=500 information content clear β≥0.90, or does the screening line stop here?), plus five follow-on explorations run against the resulting checkpoints: does an O3(q=.60) count-oracle score decompose cleanly into occupancy/directional parts; does adaptively combining q∈{.60,.75,.80} beat the best single q; does a targeted QC refinement resolve the one failing (5,8)/ρ=0.3 grid cell; can a directional template cross-fitted from an *external* donor ρ recover target-specific power without target-H1 information; does `exchEVTest(CFG)` show any structural-projection sensitivity to grouped-t. | `oracle_azure_results_20260713/` workflow (O1 fixed/Kendall-tau-scale + O2-KL oracles on Azure); `o3-decomposition/analyze_o3_q60_decomposition.R`; `multi-Q/analyze_multq_o3.R`; `qc_refinement_58_rho03/provenance/refine_qc_58_rho03.R`; `cross-fitted-directional-weighting/scripts/run_crossfit_directional.R`; `exchEVTest_CFG_smoke_.../run_exchEVTest_CFG_smoke.R` (Windows) | Raw per-dataset score matrices/checkpoints gitignored (regenerable); summary CSVs incl. `final/oracle_ceilings.csv`, `o3-decomposition/o3_q60_*.csv`, `multi-Q/o3_multq_*.csv`, `final/oracle_numerical_qc_refinement_*_58_rho03.csv`, `cross-fitted-directional-weighting/results/*.csv` | `oracle_ceiling_report.{Rmd,html}` (synthesis); `crossfit_directional_report.html`; each sub-experiment's own README/task.md; `v4_GTCScreening/task.md` new "Oracle ceiling + follow-on exploration" section | Kill criterion NOT triggered: oracle power ≈1.000 [0.996,1] at N=500,(2,8) for both ρ=0.3/0.7, vs. frozen `T_chi2_C02` at only 0.101/0.529 — the binding constraint is the cheap statistic's information *extraction*, not information *content*. O3(q=.60) decomposition PASS (40,000-dataset full reconstruction, error ~5e-14). Multi-Q adaptive-q combination FAILs its material-gain gate (0/4 primary cells reach +0.10; verdict `FAIL_NO_MATERIAL_GAIN_OVER_BEST_SINGLE_Q`) — count-region representation, not q-selection, is the likely bottleneck. Targeted QC refinement for (5,8)/ρ=0.3 PASSes (does not fill the still-missing O1 cells 5/6). Cross-fitted directional-weighting (new line) PASSes all 4 pre-registered gates: low-ρ paired gain +.222/+.295 over C02 at N=500/1000, median oracle-headroom recovery 1.038 — real detection-power gain, explicitly not structure-recovery evidence. `exchEVTest(CFG)` smoke (12 reps/scenario) shows 3/12 vs 0/12 rejections under GTC alternative vs. null — preliminary only, recommends but does not authorize a pilot. | Screening-test frozen triple `(C02,T_chi2)` unchanged; thesis can now state the power shortfall is a statistic-design limitation, not an information limitation. Cross-fitted directional-weighting is the most promising open lever but stays scoped to detection power. `exp4_handoff.md` (the pre-registered Exp 4 frontier+relevance design) was deleted in commit `b138fac` and never re-created — Exp 4 and the originally-planned Exp 6 (multi-q GO/NO-GO gate) were not run under those names; this batch answers adjacent but narrower questions. See `v4_GTCScreening/task.md` decision log for full detail and the dangling-dependency note. |

## Literature Matrix

Use this section or a separate CSV/Markdown table to track papers. Populated 2026-07-04 from the References
section of `/Users/wei/Documents/Projects/Grouped_t_copula_writing/main.pdf`.

| Paper | Topic | Method / Model | Main Result | Relevance to Thesis | Use In Chapter | Open Questions |
| --- | --- | --- | --- | --- | --- | --- |
| Luo & Shevchenko 2010 [LS10], *The t copula with multiple parameters of degrees of freedom* | Grouped-t copula definition | Introduces grouped-t copula, asymmetry ratio `ζ_q`, analytical TDC | Defines the core model and the asymmetry-ratio diagnostic the whole thesis is built on. | Chapter 2 (model), Chapter 4 (Method 3 motivation) | Canonical / primary source | None outstanding — thesis follows this closely. |
| Daul et al. 2003 [Dau+03], *The grouped t-copula with an application to credit risk* | Grouped-t application | 92-factor credit portfolio grouped-t vs Gaussian ES comparison | Source of the 10.8% ES underestimation figure used in Ch.1 motivation. | Chapter 1 (motivation) | Cited | Only cited for one summary statistic; could extract more of its experimental design if Ch.1 motivation is expanded. |
| Brin et al. 2018 [Bri+18], *Unsupervised Learning Applied to the Grouped t-Copula* | Unsupervised group construction | Bootstrap + dendrogram clustering on estimated dof (Ball-Hall index for `K`), Canberra distance + Ward linkage | This thesis's Method 1 baseline and the "existing paper" Methods 1/2/3 are explicitly benchmarked against. | Chapter 4 (baseline + distance/linkage choice justification) | Primary comparison baseline | Thesis Method 1 reproduces its logic but does not fully reproduce its Canberra-distance choice (thesis prefers Euclidean); not yet a head-to-head numeric comparison table. |
| Hintz, Hofert & Lemieux 2020 [HHL20], *Grouped Normal Variance Mixtures* | `nvmix` package / estimation theory | Numerical methods for grouped normal variance mixtures; guidance on Kendall's-tau-to-scale-matrix reliability | Source package (`nvmix::fitgStudentcopula`, `rgStudentcopula`) for all simulation/estimation in this thesis. | Chapter 3 (estimation) | Primary software/methods source | Reliability bounds for the Kendall's-tau approximation (as fn. of `\|ν_1-ν_2\|`, `ρ`) mentioned but not fully quantified in this thesis. |
| Luo & Shevchenko 2012 [LS12], *Bayesian model choice of grouped t-copula* | Grouped-t model/group choice | Bayesian approach to choosing group structure | Alternative (non-clustering) approach to the same K/S selection problem this thesis addresses. | Chapter 4 (related work / alternatives) | Background / not yet contrasted | Thesis does not yet discuss why a clustering approach was chosen over a Bayesian model-choice approach — worth a paragraph in Ch.4 discussion or Ch.6. |
| Demarta & McNeil 2005 [DM05], *The t copula and related copulas* | Skewed-t / generalized t copulas | Introduces skewed-t as an alternative asymmetric extension | Used in Ch.1/2 to motivate why grouped-t (vs. skewed-t) was chosen — grouped-t only twists `ν`, not the whole distribution. | Chapter 1 / 2 (motivation, alternative models) | Cited | Not deeply compared; a short "why not skewed-t" contrast could strengthen the motivation section. |
| Frey, McNeil & Nyfeler 2001 [FMN01], *Copulas and credit models* | Gaussian copula in credit risk | Popularized Gaussian copula for joint-default modeling | Cited for the "Gaussian copula formula" financial-crisis backstory in Ch.1 intro. | Chapter 1 (motivation) | Cited | None outstanding for current scope. |
| Embrechts, McNeil & Straumann 2002 [EMS02], *Correlation and dependence in risk management* | Rank correlation / comonotonicity | Properties/pitfalls of correlation measures | Source for Kendall's tau comonotonicity properties used in Ch.2.2.2. | Chapter 2 (dependence measures) | Cited | None outstanding. |
| Chen & Fan 2005 [CF05], *Pseudo-likelihood ratio tests for semiparametric multivariate copula model selection* | Copula model selection | Exhaustive-search-with-criterion approach | Cited in Ch.1 as the "exhaustive search" alternative to data-driven group construction, and its computational-infeasibility argument. | Chapter 1 (motivation) | Cited | None outstanding. |
| McNeil, Frey & Embrechts 2015 [MFE15], *Quantitative Risk Management* | QRM textbook | Standard notation/background for copulas, elliptical distributions | Thesis states its notation follows this text throughout. | Chapter 2 (notation source) | Foundational reference | None outstanding. |
| Gazvoda 2021 [Gaz21], *Simpler Bootstrap for Big(ger) Data* (blog) | Bootstrap methodology | Poisson bootstrap illustration | Source of the bootstrap-procedure illustration figure (Fig 3.7). | Chapter 3 (bootstrap) | Illustrative only | A blog post, not peer-reviewed — fine as a figure source, should not carry methodological weight beyond illustration. |

## Writing Plan

Proposed thesis structure:

1. Introduction: motivation, research problem, contribution boundaries.
2. Background: copulas, t copulas, grouped-t copulas, tail dependence, estimation.
3. Simulation and estimation groundwork: grouped-t simulation, fitting, baseline behavior.
4. Group recovery methodology: AR-based distance, hierarchical clustering, `K` selection, bootstrap variants.
5. Results: controlled experiments, recovery metrics, robustness checks, failure modes.
6. Discussion and conclusion: what is supported, what remains uncertain, practical recommendations.

Writing rule: do not advance a strong claim into the manuscript unless the claim has an evidence row above or is clearly marked as motivation/speculation.

## Suggested Skill Usage

Use relevant Codex skills when they improve reproducibility or quality:

- Use `$pdf` for reading papers and extracting methods, claims, assumptions, figures, and evidence.
- Use `nature-reader` or related Nature skills when reading or summarizing academic papers.


## When To Split Work

Suggest a separate thread or worktree when it would make the workflow more reproducible or reduce interference between unrelated changes.

Good split candidates:

- Literature review and citation synthesis.
- Experiment implementation or refactoring.
- Production runs and output regeneration.
- Figure/table generation for the thesis.
- Manuscript drafting in the nested LaTeX repository.
- Large exploratory changes that may not be kept.

Do not split for:

- Single-paper reading.
- Small script edits.
- One-off result interpretation.
- Minor prose revisions.
- Lightweight checks that do not modify source or outputs.

## Current Risks And Open Questions

- No `renv.lock` or formal dependency lockfile exists yet.
- Some scripts use absolute paths; portability should improve gradually when touched.


## Next Checkpoint

Before the next major thesis-writing push:

1. Identify the current primary chapter 4 method variant. -> C02
2. List the simulation settings that should appear in the final thesis.
3. Map each existing figure/table candidate to the script and output file that generated it. -> Skill: runbook. 
4. Fill at least five key papers into the literature matrix. -> DONE
5. Decide whether to create `renv.lock` now or after the next experiment round.
