# Handoff brief: Experiment 4 (detectability frontier + decision relevance) and its Chapter-3 integration

Written 2026-07-12 as the carry-over context for a new session. Everything below is established,
reviewed, or pre-registered — not speculation. Sources are named so claims can be re-verified.

## 1. Where the screening test stands (Experiments 1–5, all durable)

- **Frozen test**: pairwise C02 tail-asymmetry counts at q = 0.6, z = ell/se, `T_chi2 = sum z^2`
  over 36 pairs (d = 9), pivotal calibration (canonical null: ordinary-t nu=5, equicorr rho=0.7,
  M = 2000/N), operating threshold = the nominal-0.05 quantile. Worst-case size 0.076–0.082 over
  the full 48-cell null grid. Spec: `formal_test_goal.md`; decision log: `task.md`.
- **Power** (alt_reference: d=9, nu0=(2,5,8,15), equicorr): 0.26 / 0.51 / 0.87 at
  N = 200/500/1000, rho=0.7. Target beta>=0.90 at N=500 NOT met. `alt_no_low_nu` (8,8,12,15) and
  `alt_small_gap` (5,6,7,8) sit at the size floor at every N. Data: `results/exp3_power.csv`.
- **Aggregation is ruled out as the binding constraint** (Exp 3): 7 scalarizations (top-K,
  signed rowsum, |rho|-weighted, Mahalanobis) all within noise of T_chi2; Mahalanobis much worse.
- **Standardization is ruled out** (Exp 5 autopsy): analytic SE is essentially exact
  (bootstrap/analytic ratio 1.00–1.01). Failure modes: signal-limited + pair dilution — only
  nu=2-involving pairs carry signal (pair-level AUC 0.71–0.75 at N=500, ~0.50 elsewhere).
- **Null is compactly `T_chi2 ~ 1.9 * chi2(18)`** by moment matching, thresholds within ±1.7%
  (`results/exp5b_chisq_approx.csv`). Note nu_eff and constants are d=9 quantities — they do NOT
  transfer to d=6.
- Remaining signal-side levers (deferred, each needs a new contract): multi-q / depth-weighted
  asymmetry profile (Exp 6, separately planned), continuous-weight primitives, oracle-LRT ceiling.

## 2. Experiment 4 design — as revised by the four-watchpoint pre-registration review

Purpose: (A) a detectability frontier — power of the calibrated screen over a 2-group
(nu1, nu2) sweep; (B) decision relevance — the cost of using a fitted ordinary-t when the truth
is grouped-t, per cell; deliverable is the (power, cost) overlay.

Grid (shared by A and B): 2-group grouped-t, **d = 6, balanced 3v3** (Chapter-3-consistent),
nu1 in {2,3,4,5,8} x nu2 in {3,5,8,12,15,25} with nu2 > nu1, equicorr rho in {0.3,0.5,0.7},
N in {500,1000} (+200 for headline cells), R = 500, seed-pinned (new BASE, per-dataset seeds).

**Blocking revisions from the review (must be in the contract):**
1. **Fresh pivotal calibration at d = 6** (the d=9 thresholds and the 1.9*chi2(18) constants are
   meaningless at 15 pairs) + a targeted size spot-grid at d=6 (Gaussian + t nu in {2,15} x ~3
   scale designs x N, R = 1000) BEFORE interpreting any power cell.
2. **Cost axis at pseudo-true/population level, not per-sample fits**: fit the ordinary-t to the
   population (huge fixed sample or 1-D KL minimization for nu*, Kendall inversion for Sigma*);
   compute Delta-VaR/Delta-ES at 0.99 from 1e5–1e6 draws with common random numbers and pinned
   nvmix seeds; margins fixed and stated (cost claim is conditional on the margin family). Do NOT
   reuse Chapter 3 Appendix A's n=1000 ES machinery — its MC error is the size of the effect.
3. **Pre-register a materiality threshold** for "harmless" (e.g. relative ES error > x%) before
   any data are seen; otherwise the overlay permits post-hoc line-drawing.
4. **Claim framing**: characterize the (power, cost) map and report missed-and-harmful cells
   honestly. The slogan "misses only what's harmless" is a possible outcome, NOT the deliverable —
   it is already threatened at low rho: screen signal is proportional to |rho| but tail-risk
   discrepancy is not (t retains tail dependence at rho=0), so alt_reference at rho=0.3
   (power 0.07/0.16 at N=500/1000) may be missed-and-harmful.
5. **AR1_0.75 slice mandatory** for at least one N (equicorr-only is the most favorable
   configuration and overstates power); add the 1_vs_5 partition for one rho slice or scope all
   frontier statements to "balanced partitions"; state that positive-dependence scope applies
   (NWSE branch unexercised) or add one signed_alpha slice.
6. **Joint-tail event must be estimable**: per-group or per-pair exceedance probabilities, not
   P(all 6 > 0.99) (~1e-7, RQMC error uncontrolled). Verify density/CDF evaluation SE per cell;
   `nvmix::dgStudentcopula` is RQMC-stochastic — pin seeds, check evaluation noise << per-cell KL.
7. Never mix d=9 power numbers with d=6 cost numbers in one figure panel; every frontier
   statement carries the (d=6, balanced 3v3, scale design) qualifier.

## 3. Chapter-3 integration (the Gaussian vs t vs grouped-t story)

Chapter 3 (`/Users/wei/Desktop/Graduation/Report/ch3_tail_diagnostics_report.pdf`; underlying
data `scripts/chapter3/data/ch3_pilot_results.rds`, seed 260826, reps 20) established, at d=6:
- **BIC/AIC/LRT fail exactly at t vs grouped-t** (GTC overfits ordinary-t; BIC selects GTC for
  100% of ordinary-t data by N=1000). Gaussian separation is easy.
- **Tail chi(u)/chibar(u) diagnostics at u in {0.85, 0.90, 0.95} separate families visibly** —
  within-thesis evidence that the tail signal grows with depth (motivates Exp 6's multi-q, and
  shows Chapter 3 itself already looked deeper than v4's q=0.6).
- **CvM exchangeability has essentially no power** for between-group heterogeneity (0–1.2%
  rejection even at N=1000) — the gap the Chapter-4 screen fills.
- Scenario grid to stay consistent with: scale in {AR1_0.75, equi_-0.15, equi_0.7,
  signed_alpha_0.5}; partitions {balanced_3v3, 1_vs_5, 2_vs_4}; dof (2,8) and (8,15).
- Appendix A VaR/ES (N=1000, level 0.99): fitted on GTC data — GTC 1.510, Gaussian 1.427
  (underestimates ~5.5%), t 1.541 (overestimates ~2%). Direction useful; precision NOT (see
  revision 2 above).

**Narrative bridge for the thesis**: Chapter 3 shows likelihood criteria overfit and CvM is
blind to grouped structure; Chapter 4's screen is the sensitive, size-controlled replacement;
Experiment 4 quantifies exactly where it works (frontier) and what failing to detect costs
(relevance), on a grid deliberately matched to Chapter 3's scenarios.

## 4. Bundling competitor tests into the Exp 4 simulation loop — decided rationale

Run the cheap Chapter-3 diagnostics on the SAME simulated datasets (paired comparison, common
random numbers — kills the Exp-2 "not apples-to-apples" caveat):
- Include: CvM exchangeability per pair + BH (ch3 timing 0.03–0.81 s/dataset at d=6), tail
  chi(u)/chibar(u) summaries (~0.2 s), and of course T_chi2 (0.004–0.022 s).
- Exclude from the per-dataset loop: likelihood/BIC fitting (1.6–8.3 s/dataset — 100–1000x; use
  a small cell subset or pseudo-true level only).
- Budget: ~100–150k datasets x ~0.3–1 s => ~8–25 CPU-hours, a few hours wall-time. Acceptable.
- Pre-register: (a) a DATASET-level CvM decision rule (e.g. any BH-adjusted p < 0.05) and measure
  its dataset-level size on the same grid's matched H0 draws; (b) one wide per-dataset raw CSV
  (`exp3_shootout_raw.csv` pattern) so all thresholds are applied post hoc.

## 5. Open decisions for the new session

1. Materiality threshold value for "harmless" (suggest anchoring to a capital/ES-error argument,
   e.g. 5% relative ES at 0.99 — to be justified, not assumed).
2. Margin family for the VaR/ES cost (Gaussian margins mute the cost; heavy t margins amplify;
   must be fixed and stated).
3. Whether to include the oracle-LRT ceiling now (deferred twice; reviewer strongly recommends —
   it is the only way to make a second signal-side failure interpretable, few CPU-hours via
   `nvmix::fitgStudentcopula` + `Script/Functions/AIC_BIC_LRtest_gtCopula.R`).
4. Exact dataset-level CvM decision rule and whether to also bundle the Gaussian-residual screen
   (ch3 §2.4) for the three-family story (Gaussian vs t vs gt), since Exp 4's grid has both
   Gaussian-adjacent (high nu) and t cells anyway.
5. Whether Exp 4 power cells also evaluate the Exp-6 winner later (design the raw CSV wide so
   re-scoring needs no re-simulation).

## 6. Key file map

- Spec/contracts: `scripts/chapter4/v4_GTCScreening/{formal_test_goal.md, experiment3_contract.md}`
- Decision log: `scripts/chapter4/v4_GTCScreening/task.md` (Exp 3/5 entries at the end)
- Library: `scripts/chapter4/v4_GTCScreening/R/gtc_screening_lib.R` (per-pair z accessible;
  v2 aggregates; unit tests in `tests/test_exp3_stats.R`)
- Results: `scripts/chapter4/v4_GTCScreening/results/exp3_*.csv, exp5_*.csv, exp5b_chisq_approx.csv`
- Runner templates (seed-pinned, smoke/full, gates): `run_exp3_stats_shootout.R`
- Theoretical integrator (needed if Exp 6 is discussed): `Script/chapter4/AR3/compute_C02_V07_V04_theoretical.R`
  — WARNING: q hardcoded as global; checkpoint key omits q (silent-reuse bug if swept naively).
- Chapter 3: PDF above; data `scripts/chapter3/data/ch3_pilot_results.rds`; report HTML
  `scripts/chapter3/ch3_smoke_tail_reportv3.html`.
- Report with Exp 1–5 sections: `scripts/chapter4/v4_GTCScreening/report/v4_screening_report.Rmd`.
