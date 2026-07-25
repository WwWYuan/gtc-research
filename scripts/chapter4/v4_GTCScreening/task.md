# v4 GTC Screening — durable task ledger

Durable, version-controlled status for the screening-test line of work. Agents (Codex or Claude
Code) mirror gate outcomes and decisions here — never leave a decision only in session-scoped task
state. See `low token rule for CC.md` §4.

## Specs

- `formal_test_goal.md` — frozen formal test definition. NWSE fixed to `nwse_new` (2026-07-05).
- `experiment1_contract.md` — size & null calibration.
- `experiment2_contract.md` — power, statistic freeze, scope, CvM head-to-head, report.
- `feasibility_report.md` — prior no-bootstrap feasibility (oracle threshold): reachable at N≥1000.

## Decisions log

- 2026-07-05 — Repositioned goal frozen: screening test (detect grouped-t presence), not structure
  recovery. Metric binary with gtc-vs-t and gtc-vs-Gaussian reported separately.
- 2026-07-05 — H0 = tail-index homogeneity (not radial symmetry). Robust to scale matrix.
- 2026-07-05 — NWSE version fixed to `nwse_new` (triangular). Rectangular NWSE deprecated.
- 2026-07-05 — Coordinate-permutation null rejected (degenerate for symmetric aggregates);
  calibration is parametric-bootstrap-under-fitted-H0, with a pivotal shortcut to be validated.
- 2026-07-06 — Design-grid fix (user-approved): `experiment1_contract.md`'s equicorrelation
  ρ=-0.5 at d=9 is not PSD (valid range ρ > -1/(d-1) = -0.125 for d=9). Substituted the nearest
  feasible boundary value ρ=-0.12 for that cell. See `run_exp1_size.R` header comment.
- 2026-07-06 — Exp 1 Stage 1A (pivotal calibration) result: only `(C02, T_chi2)` is size-valid,
  and only if operated at the *conservative* nominal-5% pivotal quantile (not the nominal-10%
  one) as the threshold — worst-case actual size across the full grid is then 0.076 (meets the
  ≤0.10 target, misses the ≤0.05 preferred bar). `T_sum_C01` and `T_sum_C02` are NOT size-valid
  under any pivotal threshold (worst-case 0.453 / 0.141). Failure mode is scale-driven, not
  ν-driven: size inflates monotonically with equicorrelation ρ (worst at ρ=0.9 and `ar1_075`),
  roughly uniformly across ν including Gaussian — contradicts the "expected stress point ν=2"
  guess in `experiment1_contract.md`; the real stress point is the canonical calibration model's
  ρ=0.7 not matching the tested ρ. Because G1's target bar is met by `(C02,T_chi2)` via this
  threshold choice, Stage 1B (parametric-bootstrap / `T_zsum`) was **not** triggered — deferred to
  Experiment 2 if power at that conservative threshold proves inadequate, or if the ≤0.05
  preferred bar is later required.

- 2026-07-12 — `formal_test_goal.md` §7 power requirement restratified by N (supersedes the
  β≥0.90@n=200 target, which Exp 2/3 showed to be information-limited): N=200 descriptive only;
  N=500 requirement conditional on the oracle-LRT ceiling experiment (kill criterion: ceiling
  < 0.90 ⇒ stop all statistic iteration, freeze the N=1000 boundary); N≥1000 operating regime
  with β ≥ 0.85 at ρ ≥ 0.7 and both errors ≤ 0.10. Size status recorded as met-at-target (0.076).

## Gates (update as reached)

- [x] G0  `nwse_new` empirical counts implemented + unit-tested vs theoretical grid. PASS
      (2026-07-06): 92/92 sampled negative-rho rows match within 6x analytic SE at
      N_mc=300000. See `results/exp1_nwse_unittest.csv`, `run_nwse_unittest.R`.
- [x] G1  Exp 1: calibration route chosen; worst-case size ≤ 0.10 (≤ 0.05?) recorded. PASS at
      target level only, for one combo (2026-07-06):
      - **Calibration route chosen: (B) precomputed pivotal**, one reference of M=2000 per N at
        the canonical null model (ordinary-t, ν=5, equicorr ρ=0.7), reused across the whole grid.
        Operating threshold = the reference's **nominal-5% (95th-pct) quantile**, not the
        nominal-10% one (see decision log above for why).
      - **Worst-case size @ target (≤0.10): 0.076**, achieved by `(distance=C02, statistic=T_chi2)`
        only. Full grid = Gaussian + ordinary-t (ν∈{2,3,5,8,15}) × 8 scale designs (6 equicorr
        incl. substituted ρ=-0.12, `signed_factor_050`, `ar1_075`) × N∈{200,500,1000}, R=1000/cell.
      - **Worst-case size @ preferred (≤0.05): NOT met** (0.076 > 0.05) by any combo tested.
      - **Size-valid (distance, statistic): only `(C02, T_chi2)`**, and only at the conservative
        threshold above. `(C01, T_sum)` worst=0.453 and `(C02, T_sum)` worst=0.141 are not
        size-valid under the pivotal route at any tested threshold.
      - Outputs: `results/exp1_size_pivotal.csv` (864 rows), `results/exp1_timing.csv` (9 rows).
        No `results/exp1_size_targeted.csv` — Stage 1B not triggered (see decision log).
- [x] G2  Exp 2: statistic frozen. PASS (2026-07-06, with an honest power shortfall — see below).
      - **Frozen triple: `(distance=C02, statistic=T_chi2, B=N/A)`.** Operating threshold = Exp1's
        pivotal route, nominal-alpha=0.05 tau per N (`results/exp1_size_pivotal.csv`); this is the
        threshold that gives real worst-case size 0.076 (the one Exp1 G1 selected).
      - Stage A power grid: `results/exp2_power.csv` (90 rows; `alt_reference` ρ∈{0.3,0.5,0.7},
        `alt_no_low_nu` ρ=0.7, `alt_small_gap` ρ=0.7, N∈{200,500,1000}, R=500, all 3 analytic
        statistics + AUC companion).
      - `T_chi2_C02` power on `alt_reference` (favorable, ν0=(2,5,8,15)): ρ=0.7 → 0.200 (N=200),
        0.576 (N=500), 0.872 (N=1000); ρ=0.5 → 0.118/0.236/0.430; ρ=0.3 → 0.024/0.090/0.156.
        **β≥0.90 at n=200 target is NOT met, even for the most favorable cell** (Acceptance Gate 4
        negative outcome — recorded, not tuned around). N=1000,ρ=0.7 comes close (0.872).
      - `alt_no_low_nu` and `alt_small_gap` power stays at the false-positive floor (~0.05-0.08)
        across all N — confirms the anticipated scope boundary (no power without a low-ν group or
        with only a small ν-gap), not a bug.
      - `T_sum_C01`/`T_sum_C02` power tracks `T_chi2_C02` almost exactly on every cell — the n=200
        underpowering is common to all three analytic statistics, not specific to the size-valid
        one. C01 stays disqualified by Exp1's size gate regardless of power (worst-case size 0.453).
      - **T_zsum escalation (user-approved 2026-07-06, given the underpowering above).** Since Exp1
        Stage 1B was never triggered, T_zsum had no existing calibration or size check. Built one:
        `run_exp1b_tzsum.R` — pivotal calibration (M=1000/cell) at N∈{200,500,1000}×B∈{100,200}
        (`results/exp1b_tzsum_calibration.csv`), then a size spot-check on 6 of Exp1's known worst
        stress cells (high-ρ equicorr, ar1_075, mixed scale, ν=2, negative-ρ) at R=300
        (`results/exp1_size_targeted.csv`). **Worst-case spot-check size at the nominal-0.05
        threshold: 0.067 (B=100) / 0.067 (B=200)** — plausibly size-valid, comparable to
        `T_chi2_C02`'s 0.076, though only spot-checked (6 cells) vs `T_chi2_C02`'s full 48-cell
        grid. Nominal-0.10 threshold again fails (worst 0.137-0.153), same inversion pattern as Exp1.
      - **T_zsum power** (`run_exp2_stageB_tzsum.R`, `results/exp2_power_tzsum.csv`,
        `alt_reference`, R=500): vs `T_chi2_C02` at matching cells (B=200):
        ρ=0.3,N=200: 0.050 vs 0.024 · ρ=0.3,N=500: 0.090 vs 0.090 · ρ=0.5,N=200: 0.102 vs 0.118 ·
        ρ=0.5,N=500: 0.226 vs 0.236 · ρ=0.7,N=200: 0.234 vs 0.200 · ρ=0.7,N=500: 0.528 vs 0.576.
        **No decisive power improvement** — 3/6 cells favor `T_zsum`, 3/6 favor `T_chi2_C02`, all
        differences within Monte Carlo noise (R=500 binomial SE ≈ 0.018-0.022). Bootstrap SE does
        not fix the underpowering at n=200.
      - **B-sensitivity (Stage B)**: B=100 vs B=200 differ by up to 0.066 (ρ=0.7,N=200: 0.168 vs
        0.234, ~2.6 SE — the one notable gap); other cells agree within ~0.01-0.02. Not conclusive
        that B=100 suffices; if `T_zsum` were ever adopted, use B=200.
      - **Freeze rationale**: `T_zsum` costs ~200x more per dataset than `T_chi2_C02`
        (`exp1b_tzsum_calibration.csv` sec_per_dataset: 0.013-0.094s vs
        `exp1_timing.csv`'s ~0.0035-0.022s) and its size-validity rests on a 6-cell spot-check, not
        the full grid, for no measurable power gain. **Kept `(C02, T_chi2, B=N/A)` as frozen.**
      - **Bottom line for Stage C**: the frozen test does not meet β≥0.90 at n=200 for any
        alternative tested; it reaches ~0.87-0.90 by n=500-1000 at ρ≥0.7 with a low-ν group present,
        and has essentially no power without a low-ν group or with only a small ν-gap. This is the
        honest scope to report, not a design failure to fix reactively.
- [x] G3  Report: all six sections; CvM head-to-head done; mirrored to THESIS_STATE.md. PASS
      (2026-07-06): `report/v4_screening_report.Rmd` + knitted `.html` written by a read-only
      Stage-C subagent (zero new simulation). Contains, in the order required by
      `experiment2_contract.md` Stage C: (1) Frozen statistic — `(C02, T_chi2, B=N/A)`, with the
      C01-size-disqualification and the T_zsum-no-decisive-gain justification, both with tables
      recomputed live from `exp1_size_pivotal.csv` and `exp2_power.csv`/`exp2_power_tzsum.csv`;
      (2) Calibrated threshold & worst-case size — full grid table from `exp1_size_pivotal.csv`
      (worst-case 0.076 at the nominal-0.05 operating threshold, 0.144 at nominal-0.10), by-scale
      breakdown showing the ρ=0.9/ar1_075 stress points, negative-ρ cell table, and the
      `exp1_nwse_unittest.csv` 92/92 pass-rate provenance note; (3) Power curves — plot + table
      from `exp2_power.csv` for `alt_reference` across N/ρ, explicit "β≥0.90 not met anywhere"
      statement; (4) Calibration procedure resolution — pivotal-route recap, stress-point analysis,
      and an explicit note that Stage 1B parametric-bootstrap-vs-pivotal was never triggered for
      `(C02,T_chi2)` because the pivotal route already passed, distinguished from the *unrelated*
      `T_zsum` spot-check in `exp1_size_targeted.csv` (6 cells only, correctly flagged as
      less-rigorous than the full grid); (5) Head-to-head vs CvM — extracted
      `ch3_smoke_tail_reportv3.html` Section 5's pairwise BH-adjusted log-ratio exchangeability
      test verbatim, cross-verified by recomputing its exact summary table from the underlying
      `scripts/chapter3/data/ch3_pilot_results.rds` (config match confirmed: seed 260826, n=200/
      500/1000, reps=20, generated_at 2026-06-30 10:15:08 — matches the HTML's own Test
      Configuration section), with an explicit note that `ch3_cvm_exchangeability.rds` and
      `ch3_smoke_results.rds` were checked but are different/stale runs and were NOT used; size
      and power (GTC between-group rate) tables plus a runtime comparison against
      `exp1_timing.csv`, with an explicit caveat that pairwise vs. whole-dataset decisions and
      d=6-vs-d=9 designs are not strictly apples-to-apples; (6) Preliminary scope/robustness map —
      `alt_no_low_nu`/`alt_small_gap` power-floor table + plot from `exp2_power.csv`, framed
      explicitly as the honest scope boundary anticipated by `formal_test_goal.md` §7, not a bug.
      Every numeric claim in the report traces to a cell in one of `exp1_size_pivotal.csv`,
      `exp1_timing.csv`, `exp1_nwse_unittest.csv`, `exp2_power.csv`, `exp1b_tzsum_calibration.csv`,
      `exp1_size_targeted.csv`, `exp2_power_tzsum.csv`, or a live extract/recomputation from the
      CvM HTML/rds — no invented or independently-rounded numbers. Knit succeeded via
      `rmarkdown::render()` with no errors (one benign `setwd()`-restoration informational
      warning from the shared `find_root()`/`setwd()` house-style pattern, consistent with
      `run_exp1_size.R`'s own root-finding convention). Mirrored to `THESIS_STATE.md` (Experiment
      Log new row + Claim-Evidence Matrix new row).

## Experiment 3 — aggregation-statistic shootout (experiment3_contract.md, 2026-07-09)

Context: user-approved power-improvement round. Revised target: β ≥ 0.90 at N = 500 on
alt_reference ρ ∈ {0.5, 0.7} (supersedes the n=200 target). q/a/B stay frozen; the sanctioned
lever was a new scalarization of the per-pair z scores. Oracle-LRT benchmark and q re-opening
explicitly deferred by user decision. New in Exp 3: pinned per-dataset seed scheme (BASE
20260709) and the full M=2000 pivotal null samples persisted (exp3_null_reference.csv).

- [x] G3-A AUC gate (exp3_shootout_auc.csv, R=500/hypothesis, paired-bootstrap SE): only
      **T_rowsum advanced** (ΔAUC +0.013 ± 0.004 at ρ=0.5 N=1000; no regression elsewhere).
      T_top1/4/8/16 all ≤ T_chi2 (max-type statistics lose, consistent with the pre-registered
      Stage-0 prior from smoke_detection_auc_allstats.csv — the signal is not ultra-sparse);
      T_wchi2 marginally negative; **T_mahal much worse** (ΔAUC −0.08 to −0.14: decorrelating by
      the null covariance destroys the signal alignment along the leading dependence directions).
- [x] G3-B size gate (exp3_size_pivotal.csv, full 48-cell grid × 3 N, R=1000): T_rowsum worst-case
      size 0.098 at the nominal-0.05 threshold (PASS ≤ 0.10); T_chi2_C02 re-validated at 0.082
      (Exp-1 cross-check: τ_0.05 = 55.35/57.94/57.32 vs Exp-1 55.73/57.76/58.02, within MC error).
      Nominal-0.10 thresholds fail for both (0.157 / 0.126) — the Exp-1 threshold-label inversion
      reproduces under the new seed scheme.
- [x] G3-C power gate (exp3_power.csv): **NOT MET.** Best β at N=500 primary cells = 0.530
      (T_rowsum, ρ=0.7; T_chi2 0.510 — indistinguishable). At N=1000: 0.870 vs 0.876. Collapsed
      alternatives (alt_no_low_nu, alt_small_gap) stay at the size floor for every candidate.
      **Contract outcome 3: (C02, T_chi2, B=N/A) stays frozen; thesis boundary moves to N=1000;**
      aggregation is NOT the binding constraint — the per-pair scores themselves are
      information-limited. Deferred signal-side levers (q re-opening, continuous-weight
      primitives, oracle-LRT ceiling) are the recorded next step, each needing a new contract.

## Experiment 5 — T_zsum autopsy + scaled-χ² calibration (2026-07-09)

- [x] Exp 5 pair-level autopsy (exp5_tzsum_autopsy_pairs.csv / _aggregate.csv; alt_reference
      ρ=0.7, N ∈ {200,500}, matched null ν=8, R=100, B=200): verdict **signal-limited + pair
      dilution**. Bootstrap SD ≡ analytic SE (ratio 1.00–1.01 in every pair class → no SE
      inflation), ell_boot_bias ≈ 0 (no shrinkage), null q95 thresholds equal (no threshold
      inflation). Only the 14 ν=2-involving pairs carry signal (pair AUC 0.71–0.75 at N=500,
      0.56–0.61 at N=200); the other 22 pairs are noise. Confirms the Exp-2 rejection of T_zsum
      and explains why Exp-3 aggregation variants could not help either.
- [x] Exp 5b scaled-χ² null approximation (exp5b_chisq_approx.csv, from exp3_null_reference.csv):
      T ≈ c·χ²(ν_eff) by moment matching reproduces every empirical pivotal threshold within
      ±1.7% (rejection rates on matched-H0 data equal to 3rd decimal). For T_chi2_C02:
      ν_eff ≈ 18, c ≈ 1.9, stable across N — i.e. mean ≈ 36 as for χ²(36), but pair-score
      dependence halves the effective df and doubles the scale. Usable as the theoretical
      calibration line (still requires the one-off null-moment estimate; grid re-validation
      unchanged).

## Status note (2026-07-20) — `exp4_handoff.md` is gone, Exp 4/6 as pre-registered were not run

`exp4_handoff.md` (the four-watchpoint-reviewed Exp 4 frontier+decision-relevance design, written
2026-07-12, recorded in the `exp4-handoff-brief` memory) was **deleted** in commit `b138fac`
("add oracle ceiling experiment workflow") and never folded into this file. Its content survives
only at `git show f3da5a4:scripts/chapter4/v4_GTCScreening/exp4_handoff.md`.
`experiment4_frontier_contract.md`'s dependency line pointed at it; removed 2026-07-20 (user
decision: not needed) — the contract now depends only on `oracle_ceiling_contract.md` and the
frozen Exp. 1-5 result.
Neither the pre-registered Exp 4 (frontier + decision relevance) nor the pre-registered Exp 6
(multi-q profile, GO/NO-GO theory gate needing ~2.5x information ratio) has been run under those
names. What *was* run instead (below) is the oracle-ceiling kill-criterion check those experiments
were gated behind, plus five follow-on explorations that grew out of it — narrower and
differently-scoped than the original Exp 4/6 designs.

## Oracle ceiling + follow-on exploration (`oracle_azure_results_20260713/`, 2026-07-13 to 2026-07-18)

Context: the 2026-07-12 kill criterion (oracle ceiling < 0.90 at N=500 stops all statistic
iteration and freezes the N=1000 boundary) required an oracle-LRT run before any further statistic
work. O1 (fixed/Kendall's-tau-scale oracle) and O2-KL (joint ν/ρ KL-minimizing oracle) ran on
Azure; five follow-on sub-experiments used the resulting checkpoints. Raw per-dataset score
matrices and resume chunks/states/checkpoints (~600MB) are gitignored as regenerable from the
scripts + pinned seeds; only summary/gate CSVs and reports are version-controlled.

- [x] Oracle ceiling: kill criterion **NOT triggered**. PASS (2026-07-13). At N=500,
      (ν1,ν2)=(2,8): `O1_fixed`/`O2_tau`/`O2_KL` power = **1.000 [0.996,1]** at both ρ=0.3 and
      ρ=0.7 — far above the 0.90 kill threshold (verified directly against
      `final/oracle_ceilings.csv`). Frozen `T_chi2_C02`: 0.101 (ρ=0.3) / 0.529 (ρ=0.7).
      `T_between_C02` (true-partition oracle diagnostic): 0.135 / 0.657. `O3_count_pseudo_lr`
      (q=.60, count-oracle): 0.274 / 0.813. **Reframes the binding constraint: not information
      content (ample), but the practical statistic's ability to extract it.** Outputs:
      `final/oracle_ceilings.csv`, `o1/`, `o2/`, `oracle_ceiling_report.{Rmd,html}`.
- [x] O3(q=.60) occupancy/directional decomposition: PASS (2026-07-13/17, deterministic
      reanalysis of O1 datasets, no new Monte Carlo). Full production reconstructed all 40,000
      eligible datasets across 400/400 atomic checkpoints (~380s wall, 4 workers, zero invalid
      checkpoints on restart); max saved-vs-rebuilt score error 5.68e-14. 760,000 pair-component
      rows, 72 component calibrations, 72 operating-characteristic rows, 48 paired power
      contrasts. Feeds the "information-loss ladder" section of `oracle_ceiling_report.Rmd`. Own
      ledger: `oracle_azure_results_20260713/o3-decomposition/task.md`.
- [x] Multi-Q O3 (q∈{.60,.75,.80}, joint-calibrated max-of-p-values): **FAIL —
      `FAIL_NO_MATERIAL_GAIN_OVER_BEST_SINGLE_Q`** (2026-07-16, re-run 2026-07-17 with identical
      verdict — reproducibility check, not a new result). Primary strict-QC cells
      `(2,8)`×ρ∈{.3,.7}×N∈{500,1000}: validation size and split-half threshold stability both
      PASS; only 2/4 cells show a significant paired gain over the best single q (+0.033
      [0.012,0.047] at ρ=.7,N=500; +0.013 [0.005,0.019] at ρ=.7,N=1000), the other 2 are
      *negative* (−0.028, −0.019 at ρ=.3); **0/4 reach the pre-registered +0.10 material-gain
      bar**; fresh-seed confirmatory gate FAILs. q=.80 alone already captures most of the ρ=.3
      signal (56%/54% of adaptive rejections). Exploratory upper-bound analysis only (reuses
      existing H1 replicates; O3 itself uses oracle group/DGP-count probabilities, not a
      practical screening statistic). **Conclusion: count-region representation, not
      q-selection, is the more likely bottleneck** — do not launch a fresh-seed adaptive Multi-Q
      O3 experiment on this basis. Own doc: `oracle_azure_results_20260713/multi-Q/README.md`.
- [x] Targeted numerical-QC refinement, O1 `family_id=3`, (ν1,ν2)=(5,8), ρ=0.3,
      `pseudo_seed_id=5`: PASS (2026-07-14). This cell originally failed the strict 0.10
      noise/gap QC gate on 2 seeds; six deterministic seed-pair density-noise estimates at Sobol
      tolerances .0005/.00025 show both `O1_fixed` and `O2_tau` now pass the *unchanged* strict
      0.10 gate at both tolerances. Does **not** create the missing O1 grid cells 5/6 — the
      design grid stays incomplete. Folded into `oracle_ceiling_report.Rmd` as a "Targeted QC
      update" callout. Own doc: `oracle_azure_results_20260713/qc_refinement_58_rho03/README.md`.
- [x] Cross-fitted directional-weighting transfer (new experiment line, frozen 2026-07-18):
      **PASS**, all 4 pre-registered SPEC.md gate conditions met. Question: can a directional
      template learned from an *external* donor ρ recover target-specific directional power
      without target-family H1 information? Primary candidate `CF_LINEAR` (q=.60,
      leave-one-rho-out) vs. baseline `T_chi2_C02`, strict `(2,8)` cells, 20,000-dataset pilot.
      Size valid (.046-.054, gate ≤.08 with 95% CI containing .05). Low-ρ paired gain **+.222
      [+.193,+.252] (N=500)** / **+.295 [+.264,+.326] (N=1000)** — both clear the ≥+.10 gate with
      CI lower bound > 0. High-ρ gains +.321/+.130, no loss >.05. Median oracle-headroom recovery
      **1.038** (gate ≥.50). Independent main-agent recomputation from `results/raw_scores.csv`
      exactly reproduced all four published cells. **Explicitly scoped as a detection-power
      result only — not unknown-partition/structure-recovery evidence.** Next step flagged (not
      started): a separately calibrated partition/orientation scan before any structure-recovery
      claim. Own ledger: `oracle_azure_results_20260713/cross-fitted-directional-weighting/{SPEC.md,task.md}`.
- [ ] `exchEVTest(CFG)` positive-correlation smoke test: **handoff only, not a gate result.**
      Windows machine, 2026-07-17, 12 reps/scenario (ρ=0.7, N=500, null ordinary-t df=5 vs. alt
      grouped-t df=c(2,8)): 0/12 rejections under null, 3/12 (0.25) under the alternative —
      "preliminary directional separation only," explicitly *not* a size/power estimate (n=12 is
      a smoke, not a pilot). All 24 smoke units pass durability/validation checks
      (`FINAL_VALIDATION=PASS`). Recommendation is `PROPOSE PILOT`, but the handoff explicitly
      states this **does not authorize a pilot** — needs explicit approval before any further
      run. Own doc: `oracle_azure_results_20260713/exchEVTest_CFG_smoke_cfg_smoke_20260717T143124/HANDOFF.md`.

**Bottom line for the thesis narrative**: the oracle-LRT ceiling is essentially saturated
(power≈1.0) at N=500 for the (2,8) design, so the honest Chapter 4 story is not "there isn't
enough information" but "the frozen cheap statistic (`T_chi2_C02`) extracts only a fraction of
available information, and the two most-promising fixes tried so far diverge — adaptive
q-combination gives no material gain, while cross-fitted external-template directional weighting
gives a real, validated detection-power gain but is not yet a structure-recovery result." The
exchEVTest smoke is a separate, unauthorized-for-pilot side branch. Still open: whether/how to
resurrect a proper Exp 4 (frontier + decision relevance) design now that `exp4_handoff.md` is gone,
and whether the cross-fitted-weighting PASS result changes what that redesign should target.

## Experiment 7 — final-statistic shootout (contract frozen 2026-07-22)

Contract: `experiment7_final_statistic_contract.md` (pre-registered BEFORE any run; occupies
the Exp-6 "signal-side redesign" slot; adjudication rule always terminates in a frozen
statistic). Candidates: `T_chi2_C02` q∈{.60,.80} (baseline), `T_max` over Q={.60,.75,.80,.85,.90}
(jointly calibrated; the practical Multi-Q — its result is the fixed-q-vs-grid adviser evidence
table either way), `CF_LINEAR_prod` q∈{.60,.80} + `CF_LR_prod` q=.60 (donor template library,
analytic r0=1/2; CF_LR is the deployable analogue of the O3 count pseudo-LR), `T_EC` q∈{.60,.80}
(tail-weighted empirical-copula transpose contrast), `T_lambda` (Koike Delta_Lambda profile,
b∈{1.5,2,3}, k=ceil(0.2n) primary / ceil(sqrt(n)) sensitivity). Calibration: pseudo-true
nearest-t pivotal null per rho arm (O2_tau nu_hat 3.9369 @ rho .3, 4.3502 @ rho .7 — replaces
the Exp-1 nu=5 convention), M=2,000/(arm,N), type-8 95th pct; 20-cell x 2-N size grid R=1,000;
4 strict (2,8) power cells R=1,000 seed-paired; BASE=20260722.

- [x] **E7-S0 (2026-07-22): PASS.** Unit tests 11/11 (`tests/test_exp7_stats.R`): T_EC
      hand-computed micro-case + double-loop reference + exact zero on swap-augmented sample;
      T_lambda transpose invariance; CF identical to crossfit `candidate_scores()` at r0=1/2;
      T_max monotonicity; counts-profile ≡ `gtc_pairwise` at q=.60. Template library
      (`run_exp7_make_templates.R`, L=2e6/pair-type): 12/12 rows reconciled against archived
      `count_p1` (family_01/02) within tolerance. Between-pair theta: .0738/.1381 (donor rho .3,
      q .60/.80), .1631/.2547 (donor rho .7); within-pair theta ≈ 0 (|theta| ≤ .0034), matching
      the exchangeability argument. `results/exp7_templates.csv`.
- [x] **E7-S1 (2026-07-22): PASS.** Smoke (2 arms x N=500, M_cal=200, R=25/hypothesis):
      finite scores for all candidates; calibration self-check 30/30 statistics within
      3·binomial-SE of alpha=.05 on independent draws; sparse-count guard produced explicit
      verdicts — ALL q active at N=500 (mean median-M 27.9–277.5; the anticipated q=.85/.90
      trigger did NOT fire, folded regions are larger than the pre-S0 guess). Descriptive
      power (R=25, NOT evidence): CF_LINEAR_q60 .28/.96 (rho .3/.7) vs baseline T_chi2_q60
      .08/.36 — consistent with the pre-registered productionization predictions; CF_LR_q60
      matches CF_LINEAR; T_EC .08–.12 (below its prediction band so far); T_lambda .04–.08
      (dominated, as predicted); T_max .12/.72. Per-block pure timing (s/dataset, N=500):
      counts_5q .020, counts_q60_only .017, T_EC_q60 .095, T_EC_q80 .028, T_lambda .005.
      Outputs: `results/exp7_{thresholds,q_guard,selfcheck,null_reference,power,paired_gain,timing}_smoke.csv`,
      log `results/logs/exp7_smoke.log`.
- [ ] **E7-S2 pilot: MANUAL GATE — not run.** Predicted 60–75 min on 4 workers
      (≈56,000 datasets; T_EC dominates). Gate evidence: smoke timing above.
- [ ] **E7-S3 adjudication + freeze: pending pilot.**

Shared-spec note: the Chapter-3 corrected Gate-2 benchmark (exchTest N_mult=999 + BH,
per `experiment4_frontier_contract.md` §6.2) was implemented and smoke-verified the same day
(`scripts/chapter3/run_ch3_exch_benchmarks.R`, cache `ch3_exch_benchmarks_v2.rds`); its S0
found that `exchEVTest` cost is derivative-estimation-bound (≈3.34 s/pair at N_mult=499, NOT
linear in N_mult), cutting the pre-registered EV subset cost from ≈4 h to ≈45 min.
