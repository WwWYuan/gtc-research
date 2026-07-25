# Experiment 7 contract — final-statistic shootout (freeze the deployable screen)

Machine-actionable contract, written 2026-07-22, BEFORE any run. Depends on: Experiments 1–3
(frozen `(C02, T_chi2)` baseline), the oracle-ceiling program
(`oracle_azure_results_20260713/`: ceiling saturation, O3 decomposition, Multi-Q verdict), and
the cross-fitted directional-weighting exploratory PASS
(`oracle_azure_results_20260713/cross-fitted-directional-weighting/SPEC.md`).
Experiment 7 occupies the "signal-side redesign" slot that `experiment4_frontier_contract.md`
§7 reserved for Experiment 6; Exp 6 (multidepth GO/NO-GO) is superseded by this contract and
will not run under its own name.

## Objective

Select and **freeze the final deployable screening statistic** for grouped-t tail-heterogeneity
detection at d = 6. The adjudication rule below always terminates in a frozen statistic
(possibly the incumbent baseline with a documented limitation) — "no decision" is not an
allowed outcome.

Evidence base motivating the candidate set:

- Oracle ceiling: information is not binding (O1/O2 power = 1.000 [0.996, 1] at N = 500,
  (2,8), both ρ). The shortfall is statistic design.
- O3 decomposition: the loss ladder is discretization (q choice + A/B folding) and undirected
  χ² scalarization; directional information is 86.6–94.5% of count information; aggregation
  variants were already ruled out (Exp 3).
- Multi-Q: adaptive q-combination gives no material gain over the best single q
  (`FAIL_NO_MATERIAL_GAIN_OVER_BEST_SINGLE_Q`, 0/4 cells ≥ +0.10). q therefore enters this
  contract as a pre-registered *factor*, never as a data-adaptive choice within a dataset
  (except `T_max`, whose q-selection cost is paid by joint calibration).
- CF_LINEAR exploratory PASS: donor-template directional weighting recovered most of the
  directional headroom (+0.222/+0.295 low-ρ paired gain, median headroom recovery 1.038)
  using leave-one-rho-out templates. Its productionized form is candidate 3.

## Scope declarations (carried from the exploratory contracts, unchanged)

- Detection power only; no structure-recovery claim. Fixed variable ordering and the balanced
  layout `S0 = (1,1,1,2,2,2)` are part of the design. CF/T_EC "between-pair" forms depend on
  this orientation; an orientation-max secondary variant (statistic maximized over the 10
  balanced 3+3 orientations of 6 variables, jointly calibrated) is reported as a diagnostic,
  not a candidate.
- d = 6 throughout. The d = 9 thresholds and the 0.076 worst-case size of Exp 1 do NOT
  transfer (15 vs 36 pairs); all thresholds are freshly derived here.
- Primary evidence cells are the strict-QC (2,8) family only; (5,8)/(8,15) enter later via
  Exp 4's frontier, not this contract.

## Candidates (all pre-registered; all eligible to be frozen; seed-paired on common datasets)

z_ij = log((A_ij + ½)/(B_ij + ½)) / ŝ_ij with ŝ_ij = {1/(A_ij+½) + 1/(B_ij+½)}^{1/2};
A, B are the ρ-aware folded/NWSE directional counts at depth q (V07 regions); M_ij = A_ij + B_ij.

| # | Statistic | Definition | q factor | Role / pre-registered prediction |
|---|---|---|---|---|
| 1 | `T_chi2_C02` | Σ_{i<j} z_ij² | .60, .80 | Incumbent baseline. Prediction: q=.80 variant gains moderately at ρ=.3 (O3 depth profile), no material change at ρ=.7. |
| 2 | `T_max` | max_{q∈Q} T_chi2(q), Q = {.60, .75, .80, .85, .90}, jointly calibrated on the same null draws | grid | Practical Multi-Q. Prediction: tracks best single q, no ≥ +0.10 gain (oracle evidence). Deliverable either way: the fixed-q-vs-grid evidence table for the adviser decision. |
| 3 | `CF_LINEAR_prod` | Σ_{i<j} θ_donor,ij (A_ij − M_ij/2), θ_donor,ij = logit(r1_donor,ij) − logit(½) | .60, .80 | Productionized cross-fit. Prediction: if template transfer survives productionization, power ≈ 0.32/0.52 (ρ=.3, N=500/1000) and ≈ 0.85/0.99 (ρ=.7); if it collapses to baseline, that is recorded as a productionization failure — no tuning response. |
| 4 | `CF_LR_prod` | Σ_{i<j} [A_ij log(r_cf,ij/½) + (M_ij−A_ij) log((1−r_cf,ij)/½)], r_cf,ij = logistic(logit(½) + θ_donor,ij) | .60 | Deployable analogue of the O3 count pseudo-LR (oracle O3 itself needs true-DGP cell probabilities and is not deployable). Prediction: between CF_LINEAR and the O3 anchor. |
| 5 | `T_EC` | N · Σ_{between pairs} ∫_{D_q} {Ĉ_ij(u,v) − Ĉ_ij(v,u)}² dĈ_ij, D_q = [0,1−q]² ∪ [q,1]², evaluated at pseudo-observation points in D_q | .60, .80 | Attacks discretization loss (no A/B folding, no χ² scalarization). Prediction: lands between the baseline and the q=.80 O3 anchor (0.511/0.788 at ρ=.3, N=500/1000). All-pair variant recorded as diagnostic. |
| 6 | `T_Λ` | Σ_{between pairs} Σ_{b∈{1.5,2,3}} {Λ̂_ij(b,1/b) − Λ̂_ij(1/b,b)}², Λ̂(x,y) = (n/k) Ĉ_n(kx/n, ky/n) | k instead of q | Asymptotic-tail route (Koike–Kato–Hofert Δ_Λ). k = ⌈0.2n⌉ primary (the paper's practical real-data rule at comparable n≈1250); k = ⌈√n⌉ pre-registered sensitivity. b-grid uses antisymmetry Δ(1/b) = −Δ(b), Δ(1) = 0, so only b > 1 points enter. Prediction: dominated by the baseline at n ≤ 1000 (review assessment); included to document whether the limit-tail route is viable at thesis n. |

Sparse-count guard (pre-registered, mirrors the Multi-Q q=.95 eligibility rule): during
calibration, any q whose median M_ij < 5 at a given (ρ, N) is excluded from `T_max` at that
(ρ, N) and logged; single-q diagnostics T_chi2(.85), T_chi2(.90) are reported regardless.
q=.85/.90 at N = 500 are the anticipated triggers.

### CF template library (productionization; replaces oracle-archive inputs)

Donor DGP: canonical grouped-t, d = 6, (ν1, ν2) = (2, 8), balanced 3+3, equicorrelation
donor ρ ∈ {0.3, 0.7}. By exchangeability of the equicorrelation design, θ depends only on
pair type (within-low, within-high, between), so the library is 3 numbers × donor ρ × q,
computed by direct bivariate-margin Monte Carlo (L = 2×10⁶ draws per pair type) and stored in
`results/exp7_templates.csv`. Evaluation at target ρ = .3 uses the donor ρ = .7 template and
vice versa (the validated leave-one-rho-out geometry: donor/target cosine 0.983 at q=.60,
9/9 between-pair sign agreement). r0 = 1/2 analytically (exchangeable null; empirical check
r0 ∈ [0.495, 0.507] in the O1 family archive). Reconciliation gate: template r1 values must
match the archived `count_p1` matrices in
`oracle_azure_results_20260713/o1/families/family_0{1,2}.rds` within 3 Monte-Carlo SEs.
No target-family H1 information enters any candidate.

## Calibration (all numbers explicit)

- **Canonical null (corrected to nearest-t, per user decision):** pseudo-true ordinary-t at
  the tau-fixed scale, parameters from `oracle_azure_results_20260713/final/`
  `oracle_pseudotrue_parameters.csv` (O2_tau rows): **(ν = 3.9369, equicorr ρ = 0.3)** and
  **(ν = 4.3502, equicorr ρ = 0.7)**. This replaces the Exp-1 ν = 5 convention: it is the
  hardest (closest-to-alternative) null. Deployment note: in practice ν̂, ρ̂ would be estimated
  and the threshold drawn from the fitted null (the composite-null bootstrap path); the
  pseudo-true pivotal is the controlled pilot-stage approximation.
- **Thresholds:** for each (ρ, N) ∈ {0.3, 0.7} × {500, 1000}, M = 2,000 canonical-null
  datasets; each candidate's threshold = type-8 empirical 95th percentile of its 2,000 null
  scores, per (statistic, q, ρ, N). `T_max` takes the max over surviving q on the same draws
  before the quantile (joint calibration). Full null reference samples persisted
  (`results/exp7_null_reference.csv`), Exp-3 precedent.
- **Size validation grid:** 4 null families {Gaussian, t(ν=2), t(ν=5), t(ν=15)} × 5 scales
  {equi ρ=.3, equi ρ=.7, equi ρ=.9, AR1(0.75), signed_factor} = 20 cells, each ×
  N ∈ {500, 1000}, R = 1,000 datasets each (40,000 total). Worst-case size = max rejection
  over the 40 (cell, N) combinations (MC-SE at nominal .05 ≈ 0.007). Each null cell is scored
  against the threshold of its matching ρ arm (cells with ρ ∉ {.3,.7} scales use the ρ=.7 arm;
  recorded, not tuned).
- **Power cells:** GTC(2,8) balanced_3v3 × {ρ=.3, .7} × {N=500, 1000}, R = 1,000 per cell,
  all candidates scored on identical datasets (seed-paired).
- **Two operating points (Exp-4 §3 convention):** primary = the pseudo-true pivotal point
  above; for the winner only, a grid-safe 5% point (max 95th percentile across the 20
  calibration cells, verified on independent draws) is additionally reported for like-for-like
  oracle comparison.
- **Escalation:** composite-null parametric bootstrap with reranking (the review's
  gold standard) is triggered at the pilot→production gate ONLY if the winner's pivotal
  worst-case size lands in (0.10, 0.12].

## Seed scheme

`BASE = 20260722`, deterministic per dataset, independent of worker scheduling:

- Calibration, ρ-arm a ∈ {1,2}, N-index kN ∈ {1,2}, draw m: `BASE + 90000000 + a*10000000 + kN*1000000 + m`.
- Size grid, cell g (deterministic order), N-index kN, rep r: `BASE + 50000000 + g*100000 + kN*50000 + r`.
- Power, cell c ∈ {1..4}, rep r: `BASE + c*100000 + r`.
- Template MC, pair-type t ∈ {1,2,3}, donor-ρ index a, q-index kq: `BASE + 70000000 + t*100000 + a*10000 + kq`.
- Paired bootstrap: fixed seed `BASE`, 10,000 draws, deterministic.

## Adjudication rule (pre-registered; always terminates)

1. **Size gate:** candidates with worst-case size > 0.10 are dropped (they remain reported as
   diagnostic scores).
2. **Ranking:** survivors ranked by **max-min power** across the 4 power cells.
3. **Adoption bar vs baseline:** the top-ranked survivor replaces `T_chi2_C02 (q=.60)` as the
   frozen statistic iff paired gain ≥ +0.10 in ≥ 2 of 4 cells with 10,000-draw deterministic
   paired-bootstrap 95% CI lower bound > 0, AND no cell has CI lower bound < −0.05.
4. **Fallback:** otherwise the final statistic is `T_chi2_C02 (q=.60)`, frozen with the
   documented limitation and the measured headroom table.
5. **Tie-break:** fewer tuned components (baseline 0 < T_max/T_EC/T_Λ 1 < CF 2).

No candidate definition, threshold, q-grid, b-grid, or gate constant may change after any
pilot result is seen.

## Pre-derived effect predictions (summary; stated per candidate above)

Baseline reference (from `final/oracle_ceilings.csv`, (2,8), α=.05): T_chi2_C02 q=.60 power
0.101/0.230 (ρ=.3, N=500/1000), 0.529/0.856 (ρ=.7). O3 anchors: q=.60 0.274/0.467 (ρ=.3);
q=.80 0.511/0.788 (ρ=.3), 0.828/0.973 (ρ=.7). Directional oracle and CF exploratory numbers
per the SPEC. If CF_LINEAR_prod reproduces the exploratory gains it clears the adoption bar;
if T_EC beats CF_LINEAR it indicates folding (not weighting) was the binding loss — either
insight fixes the final construction, which is the experiment's purpose.

## Stages and gates

- **E7-S0 — unit tests + templates (this session, auto).** `tests/test_exp7_stats.R` must
  pass; template MC + reconciliation vs `count_p1` within 3 MC-SEs.
- **E7-S1 — smoke (this session, auto).** Cells (2,8) × ρ ∈ {.3,.7} × N = 500 only;
  M_cal = 200, R = 25 per hypothesis. Verify: finite scores for all candidates; calibration
  self-check |achieved − 0.05| ≤ 3·binomial SE on an independent 200-draw batch; sparse-count
  guard produces explicit verdicts for q=.85/.90; per-statistic timing table written.
  Kill: any non-finite score or self-check failure → fix before pilot.
- **E7-S2 — pilot (MANUAL gate).** Full calibration (4 × M=2,000), size grid (40,000), power
  (4,000 datasets × all candidates). Predicted 40–60 min on 4 workers (T_EC dominates at
  ≈ 0.19 s/dataset between-pairs at n = 1000; counts ≈ 6 ms). Gate evidence: smoke timing
  within 2× of prediction.
- **E7-S3 — adjudication + freeze (after pilot, with user).** Apply the rule, write the
  frozen-spec section, mirror to ledgers. Production/composite-null bootstrap only via the
  escalation clause.

## Deliverables (paths under `scripts/chapter4/v4_GTCScreening/`)

- `R/gtc_screening_lib.R` — additive only: `gtc_T_EC()`, `gtc_T_lambda()`, `gtc_T_max()`,
  `gtc_cf_linear_prod()`, `gtc_cf_lr_prod()`.
- `run_exp7_make_templates.R`, `run_exp7_final_statistic.R`
  (CLI `smoke|calibrate|size|power|full`; logs `results/logs/exp7_*.log`),
  `tests/test_exp7_stats.R`.
- `results/exp7_templates.csv`, `exp7_null_reference.csv`, `exp7_size_pivotal.csv`,
  `exp7_power.csv`, `exp7_paired_gain.csv`, `exp7_timing.csv` (+ `_smoke` variants).
- **Timing deliverable (user requirement):** per-statistic pure evaluation time — seconds per
  dataset, mean and median, by (statistic, q, N), measured around the statistic call only
  (excluding simulation, calibration bookkeeping, I/O) — `results/exp7_timing.csv` and
  `data`-side LaTeX export `table_exp7_timing.tex` at pilot close.
- Output schema kept join-compatible with `exp4_qprofile_raw.csv` (Exp-4 §5) so a future
  frontier run reuses these implementations without translation.
- `task.md` Experiment-7 section + `THESIS_STATE.md` mirror at every gate.
