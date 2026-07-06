# Experiment 2 contract — Power, statistic freeze, scope, competitor, report

Machine-actionable contract. Depends on Experiment 1 (calibration + size). Read
`formal_test_goal.md` and `experiment1_contract.md` first. Stages A–B are compute (implementing
agent); Stage C (report) is a self-contained analysis task suitable for a separate subagent that
reads only durable CSVs + existing CvM outputs and runs **no** new simulation for the screening
statistic.

## Objective

Freeze the operational test and map its honest scope:
1. **Freeze** the `(distance ∈ {C01,C02}) × (statistic) × (B)` triple that maximizes power at
   `n = 200` subject to the Experiment-1 size control.
2. Produce **power curves** and identify where `β ≥ 0.90` at `n = 200` holds vs collapses.
3. **Preliminary scope map**: the "no low-`ν` group" power floor and the "small `ν`-gap" case.
4. **Short head-to-head** vs the existing CvM exchangeability test.

## Calibration (inherited)

Use the calibration route selected by Experiment 1 (fixed pivotal `τ_α` if G1 passed, else the
per-cell parametric bootstrap). Power is always evaluated at the `α = 0.10` threshold from that
route (report `α = 0.05` as secondary).

## Stage A — Power grid (compute)

- Factors: `distance ∈ {C01, C02}`; `statistic ∈ {T_sum, T_chi2}` plus `T_zsum` with `B ∈ {100,200}`
  **only if** Experiment 1 or a Stage-A smoke shows the analytic statistics are underpowered at
  `n = 200`.
- Alternatives `H_1` (grouped-`t`, `d = 9`, `S0 = (1,1,2,2,3,3,4,4,4)` unless noted):
  - `alt_reference`: `ν0 = (2,5,8,15)` (contains low `ν`; favorable).
  - `alt_no_low_nu`: `ν0 = (8,8,12,15)` mapped so **no group has `ν ≤ 5`** (power-floor probe).
  - `alt_small_gap`: `ν0 = (5,6,7,8)` (small `ν`-gap probe).
- Scale: equicorr `ρ = 0.7` (primary); add `ρ ∈ {0.3, 0.5}` for `alt_reference` only (ρ-sensitivity).
- `N ∈ {200, 500, 1000}`; outer replicates `R = 500`; fixed seed scheme.
- Metrics per cell: power (rejection rate at `α`), and AUC (threshold-free, gtc vs its matched
  `H_0`) as a companion. Output `results/exp2_power.csv`.

## Stage B — B-sensitivity (only if `T_zsum` is in play)

Within Stage A, compare `B ∈ {100, 200}` for `T_zsum` on `alt_reference`, `N ∈ {200,500}`: does
`B = 100` match `B = 200` power within Monte-Carlo error? Record the smallest adequate `B` in
`task.md`. (If analytic statistics win in Stage A, this stage is skipped and `B` is N/A.)

## Stage C — Analysis & report (subagent; no new screening simulation)

Reads only: `results/exp1_*.csv`, `results/exp2_power.csv`, `exp1_timing.csv`, and the existing CvM
outputs. Produces `report/v4_screening_report.{Rmd,html}` containing, in order:

1. **Frozen statistic** — the chosen `(distance, statistic, B)` with the one-line justification
   (max power at `n=200` s.t. size ≤ α from Exp 1). State C01-vs-C02 outcome explicitly.
2. **Calibrated threshold & worst-case size** — the size table across the full `ν/ρ/scale` grid
   from Exp 1; state the calibration route and the worst-case size at `α = 0.10` and `0.05`.
   Include the negative-`ρ` cells as the empirical confirmation of the design's negative-`ρ` claim.
3. **Power curves** — `β` vs `N` for each alternative/scale; mark the `β ≥ 0.90` region; state
   plainly where `n = 200` suffices and where it does not.
4. **Calibration procedure resolution** — resolve pivotal-vs-parametric-bootstrap: show the pivotal
   shortcut's size across the grid, name any cells where it fails (expected stress points: `ν = 2`,
   mixed scale), and show parametric bootstrap restores size there. Give the final recommended
   calibration recipe.
5. **Head-to-head vs CvM** — extract the CvM exchangeability test's size/power from
   `scripts/chapter3/ch3_smoke_tail_reportv3.html` **Section 5** and the outcome data in
   `scripts/chapter3/` (and `scripts/chapter3/data/` if present; if the `.rds`/`.csv` is missing,
   flag it and use the numbers rendered in the HTML). Tabulate CvM vs our test on comparable
   scenarios: size under `t`/Gaussian nulls and power vs grouped-`t` at matched `N`. Keep it short:
   one table + one paragraph. Also compare runtime (Exp 1 `exp1_timing.csv` vs CvM if available).
6. **Preliminary scope/robustness map** — using `alt_no_low_nu` and `alt_small_gap`: state the
   power floor when no low-`ν` group is present and when the `ν`-gap is small. Frame as the honest
   boundary of the claim, not a comprehensive sweep.

## Deliverables (paths under `scripts/chapter4/v4_GTCScreening/`)

- `run_exp2_power.R` — self-contained, `smoke`/`full` args, logs to `results/logs/exp2_*.log`.
- `results/exp2_power.csv` (+ `results/exp2_auc.csv` if separated).
- `report/v4_screening_report.Rmd` and knitted `report/v4_screening_report.html`.
- `task.md` updated with: frozen triple, calibration recipe, power-scope one-liner, CvM verdict.
- Mirror the final outcome into `../../THESIS_STATE.md` Experiment Log (one row) and the
  Claim-Evidence Matrix (update the screening row).

## Acceptance gates

1. Stage-A smoke passes (finite power in `[0,1]`, threshold applied correctly).
2. A statistic is frozen with power at `n = 200` on `alt_reference` reported against the Exp-1
   size; C01-vs-C02 decided on the detection metric (not ARI).
3. Report contains all six required sections; every number traces to a CSV or the CvM HTML.
4. If the target (`β ≥ 0.90` at `n = 200`, size ≤ 0.10) is not met even for the favorable
   alternative, record it as a scoped result (need larger `N` / bootstrap) — a valid outcome.

## Low-token / low-compute notes

- Gate-based pipeline mode. Background job mode for `full`; chat only at stage gates.
- Analytic statistics first; escalate to `T_zsum` only on evidence of underpower.
- Stage C runs zero screening simulation — it is pure analysis of durable CSVs + the CvM HTML, so
  it is safe to hand to a separate low-context subagent.
