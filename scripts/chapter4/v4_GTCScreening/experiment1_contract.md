# Experiment 1 contract — Size & null calibration

Machine-actionable contract. An implementing agent writes/runs the code; an evaluating subagent
reads the emitted CSVs and contributes to the analysis report (see `experiment2_contract.md` Stage
C). All symbols are defined in `formal_test_goal.md` — read it first.

## Objective

Establish a **null-calibration procedure** for the screening statistic and verify **worst-case
size** across the composite null `H_0`. Answer the decision question:

> Does a single precomputed *pivotal* threshold `τ_α` control size (≤ 0.10, ideally ≤ 0.05) across
> the whole `ν × ρ × scale` null grid, or must calibration be done per-dataset by parametric
> bootstrap — and if so, on which cells does the pivotal shortcut fail?

## Dependencies / inputs

- `formal_test_goal.md` (definitions, statistics, calibration §6).
- Distance primitive: `c02_v07_v04_distance_once()` (in
  `scripts/chapter4/v3_ConsensusEntropy/run_pilot_consensus_entropy.R`) and `ar_counts.R`.
- **Before any negative-`ρ` cell**: implement empirical `nwse_new` counts (formal_test_goal §2) and
  unit-test against `Script/chapter4/AR3/data/C02_V07_V04_theoretical_grid.csv` (negative-`ρ` rows,
  match `log_ratio`/`distance` within Monte-Carlo tolerance at large `N`). Gate: test passes.

## Statistics under test (all defined in formal_test_goal §5)

- `T_sum`, `T_chi2` — analytic, no bootstrap (cheap; primary).
- `T_zsum` — bootstrap-studentized, `B = 200` (expensive; **only if** Stage 1B is triggered).
- Distances: `C01` (`C01_V07_V01`) and `C02` (`C02_V07_V04`). Evaluate both so Experiment 2 can
  freeze a `(distance, statistic)` that is *both* well-sized here and powerful there.

## Null grid `H_0` (data generating processes)

- Family: Gaussian copula; ordinary-`t` with `ν ∈ {2, 3, 5, 8, 15}` (single common df).
- Scale designs: equicorrelation `ρ ∈ {−0.5, 0.1, 0.3, 0.5, 0.7, 0.9}`; mixed
  `signed_factor_050` (`Σ = 0.5 I + 0.5 s s'`, sign vector `s` not aligned to any grouping) and
  `ar1_075` (`Σ_ij = 0.75^{|i−j|}`).
- `N ∈ {200, 500, 1000}`, `d = 9`, `q = 0.6`, `a = 0.5`.
- Outer replicates per cell (to estimate size as a rejection frequency): `R = 1000`
  (size SE ≈ √(0.1·0.9/1000) ≈ 0.009 — enough to separate 0.05 from 0.10). Fixed seed scheme.

## Calibration variants to compare (the core of this experiment)

- **(B) Pivotal / precomputed** (cheap): compute one null reference of size `M = 2000` at a single
  canonical model (ordinary-`t`, `ν = 5`, equicorr `ρ = 0.7`, matching `N`); set `τ_α` = its
  `(1−α)` quantile; reuse for every grid cell at that `N`. (One reference per `N`, per statistic.)
- **(A) Parametric bootstrap per-dataset** (rigorous, expensive): for each null dataset fit
  `Σ̂` from Kendall's τ and a single common `ν̂` by a **1-D** search (NOT joint MLE); simulate
  `M = 500` datasets from `(Σ̂, ν̂)`; `τ_α` = their `(1−α)` quantile / p-value per formal_test_goal §6.

## Procedure (staged, gate-based, low-compute)

- **Stage 1A (cheap, run first).** Analytic statistics only (`T_sum`, `T_chi2`), calibration
  variant **(B)**. Compute the pivotal reference once per `N`; then over the full null grid compute
  the statistic on `R = 1000` datasets/cell and record the empirical rejection rate at `α ∈
  {0.05, 0.10}`. Output: `results/exp1_size_pivotal.csv`.
  - Gate G1: is worst-case size ≤ 0.10 (ideally ≤ 0.05) for at least one analytic statistic across
    the whole grid? Record verdict + which statistic in `task.md`.
- **Stage 1B (targeted, only if G1 fails or Exp2 needs bootstrap).** For the *failing cells only*,
  (i) test whether calibration variant **(A)** restores size there, and (ii) if the failure is
  statistic-driven, evaluate `T_zsum` (`B = 200`) on those cells with `R = 300` (reduced, since
  bootstrap is ~200× costlier). Output: `results/exp1_size_targeted.csv`.
- Do **not** run the full nested bootstrap across the whole grid. Escalate only to the cells that
  fail the cheap path.

## Timing

Record wall-clock **per dataset** (statistic computation) and **per calibration**, mean + sd, into
`results/exp1_timing.csv` (columns: `stage, statistic, distance, N, sec_per_dataset,
sec_per_calibration`). Needed for the Experiment 2 head-to-head vs the CvM test.

## Deliverables (exact paths under `scripts/chapter4/v4_GTCScreening/`)

- `run_exp1_size.R` — self-contained, with a `smoke` arg (tiny: 1 `ν`, 2 `ρ`, `R = 5`) and a
  `full` arg. Logs to `results/logs/exp1_*.log`.
- `results/exp1_size_pivotal.csv`, `results/exp1_size_targeted.csv` (if 1B), `results/exp1_timing.csv`.
- `results/exp1_nwse_unittest.csv` — the `nwse_new` validation vs the theoretical grid.
- A one-paragraph verdict appended to `task.md`: chosen calibration route + worst-case size table
  pointer + which `(distance, statistic)` are size-valid.

## Acceptance gates

1. `nwse_new` unit test passes.
2. Smoke run completes, statistics finite, rejection rates in `[0,1]`, `τ_α` finite.
3. Full run emits all CSVs; every cell has `R` (or 300 in 1B) completed replicates.
4. A calibration route is selected with a documented worst-case size ≤ 0.10 (≤ 0.05 preferred) for
   at least one `(distance, statistic)`; if none achieves it, that is a valid **negative** outcome —
   record it and stop (do not tune `q`/`a`/`B` reactively without a new contract).

## Low-token / low-compute notes

- Background job mode for `full` runs (`run_in_background`); chat only at gates G1 and completion.
- Only summary CSVs are written; never persist raw bootstrap arrays.
- Prefer the analytic path; bootstrap is the escalation, not the default.
