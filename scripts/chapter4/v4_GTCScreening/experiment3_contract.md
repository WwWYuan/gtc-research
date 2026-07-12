# Experiment 3 contract — Aggregation-statistic shootout (power improvement)

Machine-actionable contract. Depends on Experiments 1–2 (calibration route, size baseline, power
baseline). Read `formal_test_goal.md`, `experiment1_contract.md`, `experiment2_contract.md`, and
the Stage-C report (`report/v4_screening_report.Rmd`) first.

## Objective

Experiment 2 froze `(C02, T_chi2)` but recorded an honest power failure: best case
(`alt_reference`, ρ=0.7) reaches 0.200 / 0.576 / 0.872 at N = 200 / 500 / 1000 against the
β ≥ 0.90 target. The T_zsum evaluation diagnosed the bottleneck as **weak per-pair ℓ signal plus
dilution across the 36 pairs**, not a bad SE. This experiment tests whether a different
**scalarization of the same per-pair scores** recovers the missing power.

> **Primary target (revised, user-approved 2026-07-09): β ≥ 0.90 at N = 500 on
> `alt_reference` with ρ ∈ {0.5, 0.7}, subject to worst-case size ≤ 0.10 over the full
> Experiment-1 null grid.** N = 200 is reported honestly as an indicative screen; the n=200
> target of experiment2_contract.md is superseded by this contract.

## Frozen items (unchanged; this contract does NOT reopen them)

- Distance primitive C02 (`ell`, analytic SE, folded / `nwse_new` regions), `q = 0.6`, `a = 0.5`.
  No reactive tuning of `q`/`a`/`B` (Exp-1/2 gate rule carries over).
- Calibration route: **pivotal (variant B)**, canonical null = ordinary-t, ν = 5,
  equicorrelation ρ = 0.7, `M = 2000` per N. New in Exp 3: **the full null reference sample is
  persisted** (Exp 1 kept only quantiles), enabling the scaled-χ² approximation (Exp 5b) and
  T_mahal's null moments.
- The operating threshold is chosen per statistic as the nominal-α quantile whose **achieved**
  worst-case size is ≤ 0.10 (Exp 1 precedent: for T_chi2 that was the nominal-0.05 quantile).

## Candidate statistics (all computed from one `gtc_pairwise()` pass; z = ell/se, np = 36)

| Name | Definition | Rationale |
|---|---|---|
| `T_chi2_C02` | Σ z² | Baseline (frozen Exp-2 statistic); always carried through all stages as comparator and calibration cross-check vs Exp 1. |
| `T_top1` | max z² | Spectrum endpoint; expected to lose (Stage-0 prior below). |
| `T_top4`, `T_top8`, `T_top16` | sum of K largest z² | Anti-dilution: under H1 only a subset of pairs carries signal. |
| `T_rowsum` | s_i = Σ over pairs containing i of ±z (sign oriented so s_i accumulates evidence that variable i is tail-heavier); T = Σ_i s_i² | Sign coherence: a heavy variable dominates all d−1 of its pairs in the same direction; signed pooling gains ~√(d−1) SNR before squaring. Σz² discards signs entirely. |
| `T_wchi2` | Σ \|ρ̂_ij\| z² | Theory grid: signal grows monotonically in \|ρ\|; weight pairs by their signal capacity. |
| `T_mahal` | (z−μ̂₀)' Σ̂₀⁻¹ (z−μ̂₀), null moments μ̂₀, Σ̂₀ estimated once per N from M z-draws at the canonical null (never from the data) | Decorrelates the 36 scores; may also fix the scale-driven size drift seen in Exp 1 (size grew with ρ because pair-score dependence grows with ρ). |

**Stage-0 prior (zero new simulation, from `results/smoke_detection_auc_allstats.csv`):**
max-type statistics already lose to T_chi2 at every N in the smoke data
(N=500: AUC 0.863 for T_zmax/T_max vs 0.925 for T_chi2; same ordering at N=200/1000/2000),
so the signal is not ultra-sparse. Expectation ranking going in: T_rowsum > T_wchi2 ≈ T_mahal ≈
T_chi2 > small-K top-K > T_top1. Recorded here so the outcome can be judged against a
pre-registered prior.

## Seed scheme (new; Exp-1/2 runners were not seed-pinned)

`BASE = 20260709`. Every simulated dataset sets its own seed as a deterministic function of
(stage, cell index, replicate index), independent of mclapply scheduling:

- Stage 1, cell c (1-based, deterministic grid order), H1 rep r: `BASE + c*100000 + r`;
  H0 rep r: `BASE + c*100000 + 50000 + r`.
- Null z-moment draws (for T_mahal), N-index kN in {1,2,3}, draw m: `BASE + 80000000 + kN*100000 + m`.
- Stage 2 calibration, N-index kN, draw m: `BASE + 90000000 + kN*100000 + m`.
- Stage 2 null grid, cell g, rep r: `BASE + 50000000 + g*10000 + r`.

## Stage 1 — AUC ranking on matched H0/H1 (threshold-free)

- Alternatives: `alt_reference` (ν0 = (2,5,8,15)) × ρ ∈ {0.3, 0.5, 0.7} × N ∈ {200, 500, 1000};
  plus `alt_no_low_nu` (ν0 = (8,8,12,15)) and `alt_small_gap` (ν0 = (5,6,7,8)) at ρ = 0.7 ×
  all N (do the collapsed cells move at all?). `d = 9`, `S0 = (1,1,2,2,3,3,4,4,4)`.
- Matched H0 per cell: ordinary-t, same Σ, ν = round(mean(ν0)) (Exp-2 convention). `R = 500`.
- Per-dataset raw values of ALL candidate statistics are persisted
  (`results/exp3_shootout_raw.csv`) — precedent `smoke_detection_raw.csv`; these are scalar
  aggregates, not bootstrap arrays, so the Exp-1 "no raw bootstrap arrays" rule is respected.
  Stage 3 reuses them (no re-simulation).
- Output: `results/exp3_shootout_auc.csv` (cell × statistic × AUC, with paired-bootstrap SE of
  AUC difference vs T_chi2_C02 over the R dataset indices, 1000 resamples).

**Gate G3-A (advance rule)**: a candidate advances to Stage 2 iff
(i) ΔAUC = AUC(stat) − AUC(T_chi2_C02) > 2·SE_boot(ΔAUC) in at least one of the four primary
cells {ρ ∈ {0.5, 0.7}} × {N ∈ {500, 1000}} on `alt_reference`, AND
(ii) ΔAUC > −2·SE_boot(ΔAUC) in all `alt_reference` cells (no material regression anywhere).
T_chi2_C02 always advances (baseline). If nothing advances, the experiment stops and records
"aggregation is not the binding constraint" — a valid outcome pointing back at the deferred
signal-side levers (q, primitives).

## Stage 2 — Size gate for the survivors

- Pivotal calibration per N at the canonical null, `M = 2000`; persist the **full null sample**
  for every candidate: `results/exp3_null_reference.csv` (long: N, statistic, draw, T).
  Persist T_mahal null moments: `results/exp3_null_zmoments_N<L>.csv` (μ̂₀ and Σ̂₀, 36 + 36×36).
- Self-consistency check before the grid: each statistic's rejection rate on its own calibration
  sample at its τ_α must equal α by construction; a fresh canonical-null batch (R = 500) must
  give rejection ≈ α within binomial error. Log failure = abort.
- Full Experiment-1 null grid: (Gaussian + t with ν ∈ {2,3,5,8,15}) × 8 scale designs ×
  N ∈ {200, 500, 1000}, `R = 1000`/cell. Output: `results/exp3_size_pivotal.csv`
  (same schema as `exp1_size_pivotal.csv`).

**Gate G3-B**: a candidate passes iff some nominal-α threshold (α ∈ {0.05, 0.10}) achieves
worst-case size ≤ 0.10 (≤ 0.05 preferred) over the full grid. The passing threshold becomes that
statistic's operating threshold. Cross-check: T_chi2_C02's recomputed τ_α must be within
Monte-Carlo error of Exp 1's (≈ 55.7 / 57.8 / 58.0 for N = 200 / 500 / 1000).

## Stage 3 — Power at calibrated thresholds (post-processing only)

- Apply each survivor's operating threshold to the Stage-1 raw H1 values (no new simulation).
- Output: `results/exp3_power.csv` (cell × statistic × power at operating threshold, + AUC).

**Gate G3-C (headline)**: does any size-valid statistic reach **β ≥ 0.90 at N = 500 on
`alt_reference`, ρ ∈ {0.5, 0.7}**? Three recorded outcomes:
1. **Met** → the winning statistic replaces `(C02, T_chi2)` as the frozen triple (task.md entry;
   report update; THESIS_STATE mirror).
2. **Partial (0.80 ≤ β < 0.90)** → escalate to tier-2 aggregations (higher criticism;
   max-combination of rowsum + topK with jointly calibrated threshold) under this same contract
   before touching any frozen constant.
3. **Not met (< 0.80)** → `(C02, T_chi2)` stays frozen; thesis boundary moves to N = 1000; the
   deferred signal-side levers (q re-opening, continuous-weight primitives) become the recorded
   next step, each requiring a new contract.

## Deliverables (paths under `scripts/chapter4/v4_GTCScreening/`)

- `run_exp3_stats_shootout.R` — self-contained; CLI `smoke|stage1|stage2|stage3|full`
  (`full` = stages 1→2→3; `smoke` = tiny end-to-end pass); logs to `results/logs/exp3_*.log`.
- `tests/test_exp3_stats.R` — unit tests for the new aggregates (hand-computed top-K; rowsum
  orientation on a constructed dominant-variable case; T_mahal ≡ T_chi2 at μ=0, Σ=I; T_topK →
  T_chi2 as K → np). Must pass before any full run.
- `results/exp3_shootout_raw.csv`, `exp3_shootout_auc.csv`, `exp3_null_reference.csv`,
  `exp3_null_zmoments_N*.csv`, `exp3_size_pivotal.csv`, `exp3_power.csv`.
- `task.md` decision-log entries at gates G3-A/B/C; report sections added afterwards
  (report reads durable CSVs only).

## Low-token / low-compute notes

- Library changes are additive only: `gtc_pairwise()` gains extra returned fields (`rho`, `d`);
  existing callers are unaffected. New aggregates live in `gtc_aggregate_stats_v2()`.
- All candidates are analytic (no bootstrap); marginal cost per extra statistic ≈ 0 on top of
  the shared `gtc_pairwise()` pass. Stage 2 is the compute bulk (~150k datasets), run as a
  background job; chat only at gates.
