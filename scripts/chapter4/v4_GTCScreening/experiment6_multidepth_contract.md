# Experiment 6 contract — multi-depth C02 profile after the oracle/frontier gate

**Priority:** after the oracle ceiling and Exp. 4 review.  
**Purpose:** test whether using the already-computed C02 signal over several tail depths recovers meaningful power without hiding a q-selection multiple-testing penalty.

## 1. Precondition and non-goal

Experiment 3 ruled out alternative scalarisations of the *same* `q=.60` pair scores.  Experiment 6 reopens only tail depth, not the distance family, smoothing, bootstrap, or arbitrary aggregation search.

This is not authorized as a simultaneous re-run with Exp. 4.  Exp. 4 will, however, save its q-profile scalars so Phase 6A costs no new data generation.  The decision to run Phase 6B follows the oracle/frontier manual gate.

## 2. Fixed inputs

- Reuse `exp4_qprofile_raw.csv` and `exp4_calibration.csv` from the balanced d=6 run.
- q grid: `Q = {.55,.60,.65,.70,.75,.80,.85}`.
- Pair primitive at each q: existing folded/NWSE C02 count construction, `a=.5`, analytic `z=ell/se`.
- Baseline: `T_0.60 = sum z_ij(.60)^2` at the same grid-safe level-5% calibration used in Exp. 4.
- Primary evidence cells: `(2,8)`, `(5,8)`, `(8,15)` at `rho=.3,.7`, `N=500,1000`; `AR1_0.75` is sensitivity only.

No q is selected by looking at the full evaluation data and then tested as if it had been fixed beforehand.

## 3. Candidate tests — deliberately small family

The only predeclared alternatives are:

| Name | Definition | Why it is included |
| --- | --- | --- |
| `T_maxQ` | `max_{q in Q} T(q)` | adapts when useful signal sits at one unknown tail depth |
| `T_sumQ` | `sum_{q in Q} T(q)` | gains when modest evidence is coherent across depths |
| `T_0.60` | `T(.60)` | frozen baseline and no-selection benchmark |

All three receive their own joint null calibration using the whole q profile.  Thus `T_maxQ` pays its multiplicity cost automatically.  Do not add a q-by-q winner, a top-K grid, or an arbitrary tail-CvM variant under this contract.

`T_sumQ` is intentionally unweighted: each `T(q)` is already built from standardized pair scores, and ad hoc inverse-variance weighting would double-count the same uncertainty.  Correlation across q is handled by simulation calibration, not an independence approximation.

## 4. Stages

### 6A — zero-resimulation profile audit

Use Exp. 4 raw q-profile/calibration outputs to produce:

- null correlations across `T(q)`;
- count sparsity and zero-count rates by `(q,N)`;
- paired H1-minus-H0 effect curves;
- `T_maxQ` and `T_sumQ` null reference distributions and thresholds;
- provisional power/AUC for the predefined panel.

**Gate 6A:** a candidate may proceed only if its calibration is finite, achieved level is valid on an independent or held-out null set, and its q range has no material zero-count pathology.  A deeper q that has attractive uncalibrated AUC but invalid finite-sample calibration fails this gate.

### 6B — one confirmation run, only if warranted

If a candidate both passes 6A and improves the paired point estimate of power over `T_0.60` by at least 0.10 in two primary cells without a lower 95% paired difference below zero anywhere, run a confirmation panel with fresh, pre-pinned seeds:

- `R=500` per primary H1 cell;
- `R=1,000` independent H0 draws per `N` for calibration validation;
- same outputs and code versioning as Exp. 4.

If neither candidate meets the 6A rule, stop with the finding that multi-depth aggregation did not recover the missing signal.  That is a useful boundary result.

## 5. Metrics and gates

Primary metric: level-5% power difference from `T_0.60`, with a paired bootstrap 95% interval over replicate IDs.

Secondary metrics: achieved size, AUC difference, threshold, q-profile count sparsity, runtime, and the change in missed-and-harmful cells under the fixed Exp. 4 ES criterion.

Success is not “some q has a larger raw score.”  A candidate is usable only if it meets all of:

1. independent null validation supports the intended level;
2. confirmation lower confidence bound for power improvement is positive in at least two primary cells;
3. no primary cell has a lower confidence bound indicating a material loss of 0.05 power or more;
4. it does not turn a missed-and-harmful cell into an uncalibrated declaration.

The headline 0.90 target remains conditional on the corresponding O2 oracle ceiling.  Exp. 6 cannot be expected to surpass an oracle that blocks that target.

## 6. Outputs

- `exp6_profile_audit.csv`;
- `exp6_null_calibration.csv`;
- `exp6_power.csv`;
- `exp6_confirmation_raw.csv` only if Stage 6B runs;
- `exp6_report.md` with baseline-versus-candidate differences and the required negative-result wording when no candidate passes.

## 7. Why this is the efficient order

The `q` profile is captured while Exp. 4 already has each simulated dataset in memory, so Phase 6A does not regenerate 69,000 datasets.  The only new simulation is a small independent confirmation after a predeclared selection rule.  This preserves a credible threshold while keeping the possible redesign cheap.
