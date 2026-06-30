# Method Discovery Plan

## Candidate Methods

1. `ar_v04_boot`: existing AR_Codex V04 bootstrap-median distance. This is the plain Method 3 baseline.
2. `ar_c02_region_boot`: correlation-aware AR_Codex C02-style bootstrap distance.
3. `signed_ar_score`: signed multi-quantile AR equations reduced to a variable-level tail-heaviness coordinate.
4. `signed_ar_gap`: cycle-2 modification of `signed_ar_score` with a gap-dominant K selector.
5. `tail_gaussian_residual`: non-AR tail-excess profile. For each pair and quantile, compare observed upper/lower co-exceedance to a Gaussian copula expectation at the same Kendall-implied correlation, then cluster variables by the full residual row profile.
6. `df_profile_bic`: saturated grouped-t df profile with saturated-vs-one-group BIC gain as a null-calibrated grouped-t evidence score.
7. `hybrid_signal`: cycle-3 hybrid of scaled C02, signed-AR, and Gaussian residual distances.

## Grouped-t Detection

Each method produces a data-only evidence score:

- average silhouette of the selected partition from the median distance matrix;
- plus bootstrap co-clustering stability contrast between selected within-cluster and between-cluster pairs.

The grouped-t-vs-null decision is calibrated from simulated `t_nu5` and
`gaussian` null scores at the same method, Sigma, and sample size. The default
threshold is the 90th percentile of null evidence scores, matching the requested
false positive gate of `<= 0.10`. If a dataset does not
exceed the threshold, the calibrated selected `K` is set to 1.

This calibration uses truth roles only to construct simulation operating
curves, not to fit a single dataset.

## Stage-Gate Use

- Smoke: verify all outputs and reports with `N = 80`, `B = 5`, `R = 2`.
- Pilot: compare at least five candidates per cycle on one grouped truth, two
  nulls, two Sigmas, `N = 200, 500`, `B = 25`, `R = 5`.
- Method freeze: write `results/pilot/method_freeze.csv` only if a method
  reaches selected-structure ARI `>= 0.8` for grouped rows at `N >= 500` and
  null false grouped rate `<= 0.10`.
- Production: run the frozen method over the full contract grid with `B = 100`,
  `R >= 30`. If no pilot method passes after three cycles, production is
  blocked and the final report is a blocked-status performance report.

## Current Pilot Outcome

Three pilot-design cycles were run. No method passed.

- Best selected-structure ARI at `N = 500`: `0.104` (`signed_ar_gap`).
- Best oracle-`K` ARI at `N = 500`: `0.296` (`df_profile_bic`).
- Best-over-`K` ARI at `N = 500`: `0.376` (`df_profile_bic`).
- Null false grouped rate for the best rows: `0.10`.

The failure diagnosis is distance/tree recovery, not only K selection or null
calibration.
