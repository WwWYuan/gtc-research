# Feasibility: AR C02 distance as a grouped-t SCREENING test

Repositioned goal (2026-07-04). Freeze the structure-recovery framing (K/S recovery
capped at ARI ~0.38 across four attempts — see `ar_distance_research_log.md`). Reposition
the cheap pairwise C02 asymmetry distance as a **diagnostic / screening statistic** that
answers a coarser, binary question:

> Is grouped-t structure PRESENT? i.e. separate a grouped-t copula (gtc) OUT from an
> ordinary-t copula and a Gaussian copula, using **no bootstrap and no MLE**, and beat the
> exchangeability test.

Target: F1 >= 0.90, with **Type I and Type II error <= 0.10 reported separately** for the
gtc-vs-t and gtc-vs-Gaussian sub-problems (per decision 2026-07-04).

## Contract

- Design (favorable, reference): `d=9`, equicorr `rho=0.7`, gtc `nu0=(2,5,8,15)` via
  `S0=(1,1,2,2,3,3,4,4,4)`. Nulls: ordinary-t at `nu in {5,8}` (pooled as the "t null"),
  and Gaussian copula (equicorr 0.7).
- Statistic: one C02_V07_V04 pairwise distance per dataset (`c02_v07_v04_distance_once`,
  copied verbatim from the pilot). Reduce the 36 pairwise values to a scalar. Candidates:
  `T_sum` (sum of SE-shrunk distances), `T_chi2` (sum of squared per-pair z = log-ratio/SE),
  `T_count`, `T_ellsd`, others. Baseline `B_tausd` = SD of the 36 pairwise Kendall taus
  (correlation-only, a proxy for what an exchangeability/correlation test can see).
- `R=100` replicates per (generator, N); `N in {200,500,1000,2000}`. No bootstrap, no MLE.
- Decision metric: at the **oracle-balanced threshold** (min of the worse of Type I / Type II),
  the worst gtc-vs-t error. Oracle threshold is an UPPER BOUND on a deployable method (which
  must set its threshold from null calibration only).
- Runtime budget check: whole grid (3200 datasets) ran in ~3.5 min => ~0.05 s/dataset. The
  "very small computation" premise is validated.

## Result (oracle-balanced threshold, worst of Type I / Type II)

| N | gtc-vs-t (best stat) | gtc-vs-Gaussian | correlation baseline (gtc-vs-t) |
|---|---|---|---|
| 200  | 0.37  | 0.40 | 0.50 |
| 500  | 0.145 (`T_chi2`) / 0.15 (`T_sum`) | 0.12 | 0.41 |
| 1000 | 0.085 (`T_chi2`) / 0.09 (`T_sum`) | 0.10 | 0.375 |
| 2000 | 0.01  | 0.01 | 0.30 |

`T_chi2` (SE-weighted pooled z) and `T_sum` are the two best statistics and are within ~0.005
of each other; the choice between them is not the bottleneck. `B_tausd` (correlation-only)
never drops below ~0.30 worst-error even at N=2000 — a correlation/exchangeability-style view
stays near chance, exactly as the mechanism predicts (under equicorrelation gtc and t share
almost all of their rank-correlation structure and differ only in tail asymmetry).

## Verdict: FEASIBLE, conditional on N

- **The goal is reachable — the binding constraint is sample size, not the statistic.**
  The target (both errors <= 0.10) is met at **N >= 1000** at the oracle threshold, comfortably
  at N=2000, and clearly NOT met at N <= 500.
- Because the oracle threshold is an upper bound, **N=1000 is the floor**; budget **N ~ 1500-2000**
  for a deployable (null-calibrated) threshold to hold both errors <= 0.10 with margin.
- The AR statistic **decisively beats the correlation-only baseline** at every N — this is the
  core evidence for "better than the exchangeability test." (Caveat: `B_tausd` is a proxy; a
  true head-to-head needs the actual CvM exchangeability test on the same data — see next steps.)

## Scope caveats (must carry into any thesis claim)

1. **Favorable design.** The gtc here contains a `nu=2` group, and detection rides almost
   entirely on that low-nu asymmetry (consistent with the recovery evidence: signal decays
   monotonically in nu, ~0 by nu=15). A gtc whose heterogeneity is only among high nu (e.g.
   `nu=(8,8,15,15)`) would likely be undetectable. Claim scope: *detects gtc that contains a
   low/moderate-nu group.*
2. **Oracle threshold.** Reported errors assume the best threshold chosen with knowledge of
   both distributions. A real method sets the threshold from the null only; real errors will be
   somewhat higher.
3. **t-null nu range.** Tested nu in {5,8}. A very heavy t-null (nu=2) was not tested and may be
   harder to separate from a gtc that also contains nu=2.

## Recommended next steps (not yet run; each needs its own contract)

1. **True head-to-head vs the actual exchangeability test.** Implement the CvM/permutation
   exchangeability test used in thesis Section 3.4.2 and score it on the same simulated data, so
   "better than exchangeability" is a measured claim, not a proxy argument.
2. **Deployable threshold.** Replace the oracle threshold with a null-calibrated one (e.g.
   permutation/parametric-bootstrap of the t-null quantile) and re-measure errors at N=1000-2000.
3. **Design sensitivity.** Add a high-nu-only gtc and a nu=2 t-null to map the boundary of the
   scope caveat before writing the final claim.

## Files

- `scripts/chapter4/v4_GTCScreening/smoke_screening_detection.R`
- `results/smoke_detection_raw.csv`, `smoke_detection_auc.csv`, `smoke_detection_error_rates.csv`
