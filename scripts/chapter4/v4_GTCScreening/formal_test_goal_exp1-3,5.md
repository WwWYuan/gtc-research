# Formal specification: a screening test for grouped-t structure

Self-contained definition of the hypothesis test that repositions the AR / C02 pairwise
asymmetry distance as a **diagnostic screening test** (not a structure-recovery method). Every
symbol is defined so the test can be reconstructed from this file alone.

Status: specification (frozen notation). Calibration and tuning constants marked OPEN are still
to be fixed by Experiments 1-2 (see `feasibility_report.md` and the experiment plan).

---

## 1. Data and pseudo-observations

- `d` : dimension (number of variables). Reference design `d = 9`.
- `n` : sample size (number of joint observations). Target regime `n ≈ 200`.
- `X = (X^{(1)}, …, X^{(n)})` : the observed sample, `X^{(k)} ∈ R^d`, assumed i.i.d. from a
  continuous joint distribution whose **copula** is `C` (a distribution on `[0,1]^d` with uniform
  margins). The test concerns `C` only; margins are a nuisance.
- Pseudo-observations (rank transform, removes the margins):
  `U_i^{(k)} = R_i^{(k)} / (n+1)`, where `R_i^{(k)}` is the rank of `X_i^{(k)}` among
  `X_i^{(1)}, …, X_i^{(n)}`. So `U^{(k)} ∈ (0,1)^d`. All statistics below use `U`, not `X`.
  (In simulation studies `U` is drawn directly from the copula, so the rank step is implicit.)

## 2. Tail region and pairwise concordance-asymmetry counts

Fix a tail level `q ∈ (1/2, 1)` and its lower reflection `lo = 1 − q`. Reference `q = 0.6`
(so `lo = 0.4`) — see §9, OPEN.

For an ordered pair of variables `(i, j)`, define counts over the `n` observations. Writing
`x = U_i^{(k)}`, `y = U_j^{(k)}`:

- Upper tail: `A_up = #{k : q < x < y}`, `B_up = #{k : q < y < x}`
  (points where both coordinates exceed `q`, split by which coordinate is the *less* extreme).
- Lower tail: `A_lo = #{k : lo > x > y}`, `B_lo = #{k : lo > y > x}`
  (points where both coordinates fall below `lo`, split symmetrically).
- **Folded region** (used when the pair's dependence is non-negative):
  `A_ij = A_up + A_lo`, `B_ij = B_up + B_lo`.
- **NWSE region** (used when the pair's dependence is negative). **FIXED to the `nwse_new`
  (triangular, anti-diagonal) definition** — this is the version used by the theoretical grid, so
  empirical counts and theory agree. With the anti-diagonal `y = 1 − x`, the empirical counts are:
  - `A_ij = #{k : x < lo AND y > 1−x} + #{k : x > q AND y < 1−x}`
  - `B_ij = #{k : x > q AND 1−x < y < lo} + #{k : x < lo AND q < y < 1−x}`

  These are the count analogs of the four integration regions in `compute_nwse_new_probs()`
  (`Script/chapter4/AR3/compute_C02_V07_V04_theoretical.R`: `A = A1 + A2`, `B = B1 + B2`).
  DEPRECATED: the older rectangular NWSE in `ar_counts.R` (`A = #{x<lo & y>q}`, `B = #{x>q & y<lo}`)
  must **not** be used. Any implementation of the empirical `nwse_new` counts must be unit-tested
  against `C02_V07_V04_theoretical_grid.csv` (negative-`ρ` rows) before use. For designs with all
  `ρ_ij ≥ 0` only the folded branch fires and this choice is moot.

Region selection per pair: estimate `τ_ij = ` sample Kendall's tau of `(U_i, U_j)`,
`ρ_ij = sin(π τ_ij / 2)`; use **folded** if `ρ_ij ≥ 0`, else **NWSE**.

## 3. Pairwise asymmetry statistic (the C02 primitive)

Laplace smoothing constant `a = 0.5` (see §9, OPEN). For each pair `i < j`:

- Log-ratio (signed asymmetry):
  `ℓ_ij = log( (A_ij + a) / (B_ij + a) )`.
- Analytic standard error (delta method for a log of two counts):
  `s_ij = sqrt( 1/(A_ij + a) + 1/(B_ij + a) )`.
- Rectified distance (the C02_V07_V04 value; ≥ 0):
  `D_ij = max(0, |ℓ_ij| − s_ij)`.
- Standardized pair score: `z_ij = ℓ_ij / s_ij`.

Interpretation. `ℓ_ij` measures which of variables `i, j` tends to be the *more extreme* one in
the joint tail. If `i` and `j` have the **same tail index** (same degrees of freedom), the pair is
tail-exchangeable and `E[ℓ_ij] = 0`. If `i` is heavier-tailed than `j`, `E[ℓ_ij] ≠ 0`.

## 4. Hypotheses

Let `θ_ij = E_C[ℓ_ij]` denote the population pairwise asymmetry under copula `C`.

- **Null** `H_0` (tail-index homogeneity): `θ_ij = 0` for all `i < j`. Equivalently, all `d`
  margins share a single tail index; the copula is pairwise tail-exchangeable. This class contains
  the Gaussian copula and every single-parameter (ordinary) `t` copula, **under any scale matrix**
  (equicorrelation or mixed), because tail-index equality does not depend on the correlation
  pattern.
- **Alternative** `H_1` (grouped structure): `θ_ij ≠ 0` for at least one pair `i < j`. Realized by
  a grouped-`t` copula with `≥ 2` distinct group degrees of freedom.

Remark (why not "radial symmetry"). A grouped-`t` copula is still radially symmetric, so radial
symmetry does not separate `H_0` from `H_1`. The property that separates them is tail-index
homogeneity / tail-exchangeability, which is what `ℓ_ij` targets. This is also why the test is
robust to the scale matrix (§8).

## 5. Aggregate test statistics (candidates)

All aggregate the 36 = `d(d−1)/2` pairwise scores into one scalar. Larger = more evidence for
`H_1`.

- `T_sum = Σ_{i<j} D_ij = Σ_{i<j} max(0, |ℓ_ij| − s_ij)` (total rectified asymmetry).
- `T_chi2 = Σ_{i<j} z_ij^2 = Σ_{i<j} (ℓ_ij / s_ij)^2` (analytic-SE, chi-square-type).
- `T_zsum` (bootstrap-studentized): with `B` nonparametric bootstrap resamples of the `n` rows,
  let `ℓ̄_ij = mean_b ℓ_ij^{(b)}` and `ŝ_ij^{boot} = sd_b ℓ_ij^{(b)}`; then
  `T_zsum = Σ_{i<j} ( ℓ̄_ij / ŝ_ij^{boot} )^2`. Differs from `T_chi2` only in using the empirical
  bootstrap SE (and a denoised numerator) instead of the analytic count SE — see the experiment
  plan for why this matters at small `n`.

The leading candidate is a chi-square-type statistic (`T_chi2` or `T_zsum`) because its null law is
approximately pivotal (nuisance-invariant), which simplifies calibration (§6).

## 6. Null calibration and decision rule

The finite-sample null distribution of `T` has no usable closed form (folded/NWSE regions, small
tail counts at `n = 200`, dependence among the 36 pair scores, the `max(0,·)` rectification). It
must be obtained by simulation. Two routes:

- **(A) Parametric bootstrap under a fitted `H_0` model** (rigorous, per-dataset). Fit a
  homogeneous null copula *without joint MLE*: scale `Σ̂` from Kendall's tau
  (`ρ̂_ij = sin(π τ_ij / 2)`), and a single common degrees-of-freedom `ν̂` by a cheap 1-D estimator
  (a one-parameter tail/profile search, not the expensive grouped joint MLE). Simulate `M` datasets
  from `(Σ̂, ν̂)` (and, to cover the Gaussian edge of `H_0`, optionally `ν = ∞`); compute `T` on each
  → null reference `{T^{[1]}, …, T^{[M]}}`.
- **(B) Precomputed pivotal reference** (cheap, valid only if `T` is near-pivotal). Compute the
  null reference once on a canonical `H_0` model and reuse the threshold for all datasets.
  Experiment 1 exists precisely to check whether this shortcut controls size across the whole `H_0`
  grid (§ experiment plan).

Threshold and p-value. Given a null reference `{T^{[m]}}_{m=1}^M` and target size `α`:
- `τ_α = ` the `(1 − α)` empirical quantile of `{T^{[m]}}`.
- p-value `p = (1 + #{m : T^{[m]} ≥ T_obs}) / (M + 1)`.
- **Decision: reject `H_0` (declare grouped-t present) iff `T_obs > τ_α`, equivalently `p ≤ α`.**

Why calibration is needed at all: without a reference distribution we cannot know how large `T`
"should" be under `H_0` at finite `n`; a naive chi-square(36) table is invalid because the 36
scores are dependent and the small-count normal approximation is poor at `n = 200`. Calibration
supplies the correct reference so the size is controlled.

## 7. Operating characteristics (the test goal)

> **REVISED 2026-07-12.** The original single power requirement (`β ≥ 0.90` at `n = 200`) is
> superseded. It was tested and NOT met by any candidate statistic (Exp 2, G2: best 0.200 at
> ρ=0.7), the shortfall is information-limited rather than a statistic-design defect (Exp 3:
> aggregation shootout, no candidate beats `T_chi2`; Exp 5 autopsy: only the 14 ν=2-involving
> pairs carry signal), and it is replaced by the N-stratified requirements below. The n=200
> figure is kept only as a historical record in this note. Decision mirrored in `task.md`.

- **Size (Type I error):** `α(C) = P_C(T_obs > τ_α)` for `C ∈ H_0`. Requirement
  `sup_{C ∈ H_0} α(C) ≤ 0.10` (target), `≤ 0.05` preferred. Because `H_0` is composite (varies over
  `ν`, over the scale matrix), this is a worst-case requirement verified on a grid (Experiment 1).
  **STATUS: met at target level** — worst-case 0.076 for `(C02, T_chi2)` under the pivotal route
  operated at the nominal-5% reference quantile (G1); the ≤ 0.05 preferred bar is not met by any
  tested combo.
- **Power (1 − Type II error), N-stratified**, for the detectable alternative set (grouped-`t`
  containing a low/moderate-`ν` group, `|ρ|` bounded away from 0; reference `alt_reference`,
  `ν0=(2,5,8,15)`):
  - **`N = 200`: no requirement — descriptive reporting only** (measured: 0.200 at ρ=0.7). The
    test is not recommended as a screen at this sample size.
  - **`N = 500`: conditional requirement.** `β ≥ 0.90` is adopted ONLY IF the oracle-LRT ceiling
    experiment shows the ceiling itself is ≥ 0.90 at this N (kill criterion); otherwise the
    regime is declared information-limited and no cheap statistic is required to exceed it.
    Measured so far: 0.576 at ρ=0.7 (`T_chi2_C02`); 0.530 best over all Exp-3 aggregation
    candidates.
  - **`N ≥ 1000`: operating regime.** Requirement `β ≥ 0.85` at `ρ ≥ 0.7` with both error rates
    ≤ 0.10 as the deployable claim (measured: 0.872 at N=1000; ≈1 by N=2000 per feasibility).
    This is the thesis boundary recorded at Exp 3 G3-C.
  - **Collapsed alternatives** (high-`ν`-only heterogeneity `alt_no_low_nu`, small ν-gap
    `alt_small_gap`, `|ρ| → 0`): power sits at the size floor by design — documented scope
    boundary, not a defect to fix (Exp 2/3).

Formally, the test is `φ(X) = 1{ T_obs > τ_α } ∈ {0,1}` (1 = reject `H_0`), with the size
requirement and the N-stratified power requirements above as the acceptance frame.

## 8. Nuisance robustness (scale matrix)

Population fact (from the theoretical grid `C02_V07_V04_theoretical_grid.csv`): for an equal-`ν`
pair, `D_ij ≈ 0` for every `ρ ∈ [−0.9, 0.9]`; for an unequal-`ν` pair, `D_ij` grows monotonically
with `|ρ|`. Consequences:

- Under `H_0`, a heterogeneous (mixed) scale matrix does **not** create asymmetry → no Type I
  inflation from correlation structure. The test's validity is scale-robust.
- Under `H_1`, each pair's contribution is weighted by its own `|ρ_ij|`; power therefore depends on
  the joint (`ν`-gap × `ρ`) pattern, and is weak if the `ν`-heterogeneous pairs are weakly
  correlated. Near `ρ = 0` the signal vanishes for all `ν`.

## 9. Design constants and OPEN tuning parameters

Fixed for reproducibility (change only via a documented sensitivity pass):

- `q = 0.6`, `lo = 0.4` — tail depth. OPEN: `q` trades signal (deeper tail = larger asymmetry)
  against variance (deeper tail = fewer counts, worse at small `n`); there is an interior optimum
  coupled to `n`. Tune *after* the statistic and calibration are frozen.
- `a = 0.5` — Laplace smoothing. OPEN: matters mainly at small counts (`n = 200`); worth a small
  sensitivity check but not a blocker.
- `B` (bootstrap resamples for `T_zsum` / SE): default `B = 200` (conservative). Its effect on the
  stability of `z_ij` is studied in the experiment plan.

## 10. Reference implementation

- Pairwise counts / log-ratio / SE: `scripts/chapter4/AR_Codex/R/ar_counts.R`.
- One C02 distance (no bootstrap): `c02_v07_v04_distance_once()` in
  `scripts/chapter4/v3_ConsensusEntropy/run_pilot_consensus_entropy.R` (copied into
  `scripts/chapter4/v4_GTCScreening/smoke_screening_detection.R`).
- Population/theoretical values: `Script/chapter4/AR3/data/C02_V07_V04_theoretical_grid.csv`.
- Feasibility evidence (no-bootstrap, oracle threshold): `v4_GTCScreening/feasibility_report.md`.
