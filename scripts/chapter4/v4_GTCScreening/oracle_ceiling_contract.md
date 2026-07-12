# Oracle ceiling contract — information available before screening

**Priority:** 1 (run before the Exp. 4 frontier).  
**Stage:** contract only; no production run is authorized by this file.  
**Purpose:** distinguish an intrinsic lack of information in a specified dataset from information discarded by the C02 count screen or by its aggregation.

## 1. Question and scope

For a six-dimensional, balanced two-group grouped-t copula, how much power is available to distinguish grouped-t from its closest ordinary-t approximation when the decision rule is allowed to see the full pseudo-observations?

This is a **conditional detection ceiling**, not a universal impossibility theorem.  It applies to the stated `d = 6`, `3+3`, scale, degrees-of-freedom, and sample-size cell.  It must never be described as a ceiling for every possible grouped-t DGP.

The experiment has three deliberately different layers:

| Layer | Statistic | What it diagnoses | Role |
| --- | --- | --- | --- |
| O1 | fixed-parameter full-data likelihood ratio | full-data information when the true scale is known | fast optimistic reference |
| O2-tau | common-Kendall-scale full-data likelihood ratio | information available to the actual tau-scale pipeline when grouping and df are oracle-known | **primary, pipeline-aligned ceiling** |
| O2-KL | KL-scale-projected full-data likelihood ratio | how much additional ordinary-t flexibility is gained by choosing the best scale in the declared family | anchor-only robustness comparison |
| O3 | C02 count pseudo-likelihood / known-between-pair score | information retained after the chosen tail-count representation | explains screen loss |

A fitted GLRT is not an oracle.  It is an optional, later practical benchmark: it additionally loses information to parameter estimation and optimization.

## 2. Hypotheses and oracle construction

For each grouped-t alternative `P1 = C_GTC(S, nu1, nu2, Sigma)`, use `S = (1,1,1,2,2,2)`.

### O1: conditional known-scale oracle

Let `P0,fix = C_t(nu_fix, Sigma)`, where `nu_fix` minimizes the forward Monte-Carlo KL divergence

`D_KL(P1 || C_t(nu, Sigma))`.

For a dataset `U_1,...,U_N`, calculate

`L_fix = sum_r log[c_GTC(U_r; S, nu1, nu2, Sigma) / c_t(U_r; nu_fix, Sigma)]`.

This gives a useful upper reference, but it is easier than a nuisance-aware ordinary-t null because the scale is fixed at truth.

### O2-tau: primary common-Kendall-scale oracle

This is the oracle version of the actual scale rule: grouped-t and ordinary-t use the **same** Kendall-tau-derived scale.  Define it once per alternative/scale cell before any testing:

1. draw `L_KL = 50,000` common-random-number observations from `P1` and estimate its population Kendall matrix;
2. set `Sigma_tau` to the nearest positive-definite correlation matrix to `sin(pi * tau / 2)`;
3. with `Sigma_tau` fixed, minimize forward KL over `nu in [1.5, 15]` on the log scale to obtain `nu_tau`; if the optimum is at 15, extend the upper bound to 60 and flag this in the numerical QC;
4. record the fixed scale, KL objective, local grid-neighbour difference, and density-evaluation noise.

Use `Sigma_tau` in both likelihoods:

`L_tau = sum_r log[c_GTC(U_r; S, nu1, nu2, Sigma_tau) / c_t(U_r; nu_tau, Sigma_tau)]`.

`L_tau` is a tau-constrained likelihood benchmark, not an unrestricted Neyman--Pearson test when `Sigma_tau` differs from the generating scale.  It is the primary result because it answers the pipeline-relevant question without giving the homogeneous-t null a scale-fitting advantage that the implemented procedure does not use.

### O2-KL: anchor-only best-scale robustness comparison

For a deliberately small anchor set, also define `(nu_KL, Sigma_KL)` by jointly minimizing forward KL over the scale-family parameter and `nu`.  For the equicorrelation core this is only a two-dimensional search over `(rho, nu)`, not a free 15-parameter correlation optimization.

Use the corresponding full-data score

`L_KL = sum_r log[c_GTC(U_r; S, nu1, nu2, Sigma) / c_t(U_r; nu_KL, Sigma_KL)]`.

This comparison answers a different, stricter question: how well can the best homogeneous t within the declared scale family imitate the true GTC DGP?  It is reported alongside, never substituted for, O2-tau.

### O3: count-information comparators

On the same datasets compute:

1. the frozen `T_chi2_C02(q = 0.6)`;
2. `T_between = sum_{i in G1, j in G2} z_ij^2`, which knows the true between-group pairs and measures dilution by within-group pairs;
3. a composite count log-likelihood ratio `O3(q)` using the `(A_ij, B_ij, N-A_ij-B_ij)` cell probabilities under `P1` and the O2-tau null at `q in {0.60, 0.75, 0.80, 0.95}`.

`O3(q)` is **not** an exact joint count likelihood because pair counts share observations.  Each q-specific score must be calibrated by simulation under the O2-tau null and labelled a *calibrated count pseudo-LR*, never a Neyman--Pearson oracle.

`q=0.75` and `q=0.80` are formal secondary count-oracle comparisons.  `q=0.95` is initially a descriptive extreme-tail diagnostic.  It is promoted to a formal secondary comparison separately at each `N` only if its independent null validation has a stable threshold and fewer than 10% of pairwise bins with `min(A_ij, B_ij) < 5`.  Otherwise, report the sparse-count rate and do not use its rejection rate in any decision.

All four q values are reported individually.  No q is selected post hoc as “the winner.”  A future adaptive `max_q O3(q)` requires a joint null calibration and belongs to Experiment 6, not to the primary oracle decision.

The data-processing argument is the interpretation: a gap from O2-tau to O3 is evidence that tail-region discretisation loses useful information; a gap from O3 to `T_chi2` is evidence about aggregation/dilution.

## 3. Threshold decision — fixed now

There are two thresholds here; they must not be confused.

1. **Rejection critical value.** For every statistic and every cell, the primary critical value is the independent simulated `0.95` null quantile: actual level `alpha = 0.05`.  Use `M0 = 3,000` null datasets to form it and a separate `R0 = 1,000` null sample to verify achieved size.  Report `alpha = 0.10` only as a secondary operating characteristic.
2. **Whether the primary ceiling permits the thesis power target.** The target is `0.90` power.  Use an exact 95% binomial interval for O2-tau power from `R1 = 1,000` grouped-t datasets:
   - **ceiling blocks the target:** upper interval limit `< 0.90`;
   - **ceiling permits the target:** lower interval limit `>= 0.90`;
   - **indeterminate:** otherwise; do not call the cell information-limited or demand 0.90 screen power.

The historical balanced-error/oracle threshold may be reported as a descriptive ROC point, but it is not a level-controlled test threshold and cannot be used for the ceiling claim.

For an apples-to-apples comparison, Exp. 4 must also report `T_chi2` at a grid-safe actual 5% threshold.  Its existing d=9 nominal-5% threshold is invalid at d=6 and must not be reused.

## 4. Designs and stages

All cells use `d = 6`, `S = (1,1,1,2,2,2)`, and an equicorrelation scale unless stated otherwise.

### Stage O0 — deterministic numerical smoke

- One cell: `(nu1,nu2) = (2,8)`, `rho = 0.7`, `N = 500`.
- Check copula density evaluations are finite; repeat the same density call with pinned seeds and verify RQMC/numerical noise is negligible relative to the neighbouring-KL difference.
- Verify the O1, O2-tau, and O2-KL null and alternative scores have the expected sign on simulated data.
- Verify `T_between` contains exactly nine pairs and the count pseudo-LR is finite.

**Gate O0:** all scores finite, seeds reproduce, and numerical noise is less than 10% of the estimated KL gap to the neighbouring `nu` candidate.  Otherwise stop and repair the numerical layer; do not interpret power.

### Stage O1 — primary tau-constrained sentinel panel

Run the primary ceiling panel:

| tail separation | `(nu1, nu2)` | `rho` | `N` |
| --- | --- | --- | --- |
| clear positive control | `(2,8)` | `0.3, 0.7` | `500, 1000` |
| intermediate | `(5,8)` | `0.3, 0.7` | `500, 1000` |
| hard high-nu case | `(8,15)` | `0.3, 0.7` | `500, 1000` |

This is 12 cells.  Run O2-tau and all four O3 depth scores on them.  Add the single Chapter-3 headline cell `(2,8), rho=0.7, N=200` only after the 12-cell panel is valid.  Per cell: `M0 = 3,000`, `R0 = 1,000`, `R1 = 1,000`; all dataset seeds are deterministic.

### Stage O2 — KL-scale anchor comparison

Run O2-KL only for `(nu1,nu2) in {(2,8),(8,15)}` and `rho in {0.3,0.7}`.  The pseudo-true parameters are estimated once for each of these four DGP/scale combinations and reused at both `N=500` and `N=1000`; this produces eight scored anchor cells.  It has its own `M0=3,000` and `R0=1,000` ordinary-t null draws, but reuses the O2-tau grouped-t alternative datasets and their true GTC log densities.

**Interpretation gate:** if O2-KL power is close to O2-tau power within Monte-Carlo uncertainty, shared Kendall-scale handling is not the material explanation for the screen gap.  If O2-KL is materially lower, state that ordinary-t scale flexibility helps imitate grouped-t; do not attribute the difference to C02.

### Stage O3 — restricted expansion, only if needed

Expand the ceiling only to frontier cells whose Exp. 4 result would otherwise be scientifically ambiguous:

- a low-power/high-cost cell;
- a high-power/low-cost cell;
- one `AR1_0.75` cell;
- the `1_vs_5` partition sensitivity cell.

Do not calculate an expensive fitted GLRT across the whole grid.

### Stage O4 — optional practical GLRT smoke

Only if O2-tau permits 0.90 power while the C02 screen remains well below it, fit the true-group GTC and homogeneous-t models on the four sentinel cells `(2,8)/(8,15) x N=500/1000` at `rho=0.7`.  Calibrate this GLRT empirically, not with a naive chi-square reference; convergence and warning rates are primary outputs.  Start with `R=50` per hypothesis and stop for manual review before any expansion.

## 5. Metrics, outputs, and interpretation

Primary metric: level-0.05 power of O2-tau, with its exact 95% interval.  O2-KL is a predeclared anchor-only robustness metric.

Secondary metrics: achieved size, AUC, equal-error rate, forward/reverse KL, Hellinger distance, density-evaluation noise, runtime, O1--O2-tau difference, O2-tau--O2-KL difference, O2-tau--O3(q) difference, O3(q)--C02 difference, and the O3 sparse-count rate.  KL/Hellinger are explanatory information measures, not replacement tests.  Pearson chi-square divergence is excluded from the headline because rare tail density ratios can dominate it; it may be logged as a numerical diagnostic only.

The required decision table is:

| O2-tau oracle | O3 count pseudo-LR | C02 screen | conclusion |
| --- | --- | --- | --- |
| below target | below target | below target | the stated dataset/DGP is information-limited at this N |
| at target | below target | below target | count representation loses the decisive information |
| at target | at target | below target | aggregation/calibration causes most of the loss |
| at target | at target | near target | screen is close to the count-information limit |

Write under `results/`:

- `oracle_pseudotrue_parameters.csv` with the exact columns `comparison, nu1, nu2, rho, nu_hat, kl, runtime_sec`;
- `oracle_ceilings.csv` (one row per cell/statistic/q/threshold) with the exact columns `statistic, q, o3_role, sparse_bin_rate, threshold_stable, nu1, nu2, rho, N, alpha, threshold, size, size_lwr, size_upr, power, power_lwr, power_upr, auc, runtime_sec`;
- `oracle_raw_scores.csv` (dataset-level scalar scores only; no `U` matrices), including q and pair-count sparsity diagnostics;
- `oracle_numerical_qc.csv` with the exact columns `comparison, nu1, nu2, rho, density_noise, kl_neighbour_gap`;
- `oracle_glrt_smoke.csv` only if O3 is triggered;
- `report/oracle_ceiling_report.Rmd` and its rendered HTML with the critical-number tables, line plots, decision table, and claim-evidence handoff.  This replaces the former `oracle_report.md` deliverable.

Each row must include design, `N`, hypothesis, replicate, deterministic seed, statistic, score, threshold version, reject flag, runtime, and software/package version.  Store only scalar results; regenerate `U` from the seed when a new diagnostic is genuinely required.

## 6. Expected compute, recommendation, and hard stops

Prior local timing suggests direct density evaluation is orders of magnitude cheaper than repeated fitting.  The estimates below assume the existing d=6 density timings, pinned seeds, and disjoint parallel workers; O0 must replace them with measured timings before any production approval.

| Work | Scope | Estimated serial CPU cost | Recommendation |
| --- | --- | --- | --- |
| O2-tau + O3 | all 12 sentinel cells | about 3–4 hours for scoring/calibration, plus about 0.5–1 hour for six one-dimensional pseudo-true searches | run first; it is the primary pipeline-aligned result |
| O2-KL | 4 anchor DGP/scale combinations, scored at both N values | about 2–3 hours for extra null calibration/scoring, plus about 1–3 hours for the four two-dimensional searches | keep as the planned robustness comparison, not a full-grid run |
| O3 depth profile | `q=.60,.75,.80,.95` on the same O2-tau draws | under 5–10% extra time; no extra density evaluations or datasets | calculate now; `.75/.80` are formal secondary comparisons and `.95` is gated by count stability |
| O1 and fitted GLRT | reference / optional | O1 reuses much of the density work; GLRT would add hours even at small R | do not expand GLRT unless the O2-tau gate can change a decision |

The two O2 layers together are expected to require roughly 7–11 serial CPU-hours, or approximately 1–3 hours wall time on 6–8 effective workers if scaling is reasonable.  A free 15-parameter `Sigma_KL` optimization is explicitly out of scope: it would be far slower and would not answer the tau-pipeline question.

Stop and report a valid negative result if all three conditions hold: O2-tau blocks 0.90 power, the KL estimate is numerically stable, and the null calibration is valid.  Do not then tune C02 aggregation to chase a ceiling that the full-data oracle cannot reach.

## 7. Claim boundary

Supported wording after a successful run: “For the specified balanced six-dimensional design, the common-Kendall-scale oracle [did/did not] permit 90% level-5% detection at N=... .”  If reported, the O2-KL result is explicitly labelled a best-scale-within-family robustness comparison.

Unsupported wording: “No method can distinguish grouped-t from t,” “the fitted LRT is the oracle,” or a claim that extends the result to untested group sizes, scales, or degrees of freedom.
