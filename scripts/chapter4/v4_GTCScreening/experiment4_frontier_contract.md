# Experiment 4 contract — d=6 detectability frontier, consequence, and shared diagnostics

**Priority:** 2.  Run only after the oracle-ceiling sentinel panel is reviewed.  
**Depends on:** `oracle_ceiling_contract.md`, the frozen Exp. 1--5 result, and `exp4_handoff.md`.

## 1. Objective and claim

Map where the calibrated C02 screen detects grouped-t tail heterogeneity in a Chapter-3-consistent design, and overlay the population risk consequence of replacing the grouped-t truth with its closest ordinary-t approximation.

The deliverable is a **power--consequence map**, not the pre-judged slogan “misses only harmless cases.”  In particular, low-correlation cells may have weak count asymmetry yet non-negligible tail-risk differences.

The same generated datasets will also produce a fair, paired Chapter-3 diagnostic comparison.  This removes the existing `d=9` screen versus `d=6` CvM comparison caveat, but does not turn every metric into a formal competitor test.

## 2. Frozen design

### Core grouped-t frontier

- Dimension and partition: `d=6`, balanced `S=(1,1,1,2,2,2)`.
- Scale: equicorrelation `rho in {0.3, 0.5, 0.7}`.
- Degrees of freedom: `nu1 in {2,3,4,5,8}`, `nu2 in {3,5,8,12,15,25}`, retaining only `nu2 > nu1` (23 ordered pairs).
- Sample sizes: `N in {500,1000}`.
- Replicates: `R=500` grouped-t datasets per core cell; fixed deterministic seed formula.

This is `23 x 3 x 2 x 500 = 69,000` grouped-t datasets.  It is intentionally a one-pass scalar-output loop, not a cache of all `U` matrices.

### Required sensitivity cells

These are outside the core rectangle and must be labelled separately:

1. `N=200` headline panel: `(2,8)`, `(5,8)`, `(8,15)` at `rho in {0.3,0.7}`, `R=500`.
2. `AR1_0.75`, `N=1000`, balanced `(2,8)` and `(8,15)`, `R=500` each.
3. `1_vs_5`, equicorrelation `rho=0.7`, `(2,8)`, `N=1000`, `R=500`.

The scope is positive dependence.  A signed/negative-scale extension is not mixed into the headline frontier; it needs the NWSE branch and a separate claim qualifier.

## 3. Fresh d=6 calibration and fair levels

The d=9 C02 threshold and scaled-chi-square constants are invalid at `d=6` (15 pairs rather than 36).

### Calibration/size panel

- Canonical reference: ordinary t, `nu=5`, equicorrelation `rho=0.7`, with `M_canon=3,000` draws per `N`.
- Validation grid: Gaussian plus ordinary-t `nu in {2,15}`; scale in `{equi_0.3, equi_0.7, AR1_0.75}`; `N in {200,500,1000}`; independent `R=1,000` per cell.
- For the grid-safe threshold, draw a separate `M_grid=3,000` calibration sample in every grid cell; retain the independent `R=1,000` validation sample for achieved-size reporting.  Calculate every planned `q` profile value in all three passes, not only `q=0.6`.

Two screen operating points are saved, never conflated:

1. **Grid-safe 5% point (primary for oracle comparison):** choose the maximum estimated 95th null quantile over the calibration cells, then verify it on the independent validation draws.  This is conservative but makes a like-for-like level-5% screen/oracle comparison possible.
2. **Pragmatic screen point (secondary):** the canonical pivotal quantile with documented maximum achieved size not exceeding 0.10.  It preserves the Exp. 1--3 operating philosophy, but is not the oracle-comparison headline.

If the independent validation shows the grid-safe point exceeds 0.05 materially, increase the calibration reference or declare only a simulation-grid approximate level; do not lower the threshold after inspecting alternative power.

## 4. Consequence axis — population pseudo-true, not per-sample fits

For every `(nu1,nu2,scale)` cell, reuse the oracle contract's `(nu_star,Sigma_star)` ordinary-t approximation.  No ordinary-t fitting is performed separately on the 500 finite samples.

- Portfolio: equal-weight six-asset portfolio with identical standardized t margins, `df_margin=5`.
- Headline risk: `ES_0.99`; secondary `VaR_0.99`.
- Headline materiality rule: `abs(relative ES error) >= 5%` is **material**.  Report the continuous error and a 2% sensitivity band; do not reclassify cells after seeing the map.
- Use `10^6` common-random-number draws per cell, fixed seeds, to compare GTC truth and pseudo-true ordinary t.  Check Monte-Carlo SE is below one fifth of the 2% sensitivity band.  A reduced `10^5` smoke checks implementation only.

The conclusion is conditional on these margins and the portfolio.  A one-cell Gaussian-margin sensitivity is descriptive only; it cannot replace the fixed-margin headline.

## 5. One shared simulation loop and durable raw schema

For every core/sensitivity dataset, calculate all cheap quantities while `U` is in memory, write scalar results, then discard `U`.  This makes the Exp. 4 frontier, the Chapter-3 comparison, and Exp. 6 Phase 6A share data generation without storing multi-gigabyte arrays.

Use the q grid `Q = {0.55,0.60,0.65,0.70,0.75,0.80,0.85}`; `q=0.60` remains the frozen current-screen baseline.

Required files:

| File | Grain | Required contents |
| --- | --- | --- |
| `exp4_raw_summary.csv` | dataset | design identifiers, seed, C02 `q=.60`, tail summaries, CvM summary, runtime/QC |
| `exp4_qprofile_raw.csv` | dataset x q | `T_chi2(q)`, count sparsity, pair-score summary; enough for Exp. 6 without resimulation |
| `exp4_calibration.csv` | reference/validation draw | d=6 threshold provenance for every q and operating point |
| `exp4_frontier.csv` | cell | power with binomial interval, threshold/version, power class |
| `exp4_consequence.csv` | population cell | pseudo-true parameters, ES/VaR truth and ordinary-t values, CRN MC SE, materiality flag |
| `exp4_diagnostics.csv` | cell/test | paired family-diagnostic summaries and achieved sizes |
| `exp4_report.md` | report | maps, limitations, and exact claim-evidence links |

Every dataset-level file includes `scenario_id, d, partition, nu1, nu2, scale, rho, N, dgp, rep, seed, code_version`.  The seed must depend only on the stable cell identifier and replicate, never on worker order.  Store no raw `U` by default; a later diagnostic can regenerate it exactly from the seed.

## 6. Tests and metrics included on the same datasets

### Formal decisions

1. **C02 screen** (`T_chi2`, `q=.60`): primary homogeneous-tail screen.  Report the two operating points in Section 3.
2. **Corrected CvM exchangeability baseline:** apply `copula::exchTest` per pair with its Monte-Carlo argument `N=999`, calculate p-values as `(1 + exceedances)/(N+1)`, BH-adjust across the 15 pairs, and set the dataset decision to `any(p_BH <= .05)`.

The CvM dataset decision is calibrated on a d=6 null panel, but is evaluated only on the predeclared paired **head-to-head panel** `(2,8)/(5,8)/(8,15) x rho=.3/.7 x N=500/1000`, plus the relevant Gaussian and ordinary-t nulls.  It is not run over all 69,000 frontier datasets unless the F0 timing shows that doing so is genuinely cheap.  The prior `exchTest(N=50)` plus BH result is not evidence of power and must not be recycled as such.

### Explanatory diagnostics, not a new winner contest

3. **Tail dependence curves:** pairwise and within/between summaries of `chi(u)` and `bar_chi(u)` at `u in {.85,.90,.95}`.  These show tail existence/depth, not grouped-t selection by themselves.
4. **Calibrated Gaussian-tail gate:** preserve the Chapter-3 Gaussian residual construction as a raw score, but do not use the old `max_u R_chi(u) > 1.96` rule.  If a binary decision is reported, calibrate the maximum-over-u statistic from the d=6 Gaussian reference simulations.  This corrects the selection effect identified in review.
5. **Likelihood criteria:** do not run Gaussian/t/GTC MLE/BIC on every frontier replicate.  A small, predeclared sentinel subset may report it as a descriptive Chapter-3 bridge; it is not a power competitor in this contract.

The three-family presentation is hierarchical and descriptive unless all gates are calibrated: Gaussian-tail evidence first; then C02 tail-heterogeneity evidence.  The impossible/incoherent pattern “Gaussian gate not rejected, C02 rejected” is retained as an explicit diagnostic category rather than forced into a model label.

## 7. Gates and interpretation

### F0 — smoke

One `(2,8), rho=.7, N=500` GTC dataset and one t-null dataset.  Verify each q statistic, the corrected CvM p-value resolution, tail summaries, deterministic seed recreation, and the output schema.

### F1 — calibration

Advance only if d=6 C02 and CvM validation rows are complete, finite, and their achieved sizes are reported with intervals.  A test that is not size-valid remains a diagnostic score, not a formal rejection rate.

### F2 — core frontier

The core grid is valid only if all 69,000 grouped-t rows complete or missing rows are explicitly enumerated.  Report power, not a generic “success rate.”  The corrected CvM head-to-head panel is separately valid only if its `exchTest(N=999)` p-values, null size, and paired rows are complete.

### F3 — oracle/consequence overlay

Join only cells with matching `d`, partition, scale, degrees of freedom, and `N`.  Never put d=9 screen power and d=6 risk/oracle values in the same panel.

Required map categories:

| C02 power | ES materiality | interpretation |
| --- | --- | --- |
| high | material | detected-and-harmful |
| low | material | missed-and-harmful; central limitation |
| low | non-material | missed-within-this-risk-definition |
| high | non-material | conservative detection |

“High” means the predeclared lower 95% power limit is at least 0.90; “low” means the upper limit is below 0.90; otherwise mark the cell indeterminate.

### Stop rules

Do not expand to a full fitted-likelihood grid.  Stop after the core report for manual review.  If the oracle blocks 0.90 in a cell, record a data-limit result rather than treating C02 underperformance as a reason to retune q.  Exp. 6 is the only sanctioned next signal-side redesign and is governed by its own contract.

## 8. Expected budget and claim boundary

The C02/q-profile calculations add little cost once a dataset is generated.  The corrected CvM is time-profiled in F0 and restricted to its paired head-to-head panel unless it is genuinely cheap; likelihood fitting and risk Monte Carlo are explicitly decoupled from the 69,000 finite-sample loop.

The supported conclusion is a qualified d=6 balanced-partition frontier.  It does not establish a universal grouped-t classifier, a real-data capital recommendation, or a comparison to uncalibrated Chapter-3 residual/CvM decisions.
