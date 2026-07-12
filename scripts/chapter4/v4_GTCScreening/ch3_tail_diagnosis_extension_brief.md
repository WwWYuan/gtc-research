# Chapter 3 tail-diagnosis extension — discussion brief, not an execution contract

**Priority:** 3.  This is intentionally not a frozen formal contract.  Revisit it after the oracle and Exp. 4 frontier, which may change the most informative cells and the final heterogeneity test.

## The connected three-family story

The clean diagnostic logic is two gates, not one omnibus “best model” statistic:

1. **Tail-existence gate:** is a Gaussian copula adequate?  Gaussian has asymptotically zero tail dependence; ordinary t and grouped-t do not.
2. **Tail-heterogeneity gate:** conditional on non-Gaussian tail evidence, is one common t mechanism adequate or is there evidence of grouped-t tail heterogeneity?

This gives the reader an interpretable path:

| Gaussian-tail gate | C02 heterogeneity gate | diagnosis |
| --- | --- | --- |
| not rejected | not rejected | Gaussian-compatible |
| rejected | not rejected | ordinary-t-compatible tail dependence |
| rejected | rejected | grouped-t tail heterogeneity evidence |
| not rejected | rejected | incoherent/boundary case; report, do not force a class |

The gate logic does not make likelihood AIC/BIC a ground-truth classifier.  The Chapter-3 finding that GTC can overfit ordinary-t remains a warning, not a failure to hide.

## Metrics worth keeping

1. **`chi(u)` and `bar_chi(u)` curves** at `u={.85,.90,.95}`: descriptive evidence of tail existence and depth; show within- and between-group distributions, not only global means.
2. **Calibrated maximum Gaussian-tail residual:** retain the current residual as a score, but calibrate `max_u R_chi(u)` on d=6 Gaussian simulations.  The old single-point `1.96` cutoff after maximising over `u` over-rejects and should not be reused.
3. **C02 `T_chi2` at q=.60:** the heterogeneity gate; Exp. 4 supplies its fresh d=6 calibration.  Exp. 6 can later provide a calibrated multi-depth replacement if it passes confirmation.
4. **Corrected CvM exchangeability:** retain it as a full-copula benchmark, with `copula::exchTest(N=999)` per pair and BH across 15 pairs.  Its earlier `exchTest(N=50)` p-value resolution made the BH conclusion mechanically uninformative.  The new result may still be low power, but then it will be credible.
5. **Model likelihood summaries:** Gaussian/t/GTC log likelihood, AIC, BIC, fit warning/convergence rate, and fitted df.  Run on a small sentinel panel only; show the known t-versus-GTC overfitting behavior rather than using it as the primary test.
6. **Oracle O2 power/KL:** this is the upper-information context for the heterogeneity gate, not a routine Chapter-3 diagnostic.
7. **Runtime:** report generation, tail diagnostics, corrected CvM, C02, and fitting separately.  It is needed to motivate a cheap diagnostic screen honestly.

## Suggested shared cells

Use the exact d=6 cells that join the oracle and Exp. 4:

- grouped-t `(2,8)` as a clear positive control;
- grouped-t `(5,8)` as an intermediate case;
- grouped-t `(8,15)` as the hard high-nu case;
- their KL-matched ordinary-t nulls; and
- Gaussian with matched scale.

Start with balanced `3+3`, equicorrelation `rho=.7`, `N={200,500,1000}`; use the Exp. 4 `rho=.3` and `AR1_0.75` cells as robustness checks, not a second full Chapter-3 grid.  Every comparison must label `d=6` and the partition, because it is not numerically interchangeable with the d=9 screening studies.

## Test recommendation at this point

Use C02 as the current heterogeneity test, corrected CvM as the conventional full-copula benchmark, and calibrated Gaussian-tail residual as the Gaussian gate.  This is a compact, interpretable set with distinct roles.  I do **not** recommend adding Pearson divergence, many tail-CvM variants, or a large test tournament now: they would multiply calibration work without answering a different decision question.

If Exp. 6 succeeds, replace only the C02 heterogeneity gate with the validated multi-depth statistic; keep the other two gates untouched.  If it fails, the three-family story still stands and has a clear information-boundary explanation from the oracle.

## Open items to settle after Exp. 4

- whether the Gaussian-tail gate should be a simulation-only diagnostic or a deployable rank-based bootstrap test;
- whether the selected Exp. 4 sentinel likelihood subset has enough stable convergence to include in the thesis;
- whether `5%` ES error remains the right materiality threshold after examining its fixed 2% sensitivity report;
- whether a low-correlation missed-and-harmful cell requires a stronger limitation statement.

No new Chapter-3 simulation should be launched solely for this brief.  The shared Exp. 4 runner first produces the paired evidence needed to freeze a later Chapter-3 extension.
