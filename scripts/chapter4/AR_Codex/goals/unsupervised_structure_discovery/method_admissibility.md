# Method Admissibility Notes

These notes are written before the goal-local pilot implementation. A method is allowed into pilot only if it estimates a quantity that is null-invariant under ordinary t or Gaussian copulas and plausibly changes under grouped degrees of freedom.

## `ar_v04_boot`

- Population quantity: absolute pairwise asymmetry log-ratio after variance shrinkage, bootstrapped and aggregated as a median distance.
- Null behavior: under ordinary t with common df, each bivariate copula margin is exchangeable after conditioning on the pair correlation, so the directional asymmetry should be centered near zero.
- Grouped-t behavior: different df groups should create directional tail imbalance because variables attached to heavier-tailed latent scales enter pairwise extremes differently.
- Sigma protection: uses pairwise directional comparisons rather than raw co-exceedance magnitude; still vulnerable to sign and strength of correlation.
- Aggregation loss: bootstrap median discards direction, uncertainty, and whether a pair is consistently asymmetric or only noisy.
- Failure risk: absolute distances can form apparent clusters under ordinary t or Gaussian nulls, so selected `K > 1` is not evidence without null calibration.

## `ar_c02_region_boot`

- Population quantity: correlation-aware multi-quantile asymmetry distance using folded regions for positive pairs and alternative regions for negative pairs.
- Null behavior: under a common-df t copula, signed asymmetry should remain null-invariant after choosing the region appropriate for the pairwise correlation sign.
- Grouped-t behavior: different df groups should produce consistent directional imbalance across quantile levels.
- Sigma protection: region choice reduces sign-related artifacts, and multi-quantile aggregation avoids reliance on one threshold.
- Aggregation loss: converts a signed multi-threshold profile to one pair distance, losing which variable is heavier-tailed.
- Failure risk: previous AR_Codex synthesis shows C02 can improve tree geometry but still has low selected-structure ARI.

## `signed_ar_score`

- Population quantity: a variable-level latent tail-heaviness coordinate estimated from all signed pairwise asymmetry equations over several quantiles.
- Null behavior: under ordinary t or Gaussian copulas, all variable coordinates should be equal up to sampling noise.
- Grouped-t behavior: variables sharing the same df should have similar coordinates; lower- and higher-df groups should separate along the coordinate.
- Sigma protection: estimates a global additive coordinate from signed pair equations instead of raw pair distances, reducing pair-specific correlation geometry.
- Aggregation loss: compresses each variable to one coordinate and can discard non-monotone pair information.
- Failure risk: if grouped-t effects are not well represented by one additive coordinate, middle and high df groups can collapse.

## `tail_gaussian_residual`

- Population quantity: each variable's full row profile of upper/lower pairwise co-exceedance residuals after subtracting a Gaussian copula expectation with the same Kendall-implied correlation.
- Null behavior: Gaussian null residuals should be centered near zero; ordinary t residuals should be broadly exchangeable across variables when df is common.
- Grouped-t behavior: variables in heavier-tailed df groups should have distinct residual profiles across partners and quantile levels.
- Sigma protection: each pair is standardized against its own estimated correlation, so raw Sigma strength is not directly clustered.
- Aggregation loss: symmetric co-exceedance residuals discard direction and can miss exchangeability asymmetry.
- Failure risk: residual profiles can still be dominated by finite-sample tail noise at weak correlation or by row-specific Sigma geometry.

## `df_profile_bic`

- Population quantity: saturated grouped-t fitted df profile, clustered by log-df distance, with grouped evidence scored by BIC gain of saturated grouped-t over one-group t.
- Null behavior: under ordinary t, saturated df estimates should be equal in population and BIC should not favor many df parameters; under Gaussian, fitted df should be large and weakly structured.
- Grouped-t behavior: saturated df estimates should be close for variables sharing a true df and separated across true groups.
- Sigma protection: `fitgStudentcopula()` jointly estimates the scale/correlation parameters, so df evidence is not based on raw dependence magnitude alone.
- Aggregation loss: clustering `log(df_hat)` discards pairwise uncertainty and likelihood curvature.
- Failure risk: saturated df estimation is slow and unstable; BIC may detect "some grouped-t evidence" without recovering the exact partition.

## `hybrid_signal`

- Population quantity: an average of scaled C02 asymmetry distance, signed AR coordinate distance, and Gaussian tail-residual profile distance.
- Null behavior: all three components should lack coherent block structure under common-df t or Gaussian nulls after calibration.
- Grouped-t behavior: a real grouped-t structure should appear in more than one evidence channel, improving robustness over any single noisy component.
- Sigma protection: combines directional AR, variable-level signed scoring, and correlation-standardized tail residuals.
- Aggregation loss: scaling and averaging can hide a component-specific warning, such as a strong null artifact in one channel.
- Failure risk: if components fail for different reasons, averaging can dilute the only useful signal rather than improve it.

## Rejected Direct Pilot Candidate: Pairwise Bivariate BIC Graph

- Population quantity: pairwise BIC improvement from bivariate two-df grouped-t over ordinary bivariate t.
- Admission decision: rejected as a full pilot candidate after a pre-coding probe.
- Reason: one `N = 500` grouped replicate took about 152 seconds for all 36 pairs and gave noisy evidence with higher mean BIC improvement within true groups than between groups.
- Possible future use: a confirmation diagnostic on a small set of candidate boundary pairs, not a broad discovery method.
