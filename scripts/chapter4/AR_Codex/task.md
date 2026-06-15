# AR_Codex Task Tracker

Last updated: 2026-06-15

## Current Branch and Scope

- Branch: `codex/ar-codex-analysis-v2`.
- Current workstream: Method 3 uncertainty-v2 report revision.
- User-facing report:
  - `scripts/chapter4/AR_Codex/report/method3_uncertainty_v2_report.tex`
  - `scripts/chapter4/AR_Codex/report/method3_uncertainty_v2_report.pdf`
- Report support script:
  - `scripts/chapter4/AR_Codex/scripts/61_uncertainty_v2_report_assets.R`
- Generated report assets:
  - `scripts/chapter4/AR_Codex/report/generated/`
  - `scripts/chapter4/AR_Codex/report/figures/`

## Important Completed Gates

### AR-Codex V2 Fixed-Sigma

- Tier B fixed-Sigma completed with Layer 1, BIC queue/merge, and selected-structure nu/MAE queue.
- Tier A fixed-Sigma completed with Layer 1, BIC queue/merge, and selected-structure nu/MAE queue.
- Active Tier A methods included `V01`, `V02`, `V03`, `V04`, `V05`, `V07`, `V09a`, and `V09b`.
- Earlier exploratory report conclusion: Method 3 is informative and cheap, but tree recovery is moderate and not a standalone grouped-t recovery method.

### Bootstrap Uncertainty V1

- Positive-Sigma bootstrap uncertainty run completed for `equicorr_030`, `equicorr_085`, `ar1_075`, and `block_075_025`.
- Methods included `V01`, `V03`, `V04`, `V07`, and `V09a`.
- BIC and nu re-estimation were intentionally outside this v1 uncertainty run.

### Method 3 Uncertainty V2 Layer 1

- Production Layer 1 artifacts exist under:
  - `scripts/chapter4/AR_Codex/results/bootstrap_uncertainty_v2/production/`
- Main settings:
  - scenarios: `equicorr_neg_005`, `equicorr_neg_010`, `ar1_neg_075`, `signed_factor_050`
  - truth cases: `gt_small_gap`, `gt_medium_gap`, `gt_large_gap`, `t_small_nu`, `t_large_nu`
  - sample sizes: `1000`, `500`, `200`
  - methods: `V01`, `V03`, `V04`, `V07`, `V09a`, `C01_V07_V01`, `C02_V07_V04`
  - `B = 100`, `R = 20`, complete linkage
- Validation status:
  - `validation_checks.csv`: all rows passed dimension, finite-value, shared-index, stored-row-index, bootstrap-cluster, and no-BIC/no-nu checks.
- Positive baseline audit:
  - v1 positive baseline inputs were readable and had `U` and `D_array`.
  - They are not fully comparable to v2 Layer 1 because they lack combined variants, deterministic subsample fields, and some v2 diagnostics.

### Method 3 Uncertainty V2 Reduced Confirmation

- Approved reduced confirmation set:
  - scenarios: `ar1_neg_075`, `signed_factor_050`, `equicorr_030`
  - negative/mixed methods: `V01`, `V07`, `C01_V07_V01`, `C02_V07_V04`
  - positive baseline methods: `V01`, `V07`
  - truth cases: `gt_large_gap`, `t_small_nu`, `t_large_nu`
  - sample size: `n = 1000`
- BIC confirmation artifacts:
  - `scripts/chapter4/AR_Codex/results/bic_queue/uncertainty_v2_confirm/`
  - all reported BIC confirmation jobs in the reduced set completed successfully.
- Nu/MAE confirmation artifacts:
  - `scripts/chapter4/AR_Codex/results/nu_queue/uncertainty_v2_confirm/`
  - all reported nu confirmation jobs in the reduced set completed successfully.

### 2026-06-15 Report Revision

- Rewrote the uncertainty-v2 report as a continuation of `ar-codex-v2-exploratory-report.tex`.
- Report structure now follows:
  1. experiment setting
  2. short method-variant descriptions
  3. metric table
  4. bootstrap distance uncertainty
  5. Yu-style three-layer stability: method, cluster, variable
  6. Sigma/sign robustness
  7. ordinary t-copula null signatures
  8. BIC/Knee-WCSS confirmation with K range and K-error first
  9. discussion, critical remarks, next steps, artifact map
- New generated figures:
  - `uncertainty_iqr_by_sample_size.png`
  - `sigma_method_ari_n1000.png`
  - `tnull_vs_grouped_knee_k_n1000.png`
  - `variable_stability_grouped_n1000.png`
- Verification:
  - `Rscript scripts/chapter4/AR_Codex/scripts/61_uncertainty_v2_report_assets.R`
  - `pdflatex` twice from `scripts/chapter4/AR_Codex/report/`
  - PDF rendered with bundled Poppler for visual QA.

## Current Report Conclusions

- Bootstrap utility is the main contribution: the full `D_ij^(b)` object exposes distance uncertainty, diffuse cluster blocks, unstable variables, and false multi-cluster behavior under t-null cases.
- Negative/mixed Sigma robustness is conditional:
  - `C01_V07_V01` is strongest under `ar1_neg_075`.
  - `C02_V07_V04` is stronger under `signed_factor_050` and some confirmation summaries.
  - weak negative equicorrelation scenarios are near no-signal and should not drive the final method choice.
- Ordinary t-copula null cases still often select multiple clusters under Knee-WCSS and about two clusters under BIC. Selected `K > 1` alone is not sufficient evidence for grouped-t structure.
- V09a is included in the null-signature loop, but its distance level alone does not cleanly separate ordinary t-copula from grouped-t cases.
- BIC and selected-structure nu estimation remain downstream confirmation layers, not the primary diagnostic.

## Important TODOs

1. Add exact mean-over-K ARI to uncertainty-v2 Layer 1 summaries.
   - Current production summaries retain oracle ARI and Knee-WCSS selected ARI, but not the earlier report's exact mean ARI over candidate cuts.
   - Needed before making a final C01-versus-C02 selection claim based on both oracle ARI and mean-K ARI.

2. Produce a fully comparable positive baseline for the five focus methods.
   - Needed scenarios: at least `equicorr_030`; optionally `equicorr_085` or the earlier fixed positive `rho = 0.8` design.
   - Needed methods: `V01`, `V04`, `V09a`, `C01_V07_V01`, `C02_V07_V04`.
   - Current `equicorr_030` evidence is available only in the reduced BIC confirmation layer for `V01` and `V07`, not as a full five-method Layer-1 comparison.

3. Extend reduced BIC/nu confirmation if V04 and V09a remain central.
   - Current confirmation set does not include `V04` or `V09a`.
   - Add them only if the next report version needs downstream confirmation for shrinkage or exchangeability-score diagnostics.

4. Add a compact t-null exchangeability-specific diagnostic if stronger t-vs-grouped-t claims are needed.
   - V09a is already in Layer 1 summaries.
   - A stronger test should compare t-null and grouped-t co-clustering structure, selected-K stability, and V09a score distribution under the same Sigma scenarios.

5. Keep variable-level stability in the thesis-facing version.
   - It makes the bootstrap utility argument concrete.
   - Current report uses a compact generated variable-stability figure.

## Notes for Future Runs

- Do not rerun long simulations just to update prose.
- For production compute, use gate-based logging and write compact status to this file.
- Keep BIC and nu queues decoupled from Layer 1.
- Treat `Output/`, thesis figures, and unrelated Rmd files as generated/user artifacts unless explicitly targeted.
