# Method 3 Uncertainty v3 Playground Agent Notes

This folder is a playground for fast exploration, not a reusable production
pipeline. Keep changes local to this folder unless the user explicitly asks to
promote a helper into `scripts/chapter4/AR_Codex/R/`.

## Main File

- `method3_uncertainty_v3_playground.Rmd`
- Rendered HTML:
  - `method3_uncertainty_v3_playground.html`
  - `method3_uncertainty_v3_playground_compile.html`
- Generated outputs:
  - `output/*.csv`
  - `output/figures/*.png`
  - `output/cache/bic_*.rds`

The generated `output/` files are research artifacts. Do not delete or clean
them unless the user asks.

## Research Purpose

The playground tests whether the full bootstrap distance distribution
`D_ij^(b)` adds useful diagnostic information beyond the median bootstrap
distance matrix.

The current smoke design is:

- dimension `d = 9`
- grouped-t truth: `gt_large_gap`, with degrees of freedom
  `(2, 2, 5, 5, 10, 10, 25, 25, 25)`
- null truth 1: ordinary t-copula with `nu = 5`
- null truth 2: Gaussian copula
- correlation matrix: positive equicorrelation with `rho = 0.7`
- variants: `V01`, `V04`, `C01_V07_V01`, `C02_V07_V04`, `V09a`
- full-run size: `N = 1000`, `B = 50`, `R = 3`
- grouped-t ARI K-grid: `K = 2:8`
- Jaccard cut: `K = 4`
- BIC smoke: `C02_V07_V04` median tree, replicate 1, `K = 1:8`

For t and Gaussian nulls, true `K = 1`. The grouped template
`(1,1,2,2,3,3,4,4,4)` is only a pseudo-template for distance and null
Jaccard diagnostics. Do not treat pseudo-template ARI as truth recovery.

## Important Objects

- `D_array`: full bootstrap distance array,
  `D_array[i, j, b] = D_ij^(b)`.
- `D_median`: median bootstrap distance matrix,
  `median_b D_ij^(b)`.
- `distance_long`: one row per pair and bootstrap draw.
- `pair_summary`: pair-level mean, median, bootstrap SD, IQR, q05, q90, q95.
- `effect_summary`: between-minus-within contrasts and
  `Pr(D_between > D_within)`.
- `ari_k_long`: grouped-t only, ARI of median-tree cuts at `K = 2:8`.
- `mean_overall_k_ari`: grouped-t only, mean ARI over `K = 2:8`.
- `jaccard_variable`: Yu-style variable Jaccard at fixed `K = 4`.
- `smin_profile`: Yu-style `S_min(K)` over `K = 2:8`.
- `bic_profile`: BIC smoke results for candidate `K = 1:8`.

## Section Map

1. `Design`
   Defines truth cases, variants, K grids, and output folders.

2. `Helper Functions`
   Local helper functions for pair tables, bootstrap indices, tree cuts,
   distance bootstrapping, Jaccard, Yu `S_min`, and BIC smoke fits.

3. `Run Simulation And Bootstrap Distances`
   Simulates datasets and computes all bootstrap distance arrays.

4. `Distance Distribution Diagnostics`
   Computes pair-level bootstrap summaries and within-vs-between contrasts.

5. `One-Sample Distribution Matrix`
   Shows median, IQR, and q95 matrices for one grouped-t C02 example.

6. `Pairwise q95 Heatmap`
   Shows q95 bootstrap distance heatmaps, averaged over replicates.

7. `C01 vs C02 Mean-over-K ARI`
   Tests tree geometry by averaging grouped-t ARI over `K = 2:8`.

8. `C01 and C02 Median-tree Dendrograms`
   Shows grouped-t median-distance dendrograms for C01 and C02 across all
   three replicates. Titles include `ARI(K=4)` and `meanK`; dashed red line
   marks the `K = 4` cut.

9. `Yu-style Variable Jaccard`
   Reports variable-level bootstrap stability. Grouped-t has truth-reference
   and median-tree-reference Jaccard. Nulls have median-tree and
   pseudo-template diagnostic Jaccard only.

10. `Yu S_min Stability Profile`
    Reports cluster-level minimum Jaccard stability over candidate K.

11. `BIC Smoke Check`
    Runs a bounded BIC profile. It is not a replacement for the resumable BIC
    queue.

## How To Render

From the repository root:

```sh
Rscript -e 'rmarkdown::render("scripts/chapter4/AR_Codex/playground/method3_uncertainty_v3_playground.Rmd", output_file = "method3_uncertainty_v3_playground_compile.html", output_dir = "scripts/chapter4/AR_Codex/playground", params = list(compile_only = TRUE, run_bic = FALSE), envir = new.env(parent = globalenv()))'
```

Full run:

```sh
Rscript -e 'rmarkdown::render("scripts/chapter4/AR_Codex/playground/method3_uncertainty_v3_playground.Rmd", output_file = "method3_uncertainty_v3_playground.html", output_dir = "scripts/chapter4/AR_Codex/playground", params = list(compile_only = FALSE, run_bic = TRUE, N = 1000, B = 50, R = 3, rho = 0.7), envir = new.env(parent = globalenv()))'
```

Always run the compile-only render before a full render after editing code.

## BIC Notes

The BIC smoke section caches each fit in `output/cache/bic_*.rds`. The current
BIC helper uses `fitgStudentcopula(..., scale = NULL)` and a limited warm-joint
strategy. If the user wants production BIC evidence, use the existing queue
system under `scripts/chapter4/AR_Codex/R/ar_bic_queue.R` instead of expanding
this playground section.

## Common Modification Rules

- Keep explanatory text in English.
- Add local exploratory helpers inside the Rmd unless reuse is explicitly
  requested.
- Do not compute ARI for t/Gaussian nulls against the pseudo-template.
- If adding a null diagnostic using pseudo labels, label it as pseudo-template
  and not truth.
- If adding a new variant, update `variants`, relevant plot labels, and any
  section text that says "five variants".
- If changing `K_jaccard`, update the explanatory text around Jaccard and
  dendrogram cut lines.
- If changing `rho`, update both the parameter and the design prose.
- If changing BIC scope, consider runtime first. Full BIC should generally move
  to the queue pipeline.

## Current Caveats

- `R = 3` is for smoke exploration only. Treat trends as hypotheses.
- Gaussian BIC is fit with grouped-t machinery as a diagnostic, so interpret it
  as a null-screening check, not a formal Gaussian-vs-t model comparison.
- `V09a` has a different raw distance scale than the other variants; compare it
  by faceted plots or standardized summaries, not raw pooled magnitude alone.
- `output/` is generated. The Rmd is the primary editable artifact.
