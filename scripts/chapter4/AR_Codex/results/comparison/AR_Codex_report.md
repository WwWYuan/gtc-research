# AR_Codex Report

Generated: 2026-06-10 03:19:06 CEST

## Experiment Settings

- Run mode: `full`
- Sample size per replicate: `250`
- Replicates: `5`
- Bootstrap distance replicates: `15`
- q grid: `0.5, 0.6, 0.7, 0.8, 0.85, 0.9`
- Linkage: `complete`
- K range: `2, 3, 4, 5, 6, 7`
- True dof vector: `2, 2, 5, 5, 8, 8, 15, 15, 15`

## Codebase Inventory Summary

- Existing Method 3 is wrapped from `Script/chapter4/AR method pipline script.R` without editing upstream code.
- The benchmark uses D1 log-ratio distance, median bootstrap aggregation, complete linkage, and Knee-WCSS K-selection.
- Method 2 CCC/CD comparisons exist in exploratory chapter 4 files but not as clean reusable runners; Method 1 was not found as a clean runner.

## Method Definitions

- `M3_benchmark`: existing median-bootstrap AR Method 3 wrapper.
- `V01`-`V10`: standalone variants defined in `SPEC.md` and implemented in `R/ar_distances.R`.
- `C01_combined`: evidence-based combination of V07 correlation-aware regions, V09 exchangeability scoring, and V05 multi-q inverse-variance weighting.

## Summary Table

       method  ARI_mean oracle_ARI_mean separation_mean runtime_sec_mean
          V09 0.2174268       0.1929412      0.11196045           0.0088
          V03 0.1907461       0.1425000      0.04056755           0.0092
 M3_benchmark 0.1812500       0.2223529      0.03402154           0.0228
          V01 0.1812500       0.2223529      0.01674373           0.0232
          V07 0.1691346       0.1537500      0.06716101           0.1208
          V10 0.1484203       0.2272794      0.02132341           0.1892
 failure_rate
            0
            0
            0
            0
            0
            0

Full CSV summary: `scripts/chapter4/AR_Codex/results/comparison/all_method_summary.csv`.

## Interpretation

- Best mean ARI in this run: `V09` (0.2174).
- C01 mean ARI: 0.1151; benchmark mean ARI: 0.1812.
- Oracle-K ARI is reported because selected-K instability can obscure pairwise distance quality.
- The combined method was not assumed to dominate; it was tested as one evidence-based combination and should be judged by the final summary table.

## Plots

- `plots/comparison/all_ari_boxplot.png`
- `plots/comparison/all_selected_k.png`
- `plots/comparison/all_mean_distance_heatmaps.png`
- `plots/comparison/all_coclustering_heatmaps.png`
- `plots/comparison/all_within_between_distance.png`
- `plots/comparison/all_runtime.png`
- `plots/comparison/all_failure_nan_zero.png`

## Limitations

- AIC selection is disabled by default because repeated `fitgStudentcopula()` calls are expensive and can fail in small samples.
- Full production-scale thesis simulations would need larger `n`, `B`, and `reps` than this isolated staged run.
- The current simulation uses positive equicorrelation, so V07's negative-correlation NW/SE branch is implemented but rarely activated.

## Recommended Next Steps

- Re-run with larger `AR_CODEX_SETTINGS` if compute budget allows.
- Enable AIC selection for a smaller subset to compare K-selection behavior against the original Method 3 scripts.
- If Method 2 needs numeric comparison, extract a clean parameterized runner from the exploratory Rmd/script first.