# AR_Codex V2 Fixed-Sigma Report

Generated: 2026-06-10 17:44:06 CEST

## Experiment Settings

- Run mode: `quick`
- Sample size per replicate: `80`
- Replicates: `2`
- Bootstrap distance replicates: `4`
- Benchmark: `V02` absolute-deviation transform
- Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`
- Inactive methods excluded: `V06, V08, V10`
- V09b epsilon: `0.1`

## Summary Table

 method benchmark_v2 ARI_knee_mean ARI_bic_mean oracle_ARI_mean separation_mean
   V09a        FALSE    0.09442724           NA      0.13143382     0.127237828
   V09b        FALSE    0.04285714           NA     -0.02916667     0.050000000
    V02         TRUE    0.01882353           NA     -0.05882353     0.064256965
    V03        FALSE   -0.02941176           NA     -0.02941176    -0.001336259
    V07        FALSE   -0.04166667           NA     -0.04166667     0.019854888
    V05        FALSE   -0.05729167           NA     -0.03125000     0.052097339
    V04        FALSE   -0.08214286           NA      0.08437500     0.041897705
    V01        FALSE   -0.17027864           NA     -0.21764706     0.002132944
 runtime_sec_mean failure_rate
           0.0025            0
           0.0065            0
           0.0030            0
           0.0025            0
           0.0090            0
           0.0215            0
           0.0025            0
           0.0025            0

Full CSV summary: `scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv`.

## Group Structure Outputs

- Replicate CSVs include `S_true`, `S_oracle`, `S_star_knee`, and `S_star_bic`.
- `v2_benchmark_replicates.csv` records benchmark V02 group structures explicitly.
- Raw `.rds` files preserve vector/list structures.

## Notes

- `ARI` remains a backward-compatible alias for `ARI_knee`.
- If `V09b` is too noisy with epsilon 0.1, the next planned adjustment is testing a larger epsilon.