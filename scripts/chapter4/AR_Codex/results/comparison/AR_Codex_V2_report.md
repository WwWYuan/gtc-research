# AR_Codex V2 Fixed-Sigma Report

Generated: 2026-06-10 18:39:26 CEST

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
   V09a        FALSE    0.09442724   0.13290323      0.13143382     0.127237828
   V09b        FALSE    0.04285714   0.02702703     -0.02916667     0.050000000
    V02         TRUE    0.01882353   0.01882353     -0.05882353     0.064256965
    V03        FALSE   -0.02941176   0.02736842     -0.02941176    -0.001336259
    V07        FALSE   -0.04166667   0.00000000     -0.04166667     0.019854888
    V05        FALSE   -0.05729167  -0.03225806     -0.03125000     0.052097339
    V04        FALSE   -0.08214286   0.13921902      0.08437500     0.041897705
    V01        FALSE   -0.17027864   0.02000000     -0.21764706     0.002132944
 runtime_sec_mean failure_rate
           8.9395            0
           8.6165            0
           8.8135            0
           8.7065            0
           9.3525            0
          10.2050            0
           8.7225            0
           8.9210            0

Full CSV summary: `scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv`.

## Group Structure Outputs

- Replicate CSVs include `S_true`, `S_oracle`, `S_star_knee`, and `S_star_bic`.
- `v2_benchmark_replicates.csv` records benchmark V02 group structures explicitly.
- Raw `.rds` files preserve vector/list structures.

## Notes

- `ARI` remains a backward-compatible alias for `ARI_knee`.
- If `V09b` is too noisy with epsilon 0.1, the next planned adjustment is testing a larger epsilon.