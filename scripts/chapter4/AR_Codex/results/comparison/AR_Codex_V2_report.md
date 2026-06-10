# AR_Codex V2 Fixed-Sigma Report

Generated: 2026-06-10 23:50:13 CEST

## Experiment Settings

- Run mode: `full`
- Sample size per replicate: `1000`
- Replicates: `20`
- Bootstrap distance replicates: `100`
- Benchmark: `V02` absolute-deviation transform
- Active methods: `V01, V02, V03, V04, V05, V07, V09a, V09b`
- Inactive methods excluded: `V06, V08, V10`
- V09b epsilon: `0.1`
- BIC timeout per fit: `1` seconds
- Rows with unavailable BIC-selected K: `160` of `160`

## Summary Table

 method benchmark_v2 ARI_knee_mean ARI_bic_mean oracle_ARI_mean separation_mean
    V01        FALSE    0.21555343           NA       0.2601103      0.02047797
    V04        FALSE    0.20609489           NA       0.2063419      0.03570894
   V09b        FALSE    0.19264230           NA       0.2231250      0.19773333
   V09a        FALSE    0.18197200           NA       0.1835417      0.15897169
    V05        FALSE    0.15568574           NA       0.1500368      0.02238365
    V07        FALSE    0.15067564           NA       0.2225429      0.05053594
    V03        FALSE    0.13446442           NA       0.1776593      0.03872680
    V02         TRUE    0.07223463           NA       0.1322181      0.04038551
 runtime_sec_mean failure_rate
          7.64065            0
          7.63765            0
          7.61215            0
          7.62520            0
          8.40625            0
         17.62385            0
          7.64035            0
          7.63405            0

Full CSV summary: `scripts/chapter4/AR_Codex/results/comparison/v2_all_method_summary.csv`.

## Group Structure Outputs

- Replicate CSVs include `S_true`, `S_oracle`, `S_star_knee`, and `S_star_bic`.
- `v2_benchmark_replicates.csv` records benchmark V02 group structures explicitly.
- Raw `.rds` files preserve vector/list structures.

## Notes

- `ARI` remains a backward-compatible alias for `ARI_knee`.
- Full-mode BIC fitting was attempted by default. Timed-out or failed grouped-t BIC fits are recorded as `NA` for `K_bic`, `S_star_bic`, and `ARI_bic`.
- If `V09b` is too noisy with epsilon 0.1, the next planned adjustment is testing a larger epsilon.