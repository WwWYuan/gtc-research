# AR_Codex V2 Random-Rho Unit-Ball Report

Generated: 2026-06-10 18:43:44 CEST

- Run mode: `quick`
- Methods: `V05, V07, C02_V05_V07`
- Sample size per replicate: `80`
- Replicates: `2`
- Bootstrap distance replicates: `4`

## Sigma Diagnostics

 rep symmetric unit_diagonal    min_eigen jitter positive_definite
   1      TRUE          TRUE 0.0006127105  1e-06              TRUE
   2      TRUE          TRUE 0.0030301450  1e-06              TRUE

## Summary

      method    ARI_mean     ARI_sd ARI_knee_mean ARI_knee_sd ARI_bic_mean
 C02_V05_V07 -0.17142857 0.04040610   -0.17142857  0.04040610  -0.06451613
         V05 -0.07142857 0.15152288   -0.07142857  0.15152288  -0.06451613
         V07 -0.05263158 0.07443229   -0.05263158  0.07443229  -0.11111111
 ARI_bic_sd oracle_ARI_mean oracle_ARI_sd runtime_sec_mean runtime_sec_sd
         NA     -0.20000000    0.00000000          42.8895       47.81385
         NA     -0.04503676    0.01949743          42.6720       48.14549
         NA     -0.12500000    0.13258252          42.7365       47.95527
 nan_count_mean nan_count_sd separation_mean separation_sd failure_rate
              0            0     -0.06953895    0.05241163            0
              0            0     -0.05901949    0.01561696            0
              0            0     -0.12168064    0.05524156            0