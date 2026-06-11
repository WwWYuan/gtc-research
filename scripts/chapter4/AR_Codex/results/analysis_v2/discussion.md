# AR_Codex V2 Academic Result Analysis

Generated: 2026-06-11 13:54:00 CEST

## Data Availability

- Primary fixed-Sigma evidence uses `fixed_sigma_tier_a` with 20 replicates and eight active variants: `V01,V02,V03,V04,V05,V07,V09a,V09b`.
- `C01_combined` and fixed-Sigma `C02_V05_V07` are not present in target-size Layer 1/BIC/nu queue outputs, so they are not included in fixed-Sigma numeric rankings.
- Random-rho evidence uses `V05`, `V07`, and `C02_V05_V07`.
- Random-rho BIC/nu failures remain explicit; no missing BIC result is imputed.

## Knee-WCSS vs BIC

Fixed-Sigma Tier A aggregate comparison:

```
 selection_source mean_ARI mean_K_error mean_MAE mean_RMSE
 BIC              0.2007   1.4062       2.8878   3.8212   
 Knee-WCSS        0.1485   0.9438       3.1943   4.2463   
 mean_selection_runtime_sec
 189.4253                  
   0.0000                  
```

BIC gives better average selected-structure ARI (0.201 vs 0.149) and lower downstream MAE (2.888 vs 3.194), but it has worse mean absolute K error (1.406 vs 0.944) and adds about 189.4 seconds of BIC fitting per method-replicate.

Academic interpretation: BIC is worth reporting when the objective is selected-structure quality or downstream nu estimation, but Knee-WCSS remains preferable when the objective is cheap K selection or direct K accuracy. The report should therefore separate the scientific recovery question from the operational runtime question.

Paired effect sizes, bootstrap CIs, and Wilcoxon p-values are saved in `fixed_sigma_tier_a_k_selection_paired_tests.csv`.

Relevant plots: `k_selection_ari_fixed_sigma_tier_a.png`, `k_selection_mae_fixed_sigma_tier_a.png`, and `runtime_benefit_pareto_fixed_sigma_tier_a.png`.

## Best Variant for Recovering Group Structure

The primary recovery metric is `oracle_ARI`, which evaluates the hierarchical tree at the true number of groups and removes K-selection effects. Tree-wide summaries also include best ARI over K, mean ARI over K, Fowlkes-Mallows over K, and cophenetic separation.

Fixed-Sigma Tier A tree ranking:

```
 experiment         method n  oracle_ARI_mean oracle_ARI_median oracle_ARI_sd
 fixed_sigma_tier_a V01    20 0.2601          0.2000            0.2508       
 fixed_sigma_tier_a V04    20 0.2063          0.1781            0.2020       
 fixed_sigma_tier_a V03    20 0.1777          0.1875            0.1760       
 fixed_sigma_tier_a V07    20 0.1753          0.1656            0.1800       
 fixed_sigma_tier_a V05    20 0.1472          0.1369            0.2806       
 fixed_sigma_tier_a V09a   20 0.1370          0.1176            0.1775       
 fixed_sigma_tier_a V02    20 0.1322          0.1369            0.2048       
 fixed_sigma_tier_a V09b   20 0.1116          0.0542            0.2044       
 best_ARI_mean mean_ARI_over_K_mean mean_fowlkes_mallows
 0.3378        0.1743               0.3335              
 0.3334        0.1915               0.3540              
 0.3009        0.1449               0.3058              
 0.2978        0.1468               0.3088              
 0.2416        0.0915               0.2584              
 0.2814        0.1218               0.2870              
 0.2409        0.0918               0.2572              
 0.2502        0.0878               0.2564              
 cophenetic_separation_mean distance_separation_mean layer_runtime_sec_mean
 0.0309                     0.0205                   0.1377                
 0.0603                     0.0357                   0.1317                
 0.0559                     0.0387                   0.1311                
 0.0712                     0.0499                   9.8428                
 0.0251                     0.0213                   0.8642                
 0.0988                     0.1690                   0.1301                
 0.0458                     0.0404                   0.1308                
 0.1286                     0.1886                   0.1272                
 rank_oracle_ARI rank_tree_mean_ARI
 1               2                 
 2               1                 
 3               4                 
 4               3                 
 5               7                 
 6               5                 
 7               6                 
 8               8                 
```

The best method by mean oracle ARI is `V01` (mean 0.260), while the best method by mean ARI over the full K range is `V04` (mean-over-K 0.191).

This difference matters: oracle ARI answers whether the tree contains the true grouping at the true K, while mean-over-K ARI measures whether the whole tree remains useful if K is uncertain.

Relevant plots: `oracle_ari_by_method_fixed_sigma_tier_a.png`, `ari_over_k_heatmap_fixed_sigma_tier_a.png`, `tree_cophenetic_separation_fixed_sigma_tier_a.png`, and `rank_stability_oracle_ari_fixed_sigma_tier_a.png`.

## Nu Estimation Error

Nu error is evaluated only after a selected grouping is chosen. This means MAE/RMSE reflects both grouping quality and grouped-t df estimation quality. Report it separately for `S_star_knee` and `S_star_bic`.

Fixed-Sigma Tier A nu-error ranking:

```
 experiment         method selection_source_pretty n  success_n mae_mean
 fixed_sigma_tier_a V03    BIC                     20 20        2.7478  
 fixed_sigma_tier_a V09a   BIC                     20 20        2.7608  
 fixed_sigma_tier_a V07    BIC                     20 20        2.7904  
 fixed_sigma_tier_a V01    BIC                     20 20        2.8173  
 fixed_sigma_tier_a V02    BIC                     20 20        2.9062  
 fixed_sigma_tier_a V05    BIC                     20 20        2.9530  
 fixed_sigma_tier_a V04    BIC                     20 20        3.0209  
 fixed_sigma_tier_a V09b   BIC                     20 20        3.1063  
 fixed_sigma_tier_a V07    Knee-WCSS               20 20        2.8863  
 fixed_sigma_tier_a V01    Knee-WCSS               20 20        3.1014  
 fixed_sigma_tier_a V03    Knee-WCSS               20 20        3.1262  
 fixed_sigma_tier_a V05    Knee-WCSS               20 20        3.1787  
 fixed_sigma_tier_a V09a   Knee-WCSS               20 20        3.1953  
 fixed_sigma_tier_a V09b   Knee-WCSS               20 20        3.3133  
 fixed_sigma_tier_a V02    Knee-WCSS               20 20        3.3348  
 fixed_sigma_tier_a V04    Knee-WCSS               20 20        3.4189  
 mae_median rmse_mean rmse_median max_abs_error_mean runtime_sec_mean
 2.7773     3.5708    3.7619      6.8376             31.1165         
 2.8095     3.6133    3.6619      6.3343             33.0696         
 2.8008     3.8473    3.8157      7.3542             33.1884         
 2.7508     3.7315    3.6208      6.9971             32.3464         
 2.9049     3.9168    3.9895      7.4211             32.1700         
 3.1267     3.9127    4.0539      7.1743             29.9984         
 3.0961     3.9428    3.8463      7.3536             31.1890         
 3.1247     4.0344    3.9088      7.0112             31.4180         
 2.9618     3.8804    3.8622      7.4790             32.5959         
 3.1579     4.1430    4.3501      7.9620             33.0534         
 3.0307     4.0903    3.9888      7.4700             30.4671         
 3.2949     4.2123    4.5018      7.9823             32.3011         
 3.2421     4.1626    4.2035      7.6047             32.9457         
 3.3246     4.4259    4.4491      8.0360             34.7204         
 3.3050     4.5701    4.5904      8.6677             31.4644         
 3.3974     4.4862    4.6151      8.6361             32.7096         
```

Under BIC-selected grouping, the lowest mean MAE is from `V03` (2.748). Under Knee-WCSS-selected grouping, the lowest mean MAE is from `V07` (2.886).

Relevant plots: `sample_rmse_fixed_sigma_tier_a.png` and `variable_error_heatmap_fixed_sigma_tier_a_bic.png`.

## Random-Rho Robustness

Random-rho evaluates robustness to non-exchangeable dependence geometry. It should not be read as only another method ranking; the Sigma condition number is part of the experimental condition and strongly affects BIC feasibility.

Random-rho method summary:

```
 method      n  bic_success_rate oracle_ARI_mean ARI_knee_mean ARI_bic_mean
 C02_V05_V07 20 0.7              -0.0350         -0.0516       0.0032      
 V05         20 0.7               0.0303          0.0286       0.0410      
 V07         20 0.7               0.0141          0.0061       0.0411      
 condition_number_median
 1002.956               
 1002.956               
 1002.956               
```

Within random-rho, the best mean oracle ARI among the three tested methods is `V05` (0.030), but the absolute values are low and the BIC success rate is only 0.700 for all three methods.

The random-rho BIC/nu incomplete replicates are documented in `random_rho_bic_incomplete_replicates.csv` and summarized in `random_rho_sigma_performance.csv`. Reps `7,13,14,16,17,18` should be discussed as optimizer/conditioning limitations rather than silently dropped.

Relevant plots: `random_rho_fixed_delta_oracle_ari.png` and `random_rho_condition_performance.png`.

## Interpretation Discipline

- Use paired differences and uncertainty intervals rather than raw means only.
- Avoid claiming C01/C02 fixed-Sigma superiority until comparable target-size queue outputs exist.
- Treat BIC runtime as part of the method cost; a small accuracy gain may not be worthwhile if runtime is orders of magnitude larger.
- Use oracle/tree metrics for method quality and selected-structure metrics for deployment quality.
