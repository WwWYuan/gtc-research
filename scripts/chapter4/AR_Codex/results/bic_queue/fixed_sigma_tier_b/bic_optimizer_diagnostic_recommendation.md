# BIC Optimizer Diagnostic Recommendation

Generated: 2026-06-11 01:33:35 CEST

Experiment: `fixed_sigma_tier_b`
Recommended production strategy: `warm_joint_default`

## Rationale

- Diagnostic rows: 36; failures: 0.
- Production recommendation: `warm_joint_default`.
- Reason: it satisfies the SPEC warm-start requirement, keeps optimizer controls at default production settings, records groupwise initialization, and avoids making limited maxit a production default before broader stability review.
- The `warm_joint_limited` rows remain diagnostic-only because limited optimizer settings changed BIC values in this diagnostic.

## Selected K by Strategy

 method       fit_strategy K_min_BIC   min_BIC runtime_sec_at_min
    V02      joint_default         4 -7900.597             20.402
    V02 warm_joint_default         4 -7902.470             22.759
    V02 warm_joint_limited         4 -7904.181             26.781
    V05      joint_default         4 -7842.025             20.132
    V05 warm_joint_default         4 -7844.424             19.423
    V05 warm_joint_limited         4 -7845.053             27.561

## Timing Summary

 method       fit_strategy optimizer_strategy initialization_strategy  status
    V02      joint_default            default            fallback_df5 success
    V05      joint_default            default            fallback_df5 success
    V02 warm_joint_default            default            fallback_df5 success
    V05 warm_joint_default            default            fallback_df5 success
    V02 warm_joint_limited  limited_maxit_100            fallback_df5 success
    V05 warm_joint_limited  limited_maxit_100            fallback_df5 success
    V02 warm_joint_default            default           groupwise_mle success
    V05 warm_joint_default            default           groupwise_mle success
    V02 warm_joint_limited  limited_maxit_100           groupwise_mle success
    V05 warm_joint_limited  limited_maxit_100           groupwise_mle success
 runtime_sec_mean runtime_sec_median
         20.46617            21.3890
         21.03583            21.1560
         19.79467            19.8470
         19.47800            18.8870
         27.54767            26.7615
         27.82825            26.6710
         18.70067            19.8470
         15.14100            18.8870
         24.31800            26.7615
         18.38200            26.6710