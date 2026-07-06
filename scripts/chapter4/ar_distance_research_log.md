# AR-Based Distance: Research Log (Method 3 and its descendants)

Consolidates every attempt at recovering the grouped-t degrees-of-freedom structure `S` from
asymmetry-ratio (AR) based pairwise distances. Covers the thesis draft's own Method 3, the
`AR_Codex/` exploration, and the `v3_ConsensusEntropy/` pilot. Written 2026-07-04 after reading
`main.pdf` §4.5 and re-aggregating existing result CSVs; no new simulation was run to produce this
log — see "What this log is not" below.

Design reference case throughout (unless noted): 9-dimensional grouped-t copula, equicorrelation
`Σ_ij=0.7`, true `ν=(2,2,5,5,8,8,15,15,15)`, true `S=(1,1,2,2,3,3,4,4,4)`, `K_true=4`.

## What this log is not

This is a synthesis of results that already exist on disk or in the thesis PDF. It does not run
new simulations, and it does not resolve the open question at the end. Treat the "Common findings"
section as the load-bearing content; treat the per-attempt tables as provenance for those findings.

## Timeline

| # | Attempt | Where | N | R (outer reps) | K-selection method | Headline result |
|---|---|---|---|---|---|---|
| 1 | Thesis Method 3, Algorithm 3 (Example 4) | `main.pdf` §4.5, code in `./Scripts/chapter4/AR3`) | 1500 | 20 | WCSS-knee / min-AIC | Median ARI ≈0.15 (knee) / ≈0.24 (AIC); one perfect ARI=1 sample; min-AIC chose degenerate `K*=8` in 3/20 reps |
| 2 | `AR_Codex/` V01-V10, C01, C02 variant family | `scripts/chapter4/AR_Codex/R/ar_variants.R`, `ar_combined_method.R`, `scripts/00-06` | 1000 (Tier B/A design) | 5-20 | BIC queue (`20_bic_diagnostic.R` etc.) | Variant-level BIC/nu re-estimation infrastructure built; see `AR_Codex/report/method3_exploration_synthesis_codex.tex` for the full variant comparison (not re-derived here) |
| 3 | `AR_Codex/goals/unsupervised_structure_discovery` goal package | `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/` (untracked in git as of 2026-07-04) | 200, 500 | 5 | Method-specific (gap statistic, BIC, hybrid) | Best selected-`K` ARI 0.104 (`signed_ar_gap`); best oracle-`K` ARI 0.296-0.376 (`df_profile_bic`); null FP rate calibrated to 0.10; **blocked** after 3 design cycles per experiment contract |
| 4 | `v3_ConsensusEntropy` pilot | `scripts/chapter4/v3_ConsensusEntropy/` (committed a630dc1, 2026-06-30) | 200, 500, 1000 | 10 | Bootstrap consensus-entropy `StableBlockScore_K` | Oracle-`K4` ARI 0.02-0.24; `K*` mechanically selects ≈8/9 at every `N` (see finding below) |
| 5 | Re-analysis of attempt 4's raw output: K-selection fix + distance-quality diagnosis | `scripts/chapter4/v3_ConsensusEntropy/analyze_kselection_fix.R`, `analyze_distance_separation.R` (2026-07-04, re-analysis only, no new simulation) | 200, 500, 1000 (same 30 replicates as attempt 4) | 10 | Permutation-null-calibrated z-score of `ConsensusContrast_K` (replaces entropy-decay term) | K-selection confound confirmed but secondary: fixed criterion raises mean selected-`K` ARI by only 0.02-0.07 (0.178→0.193 at `N=200`; 0.250→0.250 at `N=500`; 0.160→0.226 at `N=1000`) and still selects `K=8` in 8-10/10 reps at every `N`. Bootstrap-consensus within/between gap (the stability signal, not the raw median-distance gap) decays **monotonically** with `nu`: ≈0.32-0.46 for the `nu=2` block, ≈0.10-0.18 for `nu=5`, ≈0.04-0.06 for `nu=8`, ≈0 (slightly negative at `N∈{200,500}`) for `nu=15`. |

### Attempt 5 detail: which explanation dominates?

Ran as a single re-analysis diagnostic cycle (contract, metrics, and decision gate specified before
running; see the cycle transcript for full contract text). Two sub-questions, both answered from the
existing `results/raw/*.rds` files with zero new `nvmix::rgStudentcopula()` calls:

1. **Is the K-selection rule confounded, and does fixing it close the gap?** Yes to the first, no to
   the second. Replacing `StableBlockScore_K = ConsensusContrast_K * (1-MeanEntropy_K)` with a
   permutation-null z-score of `ConsensusContrast_K` (null built by reshuffling the `K`-cut partition
   labels within each replicate, so it isn't mechanically monotonic in `K`) still selects `K=8` in the
   large majority of replicates and only raises mean selected-`K` ARI by 0.02-0.07. The confound is
   real but is not the dominant bottleneck.
2. **Does the AR distance carry genuine signal for the mid/high-`nu` blocks, or only for `nu=2`?**
   The raw `D_median` within/between gap (single matrix per replicate, `n=10` reps) was noisy and did
   not show a clean gradient by itself. The bootstrap **consensus** within/between gap (averaged over
   `B=200` resampled trees per replicate — the lower-variance, stability-relevant signal) shows a
   clean monotonic decay with `nu`: strong for `nu=2`, partial-but-real for `nu=5`, marginal for
   `nu=8`, essentially absent for `nu=15`. This is a more precise finding than "only `nu=2`
   separates" — it is a gradient, and `nu=5` in particular carries non-trivial signal.

Combined verdict: the distance/tree signal remains the dominant bottleneck (matches attempt 3's and
4's own diagnosis), and it specifically runs out around `nu>=8`, not immediately after `nu=2`. K-selection
is worth fixing in any future write-up but will not by itself reach the 0.8 ARI target.

## Common findings across all four attempts

1. **AR signal decays monotonically with `ν`; it is not a clean "only `ν=2` works" cutoff.**
   Every attempt (thesis Fig 4.24, AR_Codex probes, v3_ConsensusEntropy co-clustering) shows the
   `ν=2` pair co-clustering far more often than any other pair, and attempt 5's bootstrap-consensus
   within/between gap quantifies the full gradient directly: ≈0.32-0.46 for `ν=2`, ≈0.10-0.18 for
   `ν=5` (real, not negligible), ≈0.04-0.06 for `ν=8` (marginal), ≈0 for `ν=15` (absent, even
   slightly negative at smaller `N`). This is consistent with the asymmetry-ratio theory itself
   (`main.pdf` §2.4.2): `|ζ_0.5-1|` sensitivity falls off as `ν` grows and the Student-t log-likelihood
   flattens, so both the AR signal and the parametric alternative (`df_profile_bic`) degrade together
   on the `ν∈{5,8,15}` part of the design — but `ν=5` is not yet at the noise floor the way `ν=15` is.
2. **Oracle-`K` ARI (cutting the tree at the *true* `K=4`) is already low — usually 0.15-0.38 — well
   before any `K`-selection rule is applied.** This means the bottleneck is predominantly in the
   distance/tree itself, not in choosing `K`. The `AR_Codex/goals` package reached this conclusion
   explicitly via a structured diagnosis process; the same pattern is visible by inspection in the
   thesis's own Fig 4.24 and in `v3_ConsensusEntropy`'s `k_metrics.csv`.
3. **Every K-selection rule tried so far has a failure mode that pushes `K*` to an extreme.**
   - Thesis: WCSS-knee over-splits; min-AIC under-penalizes at large `N`, occasionally picking `K*`
     near `d` (Fig 4.21, Fig 4.22).
   - `v3_ConsensusEntropy`: `StableBlockScore_K = ConsensusContrast_K × (1-MeanEntropy_K)` rises
     **monotonically** with `K` at every `N` tested (e.g. `N=500`: 0.025 at `K=2` → 0.558 at `K=8`),
     because `MeanEntropy_K` mechanically decays toward 0 as `K→d`, independent of whether the
     extra splits are real. This is a genuine confound in the K-selection formula, found this
     session by aggregating `results/k_metrics.csv` by `N` and `K` — not previously documented. It
     is a *different* bug from the thesis's AIC issue, but the same qualitative symptom
     (K-selection biased toward `K≈d`).
4. **Null calibration is not the problem.** The one attempt that explicitly tested t/Gaussian
   nulls (`AR_Codex/goals`) held false-grouped-positive rate at a calibrated 0.10 across all three
   design cycles, even while selected-structure ARI stayed at 0.02-0.10. So whatever is limiting
   recovery, it is not "the method calls noise a group."

## Conclusion

Across four independent implementations, spanning three different codebases and two different
K-selection philosophies, oracle-`K` ARI on this exact `(ν,Σ)` design has never exceeded ≈0.38, and
usually sits in the 0.15-0.25 band. This is now a well-established negative result for this specific
scenario, not an artifact of one buggy script. The two most-actionable, still-open explanations are:

- **K-selection confounds inflate the *apparent* failure.** The `v3_ConsensusEntropy` finding
  (item 3 above) shows at least one K-selection rule is biased independent of distance quality.
  Oracle-`K` ARI (which sidesteps K-selection entirely) is the fairer number to trust, and it is
  *also* low (0.15-0.38) — so fixing K-selection can improve selected-`K` ARI, but is unlikely by
  itself to close the gap to the 0.8 target.
- **The AR distance itself may only carry strong signal for the smallest-`ν` group.** This is
  consistent with the theory in `main.pdf` §2.4.2 (asymmetry sensitivity is a function of how small
  `ν` is, not of `|ν_i-ν_j|` uniformly) and would explain why every variant — from the original
  `d*=|log ζ_0.5|` to the C02/V04 combined family to `df_profile_bic` — shows the same "low-`ν` pair
  separates, rest don't" pattern regardless of the wrapper around it.

## Suggested next direction

Items 1 and 2 below were answered in attempt 5 (2026-07-04, re-analysis only). Both confirmed:
K-selection is a real but secondary confound (fix buys +0.02 to +0.07 ARI, not enough alone), and
the distance signal itself decays monotonically with ν, running out around ν>=8 rather than
immediately after ν=2.

1. ~~Fix the K-selection confound and re-score the existing `v3_ConsensusEntropy` raw RDS files.~~
   **Done.** See attempt 5 / `analyze_kselection_fix.R`. Confound confirmed, improvement small.
2. ~~Diagnose whether the distance carries any group signal beyond the ν=2 pair, directly.~~
   **Done.** See attempt 5 / `analyze_distance_separation.R` and the bootstrap-consensus gradient
   (ν=2 strong, ν=5 real, ν=8 marginal, ν=15 absent).
3. **Recommended next pilot cycle (pending manual gate approval — not yet run):** test
   `df_profile_bic` (the best oracle-`K` performer at 0.376 in the `AR_Codex/goals` pilot) as the
   base distance *under* the fixed (permutation-z) consensus-entropy K-selection wrapper, specifically
   because item 2 shows the AR distance still carries usable signal through ν=5 and marginally
   ν=8 — this is not a "distance is uninformative everywhere" result, so a hybrid targeting where
   AR alone runs out (ν>=8) is better motivated than either (a) abandoning AR entirely or (b)
   searching for yet another pure-AR distance variant. This would require new simulation (the
   `AR_Codex/goals` pilot's `df_profile_bic` was computed on a different scenario grid) and should be
   scoped as its own smoke-to-pilot cycle with an explicit contract before running.
4. **If a future cycle shows `df_profile_bic` does not out-perform AR on ν∈{8,15} even as a
   hybrid:** write up the scoped negative/boundary result — *AR-based distance carries a genuine but
   monotonically-decaying signal in ν; it reliably supports group recovery through ν≈5, is
   marginal by ν=8, and provides no usable signal at ν=15 at N up to 1000; K-selection
   refinements alone cannot close this gap* — consistent with `THESIS_STATE.md`'s writing-plan item 7.

Re-analysis scripts (attempt 5, no new simulation, <1 min runtime each):
`scripts/chapter4/v3_ConsensusEntropy/analyze_kselection_fix.R`,
`scripts/chapter4/v3_ConsensusEntropy/analyze_distance_separation.R`. Outputs:
`results/kselection_fix_comparison.csv`, `results/distance_separation_summary.csv`,
`results/distance_separation_by_rep.csv`, `results/distance_separation_null.csv`.
