# AR_Codex V2 Goal Prompt

```text
Work in /Users/wei/Documents/Projects/Grouped_t_copula.

Update AR_Codex V2 under scripts/chapter4/AR_Codex. Treat SPEC.md as authoritative and task.md as the live audit trail. Keep all new artifacts inside scripts/chapter4/AR_Codex/.

Goal:
- Recover grouped-t copula group structures with AR distances.
- Use both Knee-WCSS and real BIC K-selection.
- Preserve S_true, S_oracle, S_star_knee, S_star_bic, exact replicate data U, seeds, and metadata for later nu re-estimation and MAE.

Run tiers:
- First run Tier B: n=1000, B=100, reps=5.
- Then run Tier A: n=1000, B=100, reps=20.
- Do not add an n=200 tier unless the user asks.

Architecture:
1. Layer 1 computes/stores data, AR distances, hc/cutree state, WCSS/Knee outputs, S_oracle, S_star_knee, and candidate S(K) for full K_range.
2. Layer 2 runs BIC through a resumable/cacheable queue under results/bic_queue/. Compute full K_range; do not screen K; do not disable BIC; do not use tiny time caps; do not set AR_CODEX_BIC_TIMEOUT_SEC below 300s without asking; keep fitgStudentcopula scale=NULL.
3. Layer 3 reuses the exact stored U and selected S_star structures to estimate nu_hat and compute MAE. Make this resumable/shardable too.

BIC requirements:
- Decouple BIC from the main AR loop.
- Cache by unique (experiment, rep, S_vector) when possible.
- Support groupwise-MLE warm start before joint-MLE, with fallback df.init=rep(5,k).
- Run optimizer-control diagnostics before choosing any limited-maxit production setting.
- BIC workers/subagents may only process disjoint shards and write shard-specific files. They must not edit source, task.md, final summaries, or plots. The main agent merges shards.
- Add a BIC merge step to compute K_bic, S_star_bic, and ARI_bic.
- Before production, run the SPEC.md diagnostic comparing current joint-MLE, warm-start joint-MLE, and warm-start limited-optimizer joint-MLE.

Variants:
- Benchmark V02 = abs(zeta - 1).
- Core first: V01-V04.
- Active set: V01,V02,V03,V04,V05,V07,V09a,V09b.
- Exclude V06,V08,V10.
- Keep V09a as current bootstrap; V09b uses Pr_Boot(|log(zeta_hat)| < 0.1).

Random-rho:
- After fixed-Sigma design works, run random-rho unit-ball separately for V05, V07, C02_V05_V07 using the same three-layer architecture.

No plots or final reports before BIC and required nu_hat/MAE outputs are complete or explicitly marked incomplete. Do not run the full pipeline as one blocking source(run_all.R) until queue/resume design is implemented and verified.
```
