# AR_Codex V2 Goal Prompt

```text
Work in /Users/wei/Documents/Projects/Grouped_t_copula.

Update and run the AR_Codex V2 experiment under scripts/chapter4/AR_Codex using SPEC.md as the authoritative V2 specification and task.md as the live audit trail.

Use full-mode settings N=1000, B=100, replicates=20. Use both BIC and Knee-WCSS K-selection. Use V02, the old absolute-deviation transform abs(zeta - 1), as the benchmark. Keep variant numbering stable.

Run the core comparison V01-V04 first, then the full active comparison V01,V02,V03,V04,V05,V07,V09a,V09b. Exclude V06,V08,V10 from V2 active runs.

For V09, keep V09a as the current bootstrap version and implement V09b using S_ij = Pr_Boot(|log(zeta_hat_ij^(b))| < epsilon), with epsilon initially set to 0.1. If V09b is too noisy or ineffective, add a task.md TODO to test a larger epsilon.

Record S_true, benchmark V02 group structures, S_oracle, S_star_bic, and S_star_knee for every method/replicate.

After the fixed-Sigma V2 experiment, design and run a separate random-rho unit-ball experiment using positive-definite scale/correlation matrices. Test V05, V07, and C02_V05_V07 only.

Keep all new artifacts inside scripts/chapter4/AR_Codex/. Before each stage, check Git status, update task.md, switch/create the correct V2 branch, run quick tests before full runs, and commit coherent checkpoints.
```
