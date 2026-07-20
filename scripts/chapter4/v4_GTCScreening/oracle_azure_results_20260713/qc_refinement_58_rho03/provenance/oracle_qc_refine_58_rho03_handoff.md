# Targeted oracle QC refinement handoff: `(nu1, nu2) = (5, 8)`, `rho = 0.3`

## Scope and state

- Target only: O1 `family_id = 3`, `pseudo_seed_id = 5`, comparisons `O1_fixed` and `O2_tau`.
- Runner: `scripts/chapter4/v4_GTCScreening/refine_qc_58_rho03.R`.
- Independent output root: `scripts/chapter4/v4_GTCScreening/results/oracle_qc_refine_58_rho03/`.
- Existing O1 family files, raw score chunks, and Azure results are never read as checkpoints and are never overwritten.
- Production has **not** been started.
- The strict gate remains `aggregate_density_noise / kl_neighbour_gap < 0.10`.
- The KL neighbour candidates remain `log(nu_hat) +/- log(1.25)`; the profile grid does not redefine this gap.

## Reproducibility contract

Production fixes:

- `BASE = 20260712`;
- `pseudo_seed_id = 5`;
- `U_KL_seed = BASE + 5 * 100000000 + 1 * 100000`;
- `L_KL = 50000`;
- `S = (1,1,1,2,2,2)`, `nu = (5,8)`, equicorrelation `rho = 0.3`;
- the original Kendall-to-correlation and nearest-correlation construction for `Sigma_tau`;
- Sobol density evaluation with `dnvmix.doAdapt = TRUE`;
- separate tolerance layers `0.0005` and `0.00025`, with neither selected automatically;
- six deterministic density seed pairs. The first two pairs retain the original streams `10/11` and `12/13`, so `raw_two_seed_density_noise` uses the original two-seed definition. Streams `14/15`, `16/17`, `18/19`, and `20/21` supply the four additional independent pairs;
- exactly four forked R workers for production;
- an aggregate objective that evaluates all six seed-specific homogeneous-t densities through four-worker `parallel::mclapply()` at every optimizer call;
- the fixed 21-point profile `log(nu_hat) + seq(-log(1.5), log(1.5), length.out = 21)`.

For every comparison/tolerance layer, the runner separately reports the raw two-seed noise and the difference between the mean log-density ratios from seeds 1:3 and seeds 4:6. A production strict pass requires every comparison/tolerance row to have the latter aggregate ratio below `0.10`. This conservative rule also prevents choosing the tolerance layer after looking only at which one passes.

## Validation completed

Commands run:

```sh
Rscript -e 'invisible(parse(file="scripts/chapter4/v4_GTCScreening/refine_qc_58_rho03.R")); cat("PARSE_OK\n")'
GTC_ORACLE_QC_CORES=2 Rscript scripts/chapter4/v4_GTCScreening/refine_qc_58_rho03.R smoke
GTC_ORACLE_QC_CORES=2 Rscript scripts/chapter4/v4_GTCScreening/refine_qc_58_rho03.R smoke
```

The smoke used `L_KL = 40`, two workers, two density seeds, and five profile points. It completed in about five seconds on the first run. The second run validated and skipped 32 seed-level checkpoints and reused all four aggregate-fit checkpoints.

Smoke output:

`scripts/chapter4/v4_GTCScreening/results/oracle_qc_refine_58_rho03/smoke/`

All four smoke diagnostic ratios were below `0.10`, but smoke rows deliberately set `strict_pass = FALSE`: a two-seed, `L_KL = 40` run is an execution check, not evidence that family 3 passes numerical QC.

## Production cost and command

Expected workload per comparison/tolerance layer is approximately six GTC precomputations, 30--40 optimizer waves, 21 profile waves, one final-ratio wave, and two neighbour waves. Each wave evaluates six length-50,000 densities. Across two comparisons and two tolerances this is roughly 1,200--1,500 density calls.

Estimated cost, based mainly on the existing Azure `.001` family-03 timings rather than the tiny smoke: about **3--8 serial CPU-hours**, or approximately **70--180 minutes wall time with four workers**. Each six-seed objective wave requires a second scheduling round for two seeds, so the four-worker wall-time estimate is intentionally conservative. The main uncertainty is how `dnvmix` adaptive integration scales when tightening from `.001` to `.0005` and `.00025`, plus the number of optimizer evaluations. The smallest production decision gate is the first `O1_fixed, tolerance=.0005` summary checkpoint; its elapsed time provides a direct estimate for the remaining three layers, and the runner can be stopped and resumed without losing completed seed/profile batches.

Recommended production command (run from the repository root):

```sh
GTC_ORACLE_QC_CORES=4 Rscript scripts/chapter4/v4_GTCScreening/refine_qc_58_rho03.R production
```

Do not start it without the explicit runtime choice required by `AGENTS.md`: either run this command offline in a terminal, or authorize Codex to remain online while it runs.

## Output schema

Production writes below `results/oracle_qc_refine_58_rho03/production/`:

- `manifest.rds`: complete immutable configuration, `Sigma_true`, `Sigma_tau`, seed table, R version, and `nvmix` version. A mismatched restart stops.
- `run.log`: start/complete progress for every comparison, tolerance, seed/profile batch, elapsed time, and checkpoint path.
- `checkpoints/<comparison>/<tolerance>/seed_XX_gtc_log_density.rds`: precomputed GTC log-density vector and provenance. No `U` matrix is persisted.
- `checkpoints/<comparison>/<tolerance>/aggregate_fit.rds`: aggregate six-seed `nu_hat`, minimum objective, bound flag, and runtime.
- `checkpoints/<comparison>/<tolerance>/seed_XX_fit.csv`: per-seed `nu_hat`, minimum objective, both density seeds, and runtime.
- `checkpoints/<comparison>/<tolerance>/seed_XX_final_log_ratio.rds`: final log-density-ratio vector used for raw and aggregate noise calculations. No `U` matrix is persisted.
- `raw_profiles/<comparison>/<tolerance>/seed_XX_profile.csv`: raw fixed-grid seed profile.
- `raw_profiles/<comparison>/<tolerance>/aggregate_profile.csv`: six-seed mean fixed-grid profile.
- `summaries/numerical_qc_summary.csv`: one row per comparison/tolerance with aggregate `nu_hat`, objective, both noise definitions, unchanged neighbour gap, both noise/gap ratios, across-seed `nu_hat` spread/SD, tolerance, versions, runtimes, and strict status.
- `summaries/per_seed_fits.csv`: all per-seed estimates/objectives plus precompute, fit, profile, final-ratio, and total recorded runtimes.
- `summaries/tolerance_comparison.csv`: side-by-side tolerance-layer diagnostics without automatic precision selection.
- `summaries/strict_gate_status.csv`: overall production strict/sensitivity status.

Checkpoints are written atomically. On restart, complete files are schema/configuration validated and skipped; invalid or mismatched checkpoints stop or are recomputed in their isolated path. Summaries and raw profiles are separate.

## Decision and safe cell 5/6 follow-up

After production:

1. Require `summaries/strict_gate_status.csv` to state that every production row passed, and independently inspect tolerance stability, all per-seed `nu_hat` values, and both 21-point profiles. A near-threshold or tolerance-inconsistent result remains sensitivity/failed even if one layer alone is below `0.10`.
2. Do not replace the existing Azure or local `family_03.rds`. Promote the reviewed aggregate estimates into a **new** scoring root with a provenance record naming the accepted tolerance layer and refinement summary.
3. Reconstruct the family object using the unchanged `Sigma_true`, `Sigma_tau`, `U_KL`, and original count-probability construction. Generate the O2 null count sample with the unchanged `seed_of(pseudo_seed_id = 5, stream = 2)` rule.
4. Run a targeted scoring driver containing only O1 cells 5 and 6 (`N = 500, 1000`) and writing new chunk/cell-summary paths. Keep the original deterministic cell-level seeds, `M0 = 3000`, `R0 = 1000`, and `R1 = 1000`.
5. Validate chunk coverage and merge only that new two-cell root. Compare it against the existing grid by provenance; do not merge it in place or silently relabel old Azure results.

No cell 5/6 scoring is performed by this task.
