# AR_Codex

Experimental module for asymmetry-ratio variants of Method 3 in the grouped-t copula reconstruction project.

## V2 Status

V2 uses `SPEC.md` as the authoritative specification. It promotes the old absolute-deviation prototype `V02 = abs(zeta - 1)` to benchmark, records both BIC and Knee-WCSS group structures, and adds selected-structure degrees-of-freedom re-estimation with MAE reporting.

Execution is staged:

- Tier B first: `N = 1000`, `B = 100`, `replicates = 5`.
- Tier A second: `N = 1000`, `B = 100`, `replicates = 20`.

The current design is compute-first: persist replicate data, seeds, distances, clustering structures, BIC queue outputs, and re-estimation outputs before generating plots or final reports. BIC and re-estimation should run through resumable/cacheable queues for long target-size runs.

The ready-to-run goal prompt is in `GOAL_v2_prompt.md`.

## Purpose

This folder isolates the AR_Codex exploration from the existing project implementation. It will:

- wrap the current Method 3 benchmark without changing its logic;
- implement and evaluate V01-V10 standalone AR variants;
- analyze individual evidence before proposing one combined method;
- save all logs, outputs, figures, summaries, and reports inside this folder.

## Important Files

- `SPEC.md`: authoritative execution specification.
- `task.md`: live task tracker and audit trail.
- `config/experiment_config.R`: shared experiment configuration.
- `R/`: reusable AR_Codex helper code.
- `scripts/`: staged pipeline scripts.
- `results/layer1/`: exact `U`, seed/Sigma metadata, AR distances, hclust state, Knee-WCSS outputs, and candidate `S(K)` artifacts.
- `results/bic_queue/`: intended location for resumable BIC queue artifacts.
- `results/nu_queue/`: selected-structure `nu_hat` re-estimation and MAE queue artifacts.
- `results/`: generated tables and serialized outputs.
- `plots/`: generated figures.
- `logs/`: inspection notes and run logs.

## Execution

Run from the project root:

```r
source("scripts/chapter4/AR_Codex/run_all.R")
```

`run_all.R` now refuses to launch a blocking production run unless `AR_CODEX_RUN_ALL_CONFIRM=true` is set. For target-size work, run the resumable layer scripts directly.

Fixed-Sigma Tier B:

```sh
AR_CODEX_TIER=B Rscript scripts/chapter4/AR_Codex/scripts/10_layer1_fixed_sigma.R
AR_CODEX_TIER=B Rscript scripts/chapter4/AR_Codex/scripts/20_bic_diagnostic.R
AR_CODEX_TIER=B Rscript scripts/chapter4/AR_Codex/scripts/21_bic_make_queue.R
AR_CODEX_TIER=B AR_CODEX_SHARD_ID=1 AR_CODEX_SHARD_COUNT=1 Rscript scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R
AR_CODEX_TIER=B Rscript scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R
AR_CODEX_TIER=B Rscript scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R
AR_CODEX_TIER=B Rscript scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R
AR_CODEX_TIER=B Rscript scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R
```

After Tier B completes, repeat the same fixed-Sigma sequence with `AR_CODEX_TIER=A`.

After fixed-Sigma Tier A completes, run random-rho separately with `AR_CODEX_DESIGN=random_rho`, starting with `scripts/11_layer1_random_rho.R` and then the same queue/merge scripts.

Legacy quick-analysis scripts remain runnable individually:

```r
source("scripts/chapter4/AR_Codex/scripts/00_check_existing_code.R")
source("scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R")
source("scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R")
source("scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R")
source("scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R")
source("scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R")
```

Do not generate plots or final reports from legacy comparison scripts for target-size V2 outputs until BIC and selected-structure nu/MAE queues are complete or explicitly marked incomplete.
