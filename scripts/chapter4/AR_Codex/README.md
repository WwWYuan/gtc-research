# AR_Codex

Experimental module for asymmetry-ratio variants of Method 3 in the grouped-t copula reconstruction project.

## V2 Status

V2 uses `SPEC.md` as the authoritative specification. It promotes the old absolute-deviation prototype `V02 = abs(zeta - 1)` to benchmark, runs full mode with `N = 1000`, `B = 100`, and `replicates = 20`, records both BIC and Knee-WCSS group structures, and adds a separate random-rho unit-ball experiment.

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
- `results/`: generated tables and serialized outputs.
- `plots/`: generated figures.
- `logs/`: inspection notes and run logs.

## Execution

Run from the project root:

```r
source("scripts/chapter4/AR_Codex/run_all.R")
```

During development, run stage scripts individually:

```r
source("scripts/chapter4/AR_Codex/scripts/00_check_existing_code.R")
source("scripts/chapter4/AR_Codex/scripts/01_run_benchmark.R")
source("scripts/chapter4/AR_Codex/scripts/02_run_individual_variants.R")
source("scripts/chapter4/AR_Codex/scripts/03_analyze_individual_results.R")
source("scripts/chapter4/AR_Codex/scripts/04_run_combined_method.R")
source("scripts/chapter4/AR_Codex/scripts/05_compare_all_methods.R")
```

The current scaffold is intentionally non-substantive. Implementation should start with codebase inspection and benchmark wrapping.
