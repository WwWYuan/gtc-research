# Agent Onboarding

## Project Purpose

This is an exploratory R/RStudio research project for a master thesis on grouped-t copulas. The core work studies simulation, estimation, model comparison, bootstrap procedures, and hierarchical clustering methods for recovering grouped degrees-of-freedom structures in grouped-t copula data.

The main statistical API comes from `nvmix`, especially:

- `rgStudentcopula()` for simulation.
- `fitgStudentcopula()` for grouped-t copula fitting.
- `pgStudentcopula()`, `dgStudentcopula()`, etc. in exploratory scripts.

## Repository Map

- `Grouped T-copula.Rproj`: RStudio project, UTF-8, 2-space indentation.
- `Script/Functions/`: reusable helper functions. Check here before adding new helpers.
  - `AIC_BIC_LRtest_gtCopula.R`: AIC, BIC, likelihood-ratio helpers for fitted grouped-t copulas.
  - `Cluster_Evaluation_Metrics.R`: WCSS/Ball-Hall, grouped-t AIC/BIC over cluster cuts, knee detection.
  - `bootstrap_functions.R`: parametric bootstrap/repeated bootstrap wrappers.
  - `AsymmetryRatio.R`: Monte Carlo asymmetry ratio helper.
  - `LoadFunction.R`: legacy helper using `insertSource()`.
- `Script/chapter 3/`: estimation simulations and fit-method comparisons.
- `Script/chapter4/`: group selection, bootstrap clustering, asymmetry-ratio pipelines, clustering evaluation.
  - `AR method pipline script.R`: main reusable AR-to-distance-to-clustering helpers.
  - `Bootstrap_AR_consensus.R`: Algorithm 3 consensus-matrix bootstrap clustering. Defaults to `run_mode <- "none"` so it can be sourced safely.
  - `Bootstrap_AR_median.R`: Algorithm 3 median-distance bootstrap variant.
  - `run_chapter4_repetitive_bootstrap.R`: repeated bootstrap runner writing `.rds` outputs.
- `Output/`: generated CSV/RDS/plots and thesis figures. Treat as generated research artifacts unless the task explicitly targets them.
- `ReportWorking_VScode/overleaf_69ef5e102821ba3b510635fd/`: LaTeX thesis/report draft and figures. This is also its own git repo; do not mix its git operations with the root repo.
- `Script/archive/` and `Script/chapter4/现在没用的/`: old or inactive experiments; read for context only unless asked.

## Environment

No `renv.lock`, `DESCRIPTION`, Makefile, or formal test suite is present. The current local R check showed R 4.5.2 with the main packages installed.

Common packages used across scripts:

`nvmix`, `copula`, `ggplot2`, `dplyr`, `tidyr`, `mclust`, `cluster`, `NbClust`, `pheatmap`, `ggdendro`, `boot`, `MASS`, `plot3D`, `mvtnorm`, `rgl`.

Before running a script, check its `library()` calls and use project-local or user-approved package installation only.

## Workflow Notes

- Start with `git status --short --branch`; this repo may have many staged initial files and unrelated untracked research artifacts.
- Keep edits scoped. Do not clean, move, regenerate, or delete `Output/`, plot files, `.RData`-like files, or thesis assets unless requested.
- Many scripts contain absolute paths such as `/Users/wei/Documents/Projects/Grouped_t_copula/...` and some older `E:/...` paths. Normalize paths with `file.path()` or project-relative paths when making code more portable.
- Long simulations can be expensive. For verification, first run small parameters (`N`, `B`, `R`, and `K_range`) before production-sized settings.
- Preserve seeds when changing simulation code. Most experiments rely on fixed `set.seed()` values for reproducibility.
- Prefer adding reusable statistical helpers under `Script/Functions/` or extending the chapter-specific pipeline file already used by the target script.
- Avoid broad refactors of exploratory notebooks/Rmd files; many are records of experiments.
- For long-running or multi-stage experiment work (production sims, BIC/nu queues, overnight runs), follow
  [`low token rule for Codex.md`](low%20token%20rule%20for%20Codex.md) if working as Codex, or
  [`low token rule for CC.md`](low%20token%20rule%20for%20CC.md) if working as Claude Code. Both encode the
  same gate-based, low-chat-noise operating style; the CC version maps the same rules onto CC's own tools
  (`run_in_background`, `Monitor`, `TaskCreate`/`TaskUpdate`) and explains how the two stay in sync (durable
  state lives in versioned markdown — `task.md`, `THESIS_STATE.md` — never only in a tool-internal task list).

## Quick Checks

Useful lightweight checks after edits:

```sh
Rscript -e 'source("Script/Functions/AIC_BIC_LRtest_gtCopula.R"); source("Script/Functions/Cluster_Evaluation_Metrics.R")'
Rscript -e 'source("Script/chapter4/AR method pipline script.R"); source("Script/chapter4/Bootstrap_AR_consensus.R")'
```

For scripts that execute on source, inspect the bottom of the file first. Prefer adding or using a `run_mode <- "none"` guard before sourcing in checks.

## Conceptual Guide

The chapter 4 group-selection work is organized around three layers:

1. Choose the number of groups `K`.
2. Recover the group structure vector `S`.
3. Estimate grouped degrees of freedom `nu` given `S`.

The main clustering pipeline converts copula samples `U` into pairwise asymmetry ratios, transforms those into a dissimilarity matrix `D`, runs hierarchical clustering, selects `K` using WCSS knee or AIC/BIC criteria, and evaluates recovered grouping with ARI when true groups are known.

## Long-Running Commands

- Ask before launching production simulations, large bootstrap or repetitive runs, full LaTeX builds if they look slow, broad file-generation jobs, package installs, or similarly long-running commands.
- First offer two options: the user runs it offline, or Codex stays online while it runs.
- For verification, prefer small smoke checks with reduced `N`, `B`, `R`, or `K_range` before any production-sized run.

### Mandatory runner durability and visibility

Every new long-running simulation or experiment runner must:

- print human-readable terminal progress at the start and completion of every durable work unit (normally a cell, shard, or batch), including completed/total counts, elapsed time, and the output/checkpoint path;
- write an atomic, resumable checkpoint immediately after each completed work unit, rather than retaining all rows in memory and writing them only at the end;
- on restart, detect and validate completed checkpoints, skip them by default, and make any overwrite explicit;
- keep raw scalar results and summaries separate, and never require retaining pseudo-observation matrices in memory merely to persist completed results.

For a run already in progress, do not modify the runner or its output files: explain the recovery limitation and prepare the durable implementation only for a subsequent restart or experiment.

## Experiment Recommendations

- When recommending an action, experiment, simulation, or computational redesign, always state the estimated compute cost before the recommendation: relevant workload dimensions, serial CPU time, plausible parallel wall time, and the main uncertainty in the estimate.
- Then give a clear recommendation and the smallest decision gate or smoke check that can validate the estimate before a production run.  Do not present a computational suggestion without its expected cost and a recommendation.
