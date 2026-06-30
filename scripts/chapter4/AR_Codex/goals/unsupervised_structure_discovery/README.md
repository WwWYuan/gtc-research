# Unsupervised Grouped-t Structure Discovery Goal Package

This folder contains the long-running goal session artifacts for discovering
and testing unsupervised methods for grouped-t copula group-structure detection.

## Files

- `experiment_contract.md`: clarified research question, assumptions, test
  grid, success criteria, and stage gates.
- `goal_session_prompt.md`: ready-to-paste prompt for a goal session.
- `scenario_grid.csv`: compact machine-readable scenario grid for the requested
  truth and scale-matrix settings.
- `method_discovery_plan.md`: candidate methods, null calibration, and stage
  gate plan.
- `R/`: goal-local simulation, Sigma, method, evaluation, and runner helpers.
- `scripts/`: runnable smoke, pilot, and production entry points.
- `report/`: smoke and final performance Rmd reports.
- `results/`: saved replicate tables, raw RDS artifacts, summaries, and rendered
  HTML reports.

## Key Clarifications

- The discovery methods must be unsupervised: true group labels can be used only
  for simulation evaluation, not for method fitting or model selection.
- There are two tasks, and they need separate metrics:
  1. Detect whether the data are grouped-t rather than ordinary t or Gaussian.
  2. Recover `K` and `S` for grouped-t cases.
- ARI is meaningful for grouped-t recovery. For ordinary t and Gaussian nulls,
  use false positive rate, selected `K`, grouped-t score distributions, and
  model/null diagnostics instead of treating multi-group ARI as a success
  metric.
- The user-provided vector `(2,5,5,10,10,30,30,30)` has length 8. The working
  default in the goal prompt is the 9-dimensional correction
  `(2,2,5,5,10,10,30,30,30)`.
- The user-provided `t copula(5,5,5,5)` is interpreted as a 9-dimensional
  ordinary t copula with common degree of freedom `nu = 5`.

## Reproduction Commands

Run from the project root:

```sh
Rscript scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/scripts/run_smoke.R
Rscript -e 'rmarkdown::render("scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/report/small_round_intuition_run.Rmd", output_dir="scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/smoke")'

Rscript scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/scripts/run_all_pilot_cycles.R

Rscript scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/scripts/run_production.R
Rscript -e 'rmarkdown::render("scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/report/final_performance_report.Rmd", output_dir="scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/results/production")'
```

Production is intentionally guarded. It runs only if
`results/pilot/method_freeze.csv` exists, which is written only by a passing
pilot gate. In the current run, no pilot method passed after three design
cycles, so production remains blocked by the experiment contract.

Current best pilot rows at `N = 500`:

- Best selected-structure ARI: `0.104` for `signed_ar_gap`.
- Best oracle-`K` ARI: `0.296` for `df_profile_bic`.
- Best-over-`K` ARI: `0.376` for `df_profile_bic`.
- Null false grouped rate for the best rows: `0.10`.

The negative result is therefore not a null-calibration failure. It is primarily
a distance/tree recovery failure: even oracle-`K` cuts of the learned trees are
far below the required `0.8` ARI.
