# Method 3 Uncertainty Experiment v2 Specification

Date: 2026-06-13

This file is the experiment-specific specification for the Method 3 uncertainty
v2 study. It does not replace or modify `SPEC.md`. Use `SPEC.md` only as the
source of established AR_Codex conventions, especially the tree-layer,
BIC-queue, and nu-queue separation.

## Purpose

Method 3 is treated as a fast signature-based diagnostic before expensive
grouped-t recovery. The experiment asks whether bootstrap asymmetry-ratio
distances can:

1. Distinguish ordinary t-copula null cases from grouped-t copula candidates.
2. Reveal instability hidden by median bootstrap distances.
3. Stress Method 3 under positive, weak negative, and mixed-sign Sigma designs.
4. Screen which variants and scenarios deserve BIC and selected-structure
   degrees-of-freedom re-estimation.

## Research Question

Can bootstrap-stabilized asymmetry-ratio dissimilarities act as a fast diagnostic
for detecting grouped-t copula structure, distinguishing it from ordinary
t-copula benchmarks, and screening candidate group-recovery variants under
positive, weak negative, and mixed-sign Sigma designs?

## Non-Goals

- Do not update `scripts/chapter4/AR_Codex/SPEC.md`.
- Do not rerun completed positive equicorrelation baselines unless required for
  missing v2 fields, changed code paths, or new combined variants.
- Do not run full BIC and nu re-estimation for every scenario in the first pass.
- Do not claim that bootstrap stability equals correct group recovery.
- Do not reuse `D_1000` as a distance matrix for `n = 500` or `n = 200`
  subsamples. Reuse `U_1000`; recompute distances on each selected subset.

## Existing Evidence To Reuse

Reuse existing positive-equicorrelation artifacts where possible:

- Completed weak positive equal-correlation baseline: `equicorr_030`.
- Completed high positive equal-correlation baseline: align to the actual
  completed run name, either `equicorr_080` or `equicorr_085`.
- Existing conclusions in `results/analysis_v2/Analysis.md` and
  `results/analysis_v2/discussion.md`.
- Existing bootstrap-uncertainty definitions in
  `results/bootstrap_uncertainty/METRICS.md`.
- Existing BIC and nu queue architecture in `R/ar_bic_queue.R`,
  `R/ar_nu_queue.R`, and scripts `21`-`32`.

If an old artifact lacks a v2-required field, keep it as a baseline-only
comparison and mark the missing field explicitly instead of silently imputing it.

## Truth Cases

Use five truth cases.

| Truth case | Nu vector | True structure | Role |
|---|---|---|---|
| `t_small_nu` | `rep(3, d)` unless changed consistently | `K_true = 1` | Heavy-tail ordinary t-copula null benchmark |
| `t_large_nu` | `rep(15, d)` unless changed consistently | `K_true = 1` | Near-Gaussian ordinary t-copula null benchmark |
| `gt_small_gap` | Existing `small_gap` vector | grouped | Hard grouped-t case |
| `gt_medium_gap` | Existing `medium_gap` vector | grouped | Main grouped-t case |
| `gt_large_gap` | Existing `large_gap` vector | grouped | Easier grouped-t case |

Interpretation:

- t-copula cases are null/signature benchmarks, not group-recovery successes.
- A good Method 3 diagnostic should show weak stable evidence for multiple
  groups in the two t-copula cases and stronger grouped signatures in grouped-t
  cases.
- For t-copula cases, report signature diagnostics and selected-K behavior; do
  not force the same grouped-case ARI interpretation.

## Sigma Scenarios

Use completed positive baselines and add missing negative/mixed scenarios.

| Scenario | Definition | Action |
|---|---|---|
| `equicorr_030` | Equal correlation 0.30 | Reuse/merge completed output |
| `equicorr_080_or_085` | Existing high positive equal correlation | Reuse/merge completed output; normalize naming in manifests |
| `equicorr_neg_005` | Equal correlation -0.05 | New run |
| `equicorr_neg_010` | Equal correlation -0.10 | New run; near valid negative boundary for `d = 9` |
| `ar1_neg_075` | `Sigma_ij = (-0.75)^abs(i-j)` | New run |
| `signed_factor_050` | `(1-alpha)I + alpha s s'`, `alpha = 0.5`, sign vector not aligned with true groups | New run |
| `random_mixed_pd` | Valid random correlation matrices filtered by conditioning and negative-edge proportion | Optional production stress test after smoke |

For every Sigma, record:

- symmetry check
- unit diagonal check
- minimum eigenvalue
- condition number
- negative off-diagonal proportion
- mean positive rho
- mean negative rho
- jitter or eigen-repair status

## Sample-Size Design

Primary simulation size is `N = 1000`.

For each outer replicate and truth case:

1. Simulate or reuse `U_1000`.
2. Store deterministic row subsets:
   - `subsample_indices_500`
   - `subsample_indices_200`
3. Recompute AR counts, bootstrap distances, and clustering objects for sample
   sizes `1000`, `500`, and `200`.

Do not resimulate separate `N = 500` or `N = 200` data. This keeps the
sample-size comparison paired.

## Variants

Run the uncertainty tree layer for:

- `V01`
- `V03`
- `V04`
- `V07`
- `V09a`
- `C01_V07_V01`
- `C02_V07_V04`

Definitions of C01/C02 must be fixed in code before production:

- `C01_V07_V01`: V07 correlation-aware region choice combined with V01
  reciprocal-balanced scaling.
- `C02_V07_V04`: V07 correlation-aware region choice combined with V04
  variance-adjusted log-ratio scaling.

## Bootstrap Object

The primary retained object is the full bootstrap distance array:

```text
D_array[i, j, b] = D_ij^(b)
```

Also retain:

- `A_array`
- `B_array`
- `ell_array`
- `region_array`
- bootstrap indices
- median distance matrix
- IQR, SE, q05, q95
- bootstrap-specific clustering labels
- separation and rank-stability summaries
- co-clustering stability

Use `ell_array` for directional/sign diagnostics. Use IQR as uncertainty, not as
the main distance.

## Layer Architecture

### Layer 0: Artifact Audit And Reuse Plan

Before coding or running:

1. Inventory existing bootstrap-uncertainty raw and summary outputs.
2. Identify which positive baseline scenarios can be reused.
3. Identify missing v2 fields for reused artifacts.
4. Write an input manifest with source path, scenario, truth case, sample size,
   variants available, and missing fields.

Outputs:

- `results/bootstrap_uncertainty_v2/input_manifest.csv`
- `results/bootstrap_uncertainty_v2/input_validation.csv`
- `results/bootstrap_uncertainty_v2/reuse_plan.md`

### Layer 1: Tree And Signature Uncertainty

Layer 1 is the main uncertainty experiment. It must not run BIC or nu
re-estimation.

For each new scenario, truth case, sample size, replicate, and variant:

1. Load or generate `U_1000`.
2. Apply stored subsample indices for `n = 500` and `n = 200`.
3. Compute bootstrap-specific `D_array` and `ell_array`.
4. Build bootstrap-specific trees and median-distance trees.
5. Store WCSS curve, `K_knee`, candidate `S(K)`, and oracle/signature
   diagnostics.
6. Store V07 region-use diagnostics.

Outputs:

- raw RDS files under `results/bootstrap_uncertainty_v2/raw/`
- `pair_distance_uncertainty.csv`
- `between_within_probability.csv`
- `rank_stability.csv`
- `matched_variant_beats.csv`
- `coclustering_stability.csv`
- `region_frequency.csv`
- `sigma_diagnostics.csv`
- `subsample_index_manifest.csv`
- `truth_signature_summary.csv`
- `validation_checks.csv`

### Layer 2: Confirmation BIC Queue

Layer 2 is optional until Layer 1 results are inspected. It is mandatory only
for the final confirmation set selected after Layer 1.

Do not compute BIC inside Layer 1.

Use the existing AR_Codex queue pattern:

1. Create one BIC job per unique `(experiment, replicate, S_vector)` where
   possible.
2. Store queue, cache, progress, and shard outputs under
   `results/bic_queue/uncertainty_v2/`.
3. Use `fitgStudentcopula(..., scale = NULL)`.
4. Use groupwise-MLE warm start before joint-MLE where possible.
5. Record fit strategy, initialization strategy, optimizer strategy, runtime,
   status, error, AIC, BIC, log-likelihood, and fitted nu.
6. Merge only after all required shards are complete or explicitly marked
   incomplete.

Recommended confirmation candidates:

- `V01`
- `V07`
- `C01_V07_V01`
- `C02_V07_V04`

Recommended confirmation scenarios:

- one reusable positive baseline
- one weak negative equicorrelation
- one alternating-sign or mixed-sign scenario
- one grouped-t truth and both t-copula null benchmarks if runtime allows

Outputs:

- `results/bic_queue/uncertainty_v2/bic_jobs.csv`
- cache files
- shard outputs
- progress logs
- merged BIC table
- `K_bic`, `S_star_bic`, `ARI_bic` where applicable

### Layer 3: Selected-Structure Nu/MAE Queue

Layer 3 starts only after Layer 2 merge.

Use the same stored `U` and selected structures. Do not regenerate data.

Outputs:

- `results/nu_queue/uncertainty_v2/nu_jobs.csv`
- cache/shard outputs
- merged selected-structure nu estimates
- variable-level and replicate-level MAE summaries

### Layer 4: Analysis And LaTeX Report

Layer 4 must be separated from compute.

It consumes completed Layer 1 outputs and, if available, Layer 2/3 confirmation
outputs. It writes:

- result tables
- figures
- narrative analysis
- a standalone LaTeX report

The report scaffold is:

```text
scripts/chapter4/AR_Codex/report/method3_uncertainty_v2_report.tex
```

## Workstream Split

The ABCD split is intentionally sequential at the stage gates even if different
agents or threads do the work. Workstream A fixes the design; Workstream B makes
only implementation and smoke-test changes; Workstream C runs compute and queues
from accepted code; Workstream D writes interpretation after outputs are fixed.
This separation is coherent because it keeps design claims, source changes,
production artifacts, and thesis prose from changing in the same step.

### Workstream A: Design And Spec

Owns documentation only:

- `spec.uncertainty.md`
- workstream prompts/runbook
- acceptance criteria

Does not edit experiment code and does not run production simulations.

### Workstream B: Implementation

Owns code changes for Layer 0 and Layer 1:

- Extend bootstrap-uncertainty settings.
- Add truth cases.
- Add Sigma generators.
- Add deterministic subsampling.
- Add C01/C02 variants.
- Add validation checks and smoke tests.

Does not run production. Does not write final interpretation.

### Workstream C: Execution And Queues

Owns running:

- smoke
- Layer 1 production
- Layer 2 BIC queue creation, shards, and merge
- Layer 3 nu queue creation, shards, and merge

Does not change source code except for narrow run-script fixes after reporting
the issue.

### Workstream D: Writing And Report

Owns interpretation only:

- Convert the accepted RQ, design, and claim boundaries into chapter 4 prose.
- Keep this separate from compute work to avoid mixing result generation and
  interpretation.
- Generate and maintain a new LaTeX document showing all results and analysis.

Does not run compute and does not change experiment code.

## Agent Deployment Workflow

Deploy B, C, and D only after Workstream A has a stable spec and a current
`git status --short --branch` note in `task.md`.

### Agent B: Implementation

Start Agent B first. Give it `spec.uncertainty.md`, the current `task.md`, and
the established queue conventions from `SPEC.md`.

Agent B should:

1. Run `git status --short --branch` before editing.
2. Update the Method 3 uncertainty v2 section of `task.md` with planned files,
   assumptions, and smoke acceptance criteria.
3. Implement only Layer 0/1 code and smoke checks.
4. Run smoke-only checks, not production simulations.
5. Update `task.md` with what changed, what was tested, what passed, what
   failed, assumptions, and next checks.
6. Stop after a coherent smoke-tested checkpoint.

Do not deploy Agent C until Agent B's smoke outputs and validation checks pass
or failures are explicit in `task.md`.

### Agent C: Execution And Queues

Start Agent C only after Agent B's code checkpoint is accepted.

Agent C should:

1. Run `git status --short --branch` before any compute.
2. Confirm `task.md` shows a passed smoke gate and no unresolved implementation
   blocker.
3. Run Layer 0 audit/reuse first, then Layer 1 production.
4. Inspect Layer 1 summaries before creating any BIC confirmation queue.
5. Run Layer 2 and Layer 3 only for the selected confirmation set.
6. Update `task.md` after every queue phase with completed shards, incomplete
   shards, failures, cache paths, merge status, and whether downstream phases
   are allowed.

Agent C should not edit source code. If a narrow run-script fix is required,
record the issue in `task.md` first and hand the fix back to Agent B or the main
coordinator.

### Agent D: Writing And Report

Start Agent D only after Agent C has merged the required output summaries or has
marked incomplete jobs explicitly.

Agent D should:

1. Run `git status --short --branch` before writing.
2. Read `task.md`, `spec.uncertainty.md`, Layer 1 summaries, and any Layer 2/3
   confirmation summaries.
3. Keep evidence, inference, and recommendation in separate report sections.
4. Treat `t_small_nu` and `t_large_nu` as null/signature benchmarks, not grouped
   recovery successes.
5. Compile or render the report only after the referenced result files exist.
6. Update `task.md` with report inputs, checks, limitations, and unresolved
   risks.

## Git Control

Use one integration owner for staging and committing. The safest default is:

1. Work on one task-scoped branch for uncertainty v2, for example
   `codex/uncertainty-v2`.
2. Do not have B, C, and D edit the same checkout at the same time.
3. Commit after each coherent gate:
   - A: design/spec only.
   - B: implementation plus smoke validation metadata.
   - C: execution manifests, lightweight summaries, and queue merge outputs
     that are intended to be versioned.
   - D: report text, figures, and final analysis artifacts.
4. Keep raw heavy artifacts out of commits unless they are already part of the
   repository's result-tracking convention or the user explicitly requests them.
5. Never stage unrelated files. Before every commit, review `git status` and
   stage only files owned by the current workstream.
6. Do not push, open pull requests, clean generated directories, reset, or
   discard changes unless explicitly asked.

If separate agents run in separate branches, merge in order B -> C -> D after
each gate passes. If all agents share this checkout, run them sequentially and
let only the main coordinator stage/commit.

## `task.md` Task-Check And Self-Validation

Add a dedicated `Method 3 Uncertainty v2` section to
`scripts/chapter4/AR_Codex/task.md` before implementation begins. Keep it as the
operational contract for agents, separate from this design spec.

Recommended structure:

```text
## Method 3 Uncertainty v2

### Goal
- One paragraph stating the accepted research question and non-goals.

### Git Status
- Starting branch:
- Latest status check:
- Notes about unrelated staged/untracked files:

### Stage Gates
- [ ] A design/spec accepted
- [ ] B smoke implementation passed
- [ ] C Layer 0 reuse audit passed
- [ ] C Layer 1 production merged
- [ ] C Layer 2 confirmation BIC merged or marked incomplete
- [ ] C Layer 3 nu/MAE merged or marked incomplete
- [ ] D report compiled/rendered

### Workstream B Checklist
- [ ] Truth cases implemented
- [ ] Sigma diagnostics implemented
- [ ] Deterministic subsampling implemented
- [ ] C01/C02 variants implemented
- [ ] Smoke validation passed

### Workstream C Checklist
- [ ] Reuse manifest written
- [ ] Positive baselines reused or missing fields marked
- [ ] Layer 1 production complete
- [ ] Confirmation set selected from Layer 1 evidence
- [ ] BIC queue complete/merged or incomplete explicit
- [ ] Nu queue complete/merged or incomplete explicit

### Workstream D Checklist
- [ ] Evidence section written
- [ ] Inference section written
- [ ] Recommendation section written
- [ ] Null/signature benchmarks described correctly
- [ ] Limitations and runtime costs stated

### Self-Checks
Add timestamped entries answering:
- What changed?
- What was tested?
- What passed?
- What failed?
- What assumptions were made?
- What should be checked next?
```

For task-check discipline, every agent handoff must leave `task.md` with:

- current git branch and dirty-file summary
- exact command class run, for example smoke, Layer 1, BIC shard, merge, report
- output paths created or reused
- validation checks passed/failed
- explicit permission status for the next workstream
- unresolved risks and missing fields

Self-validation must be evidence-based. Do not mark a gate complete because a
script finished; mark it complete only when the relevant output files exist,
validation rows pass, missing fields are explicit, and the next layer can
consume the artifacts without regenerating earlier layers.

## Acceptance Criteria

Workstream B smoke passes when:

- all requested scenarios generate valid Sigma diagnostics
- all sample sizes have stored subsample indices
- all variants produce finite `D_array`
- t-copula and grouped-t truth cases are represented in manifests
- validation checks pass for smoke mode

Layer 1 production passes when:

- all required raw RDS files and summary CSVs exist
- reused positive baselines are traceable in the manifest
- missing fields are explicit
- no BIC or nu computation is mixed into Layer 1

Layer 2 passes when:

- BIC jobs are unique by `(experiment, replicate, S_vector)` where possible
- cache/shard outputs are resumable
- merge produces selected structures and selected-K summaries
- failed or incomplete jobs are explicit

Layer 3 passes when:

- nu jobs use stored `U` and selected structures
- MAE summaries are produced
- failed or incomplete jobs are explicit

Layer 4 passes when:

- the LaTeX report compiles after result files and figures exist
- claims are separated into evidence, inference, and recommendation
- t-copula benchmarks are described as null/signature cases
- limitations explicitly cover negative-rho geometry, sample-size sensitivity,
  and BIC/nu runtime constraints
