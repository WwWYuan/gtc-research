# Thesis State

## Purpose

This file tracks the dynamic research state for the master's thesis project on grouped-t copulas. `AGENTS.md` defines how Codex should work in this repository; this file records what the thesis is currently trying to prove, what evidence exists, what experiments are in progress, and what still needs validation.

## Research Goal

Develop, evaluate, and explain methods for recovering grouped degrees-of-freedom structures in grouped-t copula data.

The current work focuses on:

- Simulation from grouped-t copulas using `nvmix::rgStudentcopula()`.
- Fitting grouped-t copula models with `nvmix::fitgStudentcopula()`.
- Selecting the number of groups `K`.
- Recovering the group structure vector `S`.
- Estimating grouped degrees of freedom `nu` conditional on a candidate structure.
- Comparing hierarchical clustering, asymmetry-ratio based distances, bootstrap procedures, and model-selection criteria.

## Working Thesis Story

Grouped-t copulas can represent heterogeneous tail dependence through group-specific degrees of freedom. The practical problem is not only estimating parameters when the grouping is known, but recovering the latent grouped structure from data.

The intended story is:

1. Explain why grouped degrees of freedom matter for dependence modeling.
2. Show the statistical challenge: group structure is latent and can be difficult to recover from finite samples.
3. Build or evaluate a pipeline that converts simulated copula samples into pairwise evidence of asymmetric tail behavior.
4. Use this evidence to construct a dissimilarity matrix and recover groups through hierarchical clustering.
5. Select `K` using criteria such as WCSS knee detection, AIC/BIC, or bootstrap stability.
6. Validate the method through simulation settings where the true grouping is known.
7. Discuss where the method succeeds, where it fails, and which assumptions limit the conclusions.

## Current Project Map

Key project files and directories:

- `Script/Functions/`: reusable helper functions.
- `Script/chapter 3/`: estimation simulations and fit-method comparisons.
- `Script/chapter4/`: main group-selection, bootstrap, clustering, and asymmetry-ratio work.
- `Script/chapter4/AR method pipline script.R`: reusable AR-to-distance-to-clustering helpers.
- `Script/chapter4/Bootstrap_AR_consensus.R`: consensus-matrix bootstrap clustering, source-safe with `run_mode <- "none"`.
- `Script/chapter4/Bootstrap_AR_median.R`: median-distance bootstrap variant.
- `Script/chapter4/run_chapter4_repetitive_bootstrap.R`: repeated bootstrap runner.
- `Output/`: generated research artifacts.
- `ReportWorking_VScode/overleaf_69ef5e102821ba3b510635fd/`: LaTeX thesis/report draft, also a nested git repository.
- `literature/`: literature notes and papers.
- `scripts/chapter4/AR_Codex/`: recent Codex-assisted chapter 4 analysis artifacts.

## Reproducible Research Preferences

Use R/RStudio workflows by default. Prefer `.R`, `.Rmd`, or `.qmd` over Jupyter unless explicitly requested.

When adding or revising analysis:

- Preserve random seeds and document why a seed changes.
- Run small verification settings before production-sized simulations.
- Keep generated plots, RDS files, and CSV outputs separate from source code.
- Prefer project-relative paths via `file.path()` instead of absolute paths.
- Record package dependencies when a new package is required.
- Do not install packages globally without explicit approval.
- Avoid broad refactors of exploratory `.Rmd` files unless the task explicitly targets cleanup.

Recommended future reproducibility improvements:

- Add `renv` once the package set is stable.
- Consider a `targets` or Makefile-style pipeline for chapter 4 production analyses.
- Maintain a clear mapping from each figure/table to the script and input data that generated it.
- Keep simulation settings in named config objects or data frames rather than scattered constants.

## Claim-Evidence Matrix

Use this table to keep claims honest. Every major thesis claim should eventually link to literature, simulation evidence, figures/tables, and limitations.

| Claim | Evidence Needed | Current Evidence | Figure/Table | Status | Limitations |
| --- | --- | --- | --- | --- | --- |
| Grouped-t copulas can represent heterogeneous tail dependence through group-specific degrees of freedom. | Literature support; model definition; illustrative simulation. | Project uses `nvmix` grouped-t copula functions. | TBD | Draft | Need precise citations and formal model exposition. |
| Pairwise asymmetry ratios contain useful information for recovering grouped degrees-of-freedom structures. | Simulation where true `S` is known; AR heatmaps; clustering recovery metrics. | Chapter 4 AR pipeline and recent AR_Codex analyses. | TBD | In progress | Need robustness across dimensions, sample sizes, group separation, and correlation structures. |
| Hierarchical clustering on AR-derived distances can recover latent groups under favorable conditions. | ARI/NMI or equivalent metrics across repeated simulations. | Chapter 4 clustering scripts and bootstrap variants. | TBD | In progress | Need failure modes and comparison against alternatives. |
| Bootstrap procedures can quantify uncertainty or improve stability of recovered grouping. | Repeated bootstrap experiments; consensus or median-distance outputs; stability diagnostics. | `Bootstrap_AR_consensus.R`, `Bootstrap_AR_median.R`, and related outputs. | TBD | In progress | Need computational cost and parameter sensitivity discussion. |
| Model-selection criteria such as AIC/BIC or WCSS knee detection can help choose `K`, but may behave differently across scenarios. | Controlled simulation grid; comparison of selected `K` vs true `K`. | `Cluster_Evaluation_Metrics.R` and chapter 4 outputs. | TBD | In progress | Need systematic comparison and clear recommendation boundaries. |

## Experiment Log

Add one entry per meaningful experiment or analysis revision.

| Date | Question | Script / Rmd | Inputs | Outputs | Result | Decision |
| --- | --- | --- | --- | --- | --- | --- |
| 2026-06-13 | Establish thesis workflow state and reproducibility checklist. | `THESIS_STATE.md` | `AGENTS.md`; current project layout | `THESIS_STATE.md` | Project-level research state initialized. | Use this file as the dynamic dashboard for future Codex sessions. |

## Literature Matrix

Use this section or a separate CSV/Markdown table to track papers.

| Paper | Topic | Method / Model | Main Result | Relevance to Thesis | Use In Chapter | Open Questions |
| --- | --- | --- | --- | --- | --- | --- |
| TBD | Grouped-t copulas | TBD | TBD | Model background and motivation. | Chapter 2 / 3 | Need canonical citations. |
| TBD | Tail dependence and t copulas | TBD | TBD | Supports motivation for degrees-of-freedom heterogeneity. | Chapter 2 | Need precise connection to grouped structure. |
| TBD | Hierarchical clustering / model selection | TBD | TBD | Supports clustering evaluation and `K` selection. | Chapter 4 | Need defensible criteria and limitations. |

## Writing Plan

Proposed thesis structure:

1. Introduction: motivation, research problem, contribution boundaries.
2. Background: copulas, t copulas, grouped-t copulas, tail dependence, estimation.
3. Simulation and estimation groundwork: grouped-t simulation, fitting, baseline behavior.
4. Group recovery methodology: AR-based distance, hierarchical clustering, `K` selection, bootstrap variants.
5. Results: controlled experiments, recovery metrics, robustness checks, failure modes.
6. Discussion and conclusion: what is supported, what remains uncertain, practical recommendations.

Writing rule: do not advance a strong claim into the manuscript unless the claim has an evidence row above or is clearly marked as motivation/speculation.

## Suggested Skill Usage

Use relevant Codex skills when they improve reproducibility or quality:

- Use `$pdf` for reading papers and extracting methods, claims, assumptions, figures, and evidence.
- Use `nature-reader` or related Nature skills when reading or summarizing academic papers.
- Use `nature-writing`, `nature-polishing`, and `nature-reviewer` when drafting, revising, or stress-testing thesis prose.
- Consider `quarto-authoring` later if the project moves from `.Rmd` to Quarto or needs `.qmd` reports.
- Consider a future custom `r-thesis-research` skill for this project once the workflow stabilizes.

## When To Split Work

Suggest a separate thread or worktree when it would make the workflow more reproducible or reduce interference between unrelated changes.

Good split candidates:

- Literature review and citation synthesis.
- Experiment implementation or refactoring.
- Production runs and output regeneration.
- Figure/table generation for the thesis.
- Manuscript drafting in the nested LaTeX repository.
- Large exploratory changes that may not be kept.

Do not split for:

- Single-paper reading.
- Small script edits.
- One-off result interpretation.
- Minor prose revisions.
- Lightweight checks that do not modify source or outputs.

## Current Risks And Open Questions

- No `renv.lock` or formal dependency lockfile exists yet.
- Some scripts use absolute paths; portability should improve gradually when touched.
- Long simulations may be expensive; verification should use small settings first.
- Generated `Output/` artifacts need clear provenance before being cited in the thesis.
- The nested thesis draft repository under `ReportWorking_VScode/` must be handled separately from the root repository.
- The exact research question, final evaluation metrics, and chapter 4 experiment grid still need to be frozen before final writing.

## Next Checkpoint

Before the next major thesis-writing push:

1. Identify the current primary chapter 4 method variant.
2. List the simulation settings that should appear in the final thesis.
3. Map each existing figure/table candidate to the script and output file that generated it.
4. Fill at least five key papers into the literature matrix.
5. Decide whether to create `renv.lock` now or after the next experiment round.
