# Goal Session Prompt: Unsupervised Grouped-t Copula Structure Discovery

Work in `/Users/wei/Documents/Projects/Grouped_t_copula`.

You are running a long goal session. Your objective is to discover, implement, and test unsupervised methods for detecting grouped-t copula group structure from
data. The final output must include a runnable Rmd for a small intuition run, a full evaluation pipeline, and a performance report on simulated datasets.

Read first:

1. `AGENTS.md`
2. `scripts/chapter4/AR_Codex/README.md`
3. `scripts/chapter4/AR_Codex/report/method3_exploration_synthesis_codex.tex`
4. `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/experiment_contract.md`
5. `scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/scenario_grid.csv`

Before editing, run:

```sh
git status --short --branch
```

## Core Research Goal

Find one or more unsupervised procedures that can:

1. distinguish grouped-t copula data from ordinary t-copula and Gaussian copula null data; and
2. for grouped-t data, estimate the number of groups `K` and group structure `S` with strong ARI against the true simulation labels.

The method can be an algorithm, a statistical test, a bootstrap diagnostic, a model-selection procedure, or a hybrid. Do not restrict yourself to the existing asymmetry-ratio Method 3, but use existing AR_Codex code as a baseline and infrastructure when useful.


## Method Discovery Requirements

Start with a compact candidate list, then test and prune. At minimum 5 candidates each iteration, compare:

- a plain existing AR_Codex baseline, such as V01/V04/V07/C01_V07_V01/C02_V07_V04;
- at least one null-calibrated grouped-t evidence score;
- at least one method that is not just a direct reuse of the existing AR distance-to-hclust pipeline.

Examples you may consider:

- Search the website, use analytical tools/skills;
- pairwise exchangeability/asymmetry tests, with bootstrap p-values, FDR control, and graph clustering; preserve intact pairwise matrix, do not compress row-mean；
- ordinary t null-calibrated AR statistic：for fixed fitted t copula bootstrap, compare if observed AR matrix exceeds null；
- graph method：significant non-exchangeable pair as weight, then do community detection；
- model-confirmation layer：perform grouped-t likelihood/BIC to candidate partition, and compare with ordinary t null；
- K selection is not solely decided by silhouette/WCSS, but null-calibrated grouped evidence + grouped-t fit confirmation。

## Method Admission Gate

For each candidate method, write a short admissibility note before coding:

1. What population-level quantity does the method estimate?
2. Under ordinary t copula with common df, should this quantity be zero, constant,
   exchangeable, or otherwise null-invariant?
3. Under grouped-t copula, why should the quantity differ by df group?
4. How does the method avoid being dominated by Sigma geometry?
5. What information is discarded by aggregation?
6. Give one reason the method might fail before simulation.

Do not pilot a method if this note shows it cannot distinguish grouped-t
structure from ordinary t/Gaussian null behavior.

## Required Deliverables

Create or update files under:

```text
scripts/chapter4/AR_Codex/goals/unsupervised_structure_discovery/
```

## Hard Completion And Iteration Rules

The goal is not complete merely because a pipeline ran or a negative report was written.

Completion requires at least one final method that satisfies:

- grouped cases with `N >= 500`: mean selected-structure ARI >= 0.8;
- null cases: calibrated `Pr(K > 1)` or grouped rejection rate <= 0.10;

Do not run production until a pilot method satisfies the pilot success gate:

- grouped pilot cases with `N >= 500`: mean selected-structure ARI >= 0.8;
- null pilot cases: grouped false positive rate <= 0.10.

If no pilot method satisfies the gate, iterate method design diagnose failure, and run another pilot. 

Each iteration must include:

1. diagnose failure layer: distance signal, tree recovery, K selection, null
   calibration, parameter/model confirmation, or bootstrap stability;
2. modify one method component or add one justified candidate;
3. rerun the pilot;
4. compare against previous pilot results.

After three failed pilot-design cycles, stop and report blocked status with:

- methods tried;
- best grouped selected ARI and oracle-K ARI;
- null false positive rates;
- diagnosis of why the target appears unattainable under current assumptions;
- concrete options for relaxing assumptions or changing the method class.

## Task Log Requirement
Maintain a `task.md` file under the goal directory. Record the workflow, commands
run, intermediate results, failure diagnoses, method changes, and next-step
decisions there. Before each stage gate and before marking the goal complete,
review `task.md` as a self-check and update it.