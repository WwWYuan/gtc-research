# Cross-fitted directional weighting: frozen experiment contract

Date frozen: 2026-07-18

## Research question

Can a directional template learned from an external grouped-t family recover a
material part of the q=.60 target-specific directional pseudo-LR advantage,
without using the target family's H1 count probabilities and while retaining
independently calibrated level-5% size?

This is a detection-power experiment. It does not establish unknown-partition
or structure-recovery performance. The fixed variable ordering and the common
`S0 = (1,1,1,2,2,2)` layout remain part of the experiment.

## Evidence scope

Primary evidence is restricted to the strict-QC `(nu1,nu2)=(2,8)` families:

- target `rho=.3` uses the `rho=.7` family as its only H1-template donor;
- target `rho=.7` uses the `rho=.3` family as its only H1-template donor;
- `N in {500,1000}`;
- 3,000 `H0_tau_calibration`, 1,000 `H0_tau_validation`, and 1,000 `H1`
  datasets per target cell;
- q=.60 is primary and q=.80 is a predeclared secondary region diagnostic.

Relaxed-QC `(5,8)` and `(8,15)` families may be used only as descriptive
transfer stress tests. They cannot change the primary verdict.

## Inputs

- `../o1/manifest.rds`
- `../o1/families/family_01.rds` and `family_02.rds`
- `../final/oracle_raw_scores.csv`
- `../o3-decomposition/o3_q60_component_operating_characteristics.csv`
- original Oracle generator and count helpers referenced by the O1 manifest

No O1/O2 fitting, density evaluation, or new design grid is allowed. Existing
datasets are regenerated deterministically from their stored seeds, processed
one dataset at a time, and discarded after scalar pair-count outputs are
checkpointed.

## Statistical construction

For pair `ij`, let `A_ij` and `B_ij` be the two folded directional counts and
`M_ij=A_ij+B_ij`. Under the target null,

```text
A_ij | M_ij approximately Binomial(M_ij, r0_target,ij).
```

For a donor family define its natural-parameter direction

```text
theta_donor,ij = logit(r1_donor,ij) - logit(r0_donor,ij).
```

The target H1 probabilities are prohibited when constructing either candidate.
Target H0 probabilities are allowed because null fitting/centering is part of
the deployable calibration path.

### Primary candidate: CF_LINEAR

```text
CF_LINEAR = sum_ij theta_donor,ij * (A_ij - M_ij * r0_target,ij).
```

All 15 pairs are used. A common positive rescaling of the donor vector is
irrelevant after empirical calibration, so the statistic tests transferable
direction and relative pair weighting rather than donor magnitude.

### Secondary ablation: CF_LR

Transfer the donor natural shift to the target null:

```text
r_cf,ij = logistic(logit(r0_target,ij) + theta_donor,ij)
CF_LR = sum_ij [
  A_ij log(r_cf,ij / r0_target,ij) +
  (M_ij-A_ij) log((1-r_cf,ij)/(1-r0_target,ij))
].
```

`CF_LR` asks whether the donor effect magnitude is portable. It is not eligible
to replace the primary statistic after results are seen.

### Comparators

- `T_chi2_C02`: current all-pair deployable baseline.
- `T_between_C02`: true-partition diagnostic only.
- target-specific `O3_dir_all`: directional oracle ceiling.
- target-specific full O3: reconstruction control, not a candidate.

Every candidate receives its own type-8 empirical 95th-percentile threshold
from the 3,000 independent target-cell H0 calibration datasets. Rejection uses
`score > threshold`. H0 validation and H1 seeds must be disjoint from
calibration seeds.

## Theoretical target

Under a local conditional-binomial alternative, the target directional score
is proportional to

```text
sum_ij theta_target,ij * (A_ij - M_ij*r0_target,ij).
```

Let `Sigma0` denote the null covariance matrix of the 15 centered pair-count
residuals. The local alignment diagnostic is

```text
cos_Sigma =
  (theta_donor' Sigma0 theta_target) /
  sqrt[(theta_donor' Sigma0 theta_donor)
       (theta_target' Sigma0 theta_target)].
```

If donor and target directions align, `CF_LINEAR` should retain a substantial
fraction of the target score's local noncentrality. Pair counts are dependent,
so `cos_Sigma` is a diagnostic rather than a closed-form null calibration.

Before outcome scoring, the checkpoint templates show encouraging but not
decisive geometry: between-pair ordinary cosine is 0.983 at q=.60 and 0.969 at
q=.80, with 9/9 between-pair sign agreement in both transfer directions.

## Metrics and frozen verdict gates

### Primary metrics

1. Validation size with exact binomial 95% interval.
2. H1 power with exact binomial 95% interval.
3. Paired H1 power gain over `T_chi2_C02`, with a deterministic 10,000-draw
   paired bootstrap interval.
4. Oracle-headroom recovery:

```text
(power_CF_LINEAR - power_C02) /
(power_target_directional_oracle - power_C02).
```

### Secondary diagnostics

- empirical AUC from H0 validation versus H1;
- all-pair, between-pair, and `Sigma0`-weighted donor/target cosine;
- donor/target sign agreement and pair-weight scatter;
- standardized H0/H1 score separation;
- CF_LINEAR versus target-oracle score correlation on paired H1 datasets;
- q=.80 results, reported separately from the q=.60 verdict.

### PASS

All of the following must hold for q=.60 `CF_LINEAR`:

1. In all four primary cells, validation-size point estimate is at most .08 and
   the exact 95% interval contains .05.
2. In both low-rho cells, paired power gain over C02 is at least +.10 and its
   paired 95% interval has lower endpoint above zero.
3. Median oracle-headroom recovery across the four primary cells is at least
   .50.
4. Neither high-rho cell loses more than .05 power relative to C02.

### PARTIAL / FAIL / BLOCKED

- `PARTIAL`: size is valid and gain is positive, but a material-gain or
  headroom gate is missed.
- `FAIL`: size is valid but the primary candidate has no reproducible positive
  gain, implying that the oracle advantage is too target-specific to transfer
  under this design.
- `BLOCKED`: leakage, seed overlap, reconstruction, checkpoint, schema, or
  finite-score validation fails.

No threshold or candidate definition may be changed after pilot outcomes are
read.

## Planned figures

1. **Template geometry:** donor versus target `theta` by pair, colored by
   between/within status, with identity line and q/transfer facets.
2. **Size and power:** exact-interval point plot for C02, CF_LINEAR, CF_LR,
   target directional oracle, separated into q=.60 primary and q=.80 secondary.
3. **Paired gain and headroom:** forest plot of gain over C02 with zero and
   +.10 gates; headroom recovery shown alongside it.
4. **Hard-cell separation:** H0-validation and H1 score distributions for
   `(2,8),rho=.3`, N=500/1000, standardized only for visual comparability.

## Execution gates and compute budget

Three bounded smoke cycles precede the full pilot:

1. 24 fixed datasets: algebra, leakage, seed reconstruction, and stored-O3
   agreement at q=.60/.80.
2. Small bidirectional transfer: CF_LINEAR only; verify finite scores,
   direction, calibration plumbing, and rough H0/H1 separation.
3. Add CF_LR and the q=.80 secondary path; test checkpoint/resume, output
   schemas, paired bootstrap determinism, and figure inputs.

Measured reference cost from the preceding O3 decomposition is 1,196 serial CPU
seconds and 379.8 seconds on four workers for 40,000 datasets at one q. The
strict 20,000-dataset two-q pilot is estimated at 10--14 serial CPU minutes and
3--5 minutes wall time on four workers. The main uncertainty is two-q count
construction and checkpoint I/O; no density call is permitted.

The full pilot must not start without the repository-required explicit approval
for a command plausibly exceeding two minutes. All progress goes to a log and
atomic 100-dataset checkpoints; restart validates and skips completed chunks.

## Required outputs

- `scripts/run_crossfit_directional.R`
- `checkpoints/` with atomic resumable scalar batches
- `results/template_geometry.csv`
- `results/raw_scores.csv`
- `results/calibration.csv`
- `results/operating_characteristics.csv`
- `results/paired_gain.csv`
- `results/validation_summary.csv`
- `figures/fig_template_geometry.png`
- `figures/fig_size_power.png`
- `figures/fig_paired_gain_headroom.png`
- `figures/fig_hard_cell_separation.png`
- `logs/` and `task.md`

The main agent, not the execution subagent, will interpret the frozen outputs
and author/render the final task-local Rmd.
