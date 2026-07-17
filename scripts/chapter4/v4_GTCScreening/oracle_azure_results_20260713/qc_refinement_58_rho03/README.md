# Targeted numerical-QC refinement archive

This directory archives the completed production refinement for O1 `family_id = 3`,
`(nu1, nu2) = (5, 8)`, `rho = 0.3`, and `pseudo_seed_id = 5`.

The refinement changes neither the DGP, `L_KL = 50000`, the base or pseudo-observation seed,
the Kendall-scale construction, the `log(1.25)` KL-neighbour step, nor the strict `0.10` QC
threshold. It estimates density noise using six deterministic seed pairs at Sobol tolerances
`.0005` and `.00025`. Both O1-fixed and O2-tau pass the strict gate at both tolerances when the
predeclared aggregate three-versus-three seed noise is divided by the unchanged KL-neighbour gap.

## Contents

- `production/`: immutable copy of the complete 4-worker run, including its manifest, log,
  precomputed density checkpoints, per-seed fits, final log-ratio checkpoints, fixed profiles,
  and summaries.
- `provenance/refine_qc_58_rho03.R`: runner snapshot used to define the archived workflow.
- `provenance/oracle_qc_refine_58_rho03_handoff.md`: implementation and safe-rescoring handoff.
- `../final/oracle_numerical_qc_refinement_58_rho03.csv`: report-facing four-row QC summary.
- `../final/oracle_numerical_qc_refinement_per_seed_58_rho03.csv`: 24 per-seed fits.
- `../final/oracle_numerical_qc_refinement_tolerance_comparison_58_rho03.csv`: tolerance comparison.
- `../final/oracle_numerical_qc_refinement_status_58_rho03.csv`: strict-gate status.
- `../final/oracle_numerical_qc_refinement_seed_profiles_58_rho03.csv`: combined 504-row seed profiles.
- `../final/oracle_numerical_qc_refinement_aggregate_profiles_58_rho03.csv`: combined 84-row aggregate profiles.

The historical Azure `final/oracle_numerical_qc.csv` is intentionally retained unchanged. Its
two-seed failure rows document why this refinement was necessary. The refinement resolves the
pseudo-true numerical QC only; it does not create the missing O1 cell 5/6 scores or make the
original O1 grid complete.
