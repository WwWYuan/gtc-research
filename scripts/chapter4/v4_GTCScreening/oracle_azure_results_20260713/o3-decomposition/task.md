# O3(q=.60) occupancy/directional decomposition

- Branch: `experiment/ch4-structure-discovery`
- Scope: deterministic reanalysis of the existing Oracle datasets; no new Monte Carlo design.
- Inputs: original O1 manifest, eligible family checkpoints, primary/sensitivity scalar raw scores.
- Output root: this directory only.
- Gates:
  1. Population algebra/schema smoke.
  2. Fixed unique-dataset seed reconstruction audit.
  3. Benchmark plus atomic checkpoint/resume smoke.
  4. Full scalar reconstruction and independent statistic-specific calibration.
  5. Report render and visual QA.
- Existing dirty files are user work and must be preserved. The report is appended in place; original Oracle results are read-only.

## Status

Audit attempt 1 reconstructed all 24 fixed datasets with maximum absolute
O3-score difference about `3.2e-14`, but stopped in the benchmark summary
because a dplyr `summarise()` name shadowed the input weight column. This is an
implementation-only failure after the scientific reconstruction checks; the
summary expression was narrowed and the audit was rerun.

All three smoke gates now pass. The final 24-dataset audit has maximum O3-score
difference `4.09e-14`, population KL error `1.89e-16`, and zero non-folded C02
pairs. The measured estimate is about 1,196 serial CPU seconds or 359 seconds
wall time on four workers. Full production reconstruction was authorized by the
user.

Production and reporting are complete. Four workers reconstructed all `40,000`
eligible datasets in `400/400` atomic 100-dataset checkpoints in about `380`
seconds wall time; restart validation found zero invalid or quarantined
checkpoints. Finalization wrote `760,000` pair-component rows, `72` independent
component calibrations, `72` operating-characteristic rows, and `48` paired
power contrasts. All validation gates pass: the maximum saved-versus-rebuilt
full-score error is `5.68e-14`, both sample-level decomposition errors are below
`5.1e-13`, calibration and validation seeds are disjoint, and all scores are
finite.

The four final figures passed visual QA. The updated
`../oracle_ceiling_report.Rmd` renders successfully to
`../oracle_ceiling_report.html`; the only render messages are environment
locale warnings and knitr's pre-existing `setwd()` restoration notice. The
latest report contains the decomposition, independently calibrated component
power, raw A/B/C cancellation, directional-pair diagnostic, information-loss
attribution, and a writing-ready claim--evidence row. No original Oracle input
artifact was modified.
