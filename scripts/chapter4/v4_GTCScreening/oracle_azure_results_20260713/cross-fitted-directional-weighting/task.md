# Cross-fitted directional weighting task state

- Branch: `experiment/ch4-structure-discovery`
- Stage: pilot complete and machine-validated; primary verdict PASS
- Contract: `SPEC.md`
- Scope: existing Oracle seeds/checkpoints only; primary strict-QC `(2,8)`
- Primary candidate: q=.60 leave-one-rho-out `CF_LINEAR`
- Secondary: `CF_LR` and q=.80
- Long-run approval: granted by user (option 1: subagent runs full four-worker pilot online)

## Dirty-worktree boundary

Existing changes in `multi-Q/`, `oracle_ceiling_report.Rmd/.html`, and unrelated
result folders are user/prior work. This experiment writes only inside this
directory and treats all Oracle inputs as read-only.

## Gate log

| Date | Question | Script / Rmd | Inputs | Outputs | Result | Decision |
| --- | --- | --- | --- | --- | --- | --- |
| 2026-07-18 | Is rho-to-rho directional transfer sufficiently well-defined to justify an experiment? | `SPEC.md` | strict family 01/02 count-probability checkpoints | frozen contract | At q=.60/.80, donor and target between-pair directions have 9/9 sign agreement and ordinary cosine 0.983/0.969. | Proceed to implementation and three smoke cycles after execution delegation; full pilot remains approval-gated. |
| 2026-07-18 | Can the frozen candidate be implemented without target-H1 leakage and with durable restart semantics? | `scripts/run_crossfit_directional.R` | O1 manifest/families and strict Oracle raw score keys | explicit audit/smoke1/smoke2/smoke3/pilot/finalize modes; scalar 100-dataset atomic checkpoint schema | Candidate construction has no target-p1 formal argument; checkpoints validate identity, schema, finite scores, reconstruction controls, and are skipped only after validation. | Proceed to bounded smoke cycles; do not change the frozen statistic or verdict gates. |
| 2026-07-18 | Smoke 1: do algebra, leakage, seed reconstruction, and stored score controls agree on 24 fixed datasets? | `scripts/run_crossfit_directional.R smoke1` | two fixed datasets per strict cell and hypothesis; q=.60/.80 | `smoke/smoke1_reconstruction.csv`, `smoke/smoke1_validation.csv`, `logs/smoke1.log` | PASS. Maximum O3 reconstruction differences were 4.09e-14 (q=.60) and 3.91e-14 (q=.80); maximum q=.60 C02 difference was 5.15e-14; CF_LR algebra and no-target-H1 checks passed. No scientific outcome was scored. | Proceed to Smoke 2 without redesign. |
| 2026-07-18 | Smoke 2: does q=.60 CF_LINEAR work in both rho-transfer directions with independent calibration plumbing? | `scripts/run_crossfit_directional.R smoke2` | first 20 calibration, validation, and H1 replicates per strict cell (240 datasets) | `smoke/smoke2_bidirectional_summary.csv`, `logs/smoke2.log` | PASS. All 240 scores were finite, both rho=.3<- .7 and rho=.7<- .3 transfers were present, thresholds were finite, and rough standardized H1/H0 separation ranged 1.692--3.056. Small-sample rejection rates are plumbing diagnostics, not evidence. | No setback requiring redesign; proceed to Smoke 3. |
| 2026-07-18 | Smoke 3: are CF_LR, q=.80, atomic resume, output schema, and paired bootstrap deterministic? | `scripts/run_crossfit_directional.R smoke3` | 10 calibration and 5 validation/H1 replicates per strict cell (80 datasets) | `smoke/checkpoints/`, `smoke/smoke3_figure_input.csv`, `smoke/smoke3_validation.csv`, `logs/smoke3.log` | PASS. Twelve scalar checkpoints validated; a second run skipped all 12 without changing mtimes; both q paths and both candidates were finite; the fixed-seed bootstrap repeated exactly (diagnostic CI [0.153, 0.247]). | All three implementation smokes are coherent. Start the pre-approved 20,000-dataset pilot with the frozen contract and four workers. |
| 2026-07-18 | Does the frozen full strict pilot finish durably without new O1/O2 or density work? | `CROSSFIT_CORES=4 CROSSFIT_CHUNK_SIZE=100 Rscript scripts/run_crossfit_directional.R pilot` | 20,000 existing strict Oracle dataset seeds; q=.60/.80 | `checkpoints/` (200 atomic 100-dataset RDS batches), `logs/pilot.log` | PASS. 200/200 units and 20,000/20,000 datasets validated. Wall time was 33.1 s; summed worker-unit time was 128.4 s. A restart validated/skipped all 200 units in 0.0 s (`logs/pilot_resume.log`). Only scalar pair counts/scores were persisted. | Proceed to frozen finalization; no candidate or gate changes. |
| 2026-07-18 | Finalization setback: can a metadata-only implementation bug be isolated without changing scores? | `scripts/run_crossfit_directional.R finalize` | completed pilot checkpoints | `logs/finalize.log` | First finalize attempt failed because the cell-q `split()` used the full evaluated-row grouping vector after metadata de-duplication. The pilot checkpoints and score definitions were unaffected. A narrow patch made the grouping vector from the same de-duplicated metadata table. | Rerun only finalize; do not regenerate pilot data or alter thresholds. |
| 2026-07-18 | Does external-rho CF_LINEAR pass the predeclared q=.60 power/size/transfer gates? | `scripts/run_crossfit_directional.R finalize` | 200 validated pilot checkpoints | `results/`, `figures/`, `logs/finalize.log` | PASS. All 15 machine checks passed. q=.60 CF_LINEAR size was .046--.054. Low-rho gain over C02 was +.222 [+.193,+.252] at N=500 and +.295 [+.264,+.326] at N=1000. High-rho gains were +.321 and +.130. Median oracle-headroom recovery was 1.038. q=.80 secondary gains were +.246, +.354, +.284, and +.130. | Preserve the frozen PASS result for main-agent interpretation and report writing. Do not treat this detection result as unknown-partition recovery evidence. |
| 2026-07-18 | Does an independent main-agent recomputation reproduce the primary result? | direct recomputation from `results/raw_scores.csv` | 240,000 scalar rows; frozen type-8 rule | console audit; `results/operating_characteristics.csv` | PASS. Recomputed q=.60 CF_LINEAR thresholds, validation sizes, and powers exactly matched all four published cells. Runner inspection confirmed that candidates receive target p0 and donor p0/p1 only; target p1 is confined to oracle controls. | Proceed to task-local report, retaining the fixed-partition/direction limitation. |
| 2026-07-18 | Can the frozen evidence be converted into a self-contained, writing-ready report without broadening the claim? | `crossfit_directional_report.Rmd` | frozen SPEC, machine-validated CSVs, four PNGs, prior O3 attribution | `crossfit_directional_report.html`; `logs/report_render.log` | PASS. Render completed without report errors; HTML contains nine numbered sections, seven tables, and four embedded figures. The claim--evidence handoff separates supported detection claims, the q=.80 boundary, and unsupported structure-recovery claims. | Experiment/report complete. The next experiment must be a separately calibrated partition/orientation scan before any structure-recovery claim. |

## Final artifact coverage

- `results/raw_scores.csv`: 240,000 scalar score rows.
- `results/calibration.csv`: 48 independent type-8 thresholds.
- `results/operating_characteristics.csv`: 96 exact-interval endpoint rows.
- `results/paired_gain.csv`: 16 paired candidate contrasts, each with a deterministic 10,000-draw bootstrap interval.
- `results/template_geometry.csv`: 120 pair/cell/q geometry rows, including empirical target-null covariance alignment.
- `results/validation_summary.csv`: 15/15 machine checks PASS.
- `figures/`: four required PNGs visually inspected and readable.
- Reconstruction maxima: O3 q=.60 5.68e-14, O3 q=.80 6.39e-14, q=.60 C02 5.12e-13.
- `crossfit_directional_report.Rmd` and self-contained
  `crossfit_directional_report.html`: main-agent interpretation, theory,
  figures, claim--evidence handoff, limitations, and next decision.
