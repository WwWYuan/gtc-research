# `exchEVTest(CFG)` positive-correlation smoke handoff

## Scope and interpretation

This package contains the complete Windows smoke experiment for the limited
question of whether the Pickands/CFG structural projection shows enough
preliminary sensitivity under a positively correlated grouped-Student-t
alternative to justify proposing a larger pilot.

`copula::exchEVTest(..., estimator = "CFG")` is used only as a structural
projection benchmark. This is not a theoretically validated grouped-t test,
the smoke rejection frequencies are not precise size or power estimates, and
the results are not final thesis evidence.

No pilot or production experiment was run.

## Original paths

- Repository root: `D:\Wei`
- Runner: `D:\Wei\scripts\chapter4\v4_GTCScreening\run_exchEVTest_CFG_smoke.R`
- Validator: `D:\Wei\scripts\chapter4\v4_GTCScreening\validate_exchEVTest_CFG_smoke.R`
- Run root: `D:\Wei\results\chapter4\v4_GTCScreening\exchEVTest_CFG\cfg_smoke_20260717T143124`
- Run ID: `cfg_smoke_20260717T143124`

Paths inside this package are relative and may be copied to a different
machine. Do not reuse the original absolute paths blindly.

## Environment

- Windows
- Git: 2.55.0.windows.3
- R: 4.6.1 (2026-06-24 ucrt)
- `copula`: 1.1-7
- `nvmix`: 0.1-2
- R user library used on the source PC:
  `C:\Users\zengq\AppData\Local\R\win-library\4.6`
- Python, RStudio, and Rtools were not installed.

Installation commands used:

```powershell
winget install --id Git.Git -e --source winget
winget install --id RProject.R -e --source winget
Rscript -e "options(repos=c(CRAN='https://cloud.r-project.org')); install.packages(c('copula','nvmix'), dependencies=TRUE, type='binary')"
```

The system R library was not writable, so packages were installed in the user
library above. A new Git repository was initialized at `D:\Wei` because the
directory initially contained only the original handoff document.

## Approved smoke configuration

| Field | Value |
|---|---:|
| Correlation parameter | `rho = 0.7` |
| Sample size | `sample_n = 500` |
| Null | ordinary t copula, common `df = 5` |
| Alternative | grouped-t copula, `df = c(2, 8)` |
| Null groupings | `c(1, 1)` |
| Alternative groupings | `c(1, 2)` |
| Repetitions | 12 per scenario |
| CFG calibration | `N_mult = 99` |
| CFG grid | `cfg_m = 50` |
| Estimator | `CFG` |
| Derivatives | `Cn` |
| Threshold | `alpha = 0.05` |
| Seed rule | `20260717L + unit_id` |

The scale matrix used for both scenarios was

```text
Sigma = [1.0  0.7]
        [0.7  1.0]
```

The parameter `rho = 0.7` is the off-diagonal latent scale/correlation
parameter, not an observed Pearson, Spearman, or Kendall correlation.

## Parallel and resource configuration

- Detected capacity: 14 physical cores, 20 logical processors
- Total memory: 31.78 GB
- Available memory near launch: approximately 19.6 GB
- Observed single R-process peak working set: 242.6 MB
- Parallel method: base-R PSOCK, Windows-compatible
- Worker count: 6
- Estimated serial time for 24 units: 47.0 seconds
- Estimated parallel wall time: 12.5 seconds
- Actual initial smoke wall time: 9.0 seconds
- Resume-validation wall time: 0.84 seconds

Six workers were selected conservatively to leave CPU and memory capacity for
Windows, Codex, and interactive use. The main estimate uncertainty was CFG
calibration runtime variation and PSOCK startup overhead.

## Result summary

| Scenario | Requested | Completed | Failed | Rejection frequency | Mean statistic | Median statistic | p-value Q1 | Median p-value | p-value Q3 | Median unit seconds |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `null_t5` | 12 | 12 | 0 | 0.00 | 0.01450648 | 0.01005626 | 0.3900 | 0.600 | 0.715 | 2.025 |
| `gtc_2_8` | 12 | 12 | 0 | 0.25 | 0.06215596 | 0.04465057 | 0.0525 | 0.260 | 0.575 | 1.980 |

With only 12 repetitions per scenario, rejection frequencies are smoke
diagnostics and do not provide sufficiently precise size or power estimates.

The grouped-t alternative produced larger statistics and 3/12 rejections,
compared with 0/12 under the ordinary-t null. This is preliminary directional
separation only; it does not establish grouped-t identification.

## P-value calibration

Each unit first computes its observed statistic and then performs 99 Gaussian
multiplier calibrations inside the same `exchEVTest()` call. The continuous
samples had no ties, so the multiplier path was used rather than the special
ties bootstrap. No grouped-t samples are regenerated for this calibration.

The package implementation computes

```text
p = (number of multiplier statistics >= observed statistic + 0.5) / 100
```

so the possible p-values are `0.005, 0.015, ..., 0.995`.

## Durability and validation

- 24/24 smoke units have one readable terminal checkpoint.
- All 24 smoke checkpoints have `status = "success"`.
- Unit IDs and seeds are unique and deterministic.
- Raw results contain no duplicate unit IDs.
- All successful statistics are finite.
- All successful p-values lie in `[0,1]`.
- Both scenarios have exactly 12 rows.
- A full resume run validated and skipped all 24 checkpoints.
- An isolated failure probe produced a separate error checkpoint without
  touching valid work.
- The final validation script returned `FINAL_VALIDATION=PASS`.
- Raw scalar results and summaries are separate.
- No Oracle, Chapter 3, unrelated Chapter 4, pilot, or production artifacts
  were created or overwritten.

## Reproduction and resume

After installing R, `copula`, and `nvmix`, adjust the runner's user-library
path if needed. From the restored repository root, run:

```powershell
Rscript scripts\chapter4\v4_GTCScreening\run_exchEVTest_CFG_smoke.R `
  --mode=smoke `
  --run-id=cfg_smoke_20260717T143124 `
  --workers=6
```

With the included run directory restored at the runner's expected relative
location, this command validates and skips completed checkpoints. Do not pass
`--overwrite=true` unless replacing valid work is explicitly intended.

Validate the completed smoke with:

```powershell
Rscript scripts\chapter4\v4_GTCScreening\validate_exchEVTest_CFG_smoke.R `
  results\chapter4\v4_GTCScreening\exchEVTest_CFG\cfg_smoke_20260717T143124
```

## Package layout

- `HANDOFF.md`: this document
- `source_handoff/`: original execution handoff
- `scripts/`: durable runner and validation script
- `results/`: complete stage A, stage B, isolated failure probe, benchmark,
  smoke raw results, summaries, manifests, READMEs, and checkpoints

## Final recommendation

`PROPOSE PILOT`

This recommendation does not authorize a pilot. Obtain explicit approval and
design a more precise pilot before running additional repetitions or settings.
