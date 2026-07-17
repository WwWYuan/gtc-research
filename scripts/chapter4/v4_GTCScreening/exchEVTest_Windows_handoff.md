# Windows execution handoff: positive-correlation `exchEVTest(CFG)` smoke

You are responsible for preparing and running a minimal positive-correlation
`copula::exchEVTest(..., estimator = "CFG")` smoke experiment on a new Windows
PC. The machine initially has Codex only: assume that R, Python, RStudio, and the
required R packages are absent.

Do not install Python. Python is not required for this task.

## 1. Research objective and boundary

Answer this limited question:

> Does the Pickands/CFG structural projection show enough preliminary
> sensitivity under a positively correlated grouped-Student-t alternative to
> justify designing a larger pilot?

Treat `exchEVTest(CFG)` only as a structural-projection benchmark. It was
developed for exchangeability testing in bivariate extreme-value copulas, while
the grouped-t copula is not an extreme-value copula. Therefore:

- do not call this a theoretically validated grouped-t test;
- do not interpret smoke rejection frequencies as precise size or power;
- do not infer that grouped-t structure has been identified from a rejection;
- do not reject weighted q-surface CvM as a future method if CFG has low power;
- do not use smoke results as final thesis evidence.

Complete environment setup, implement a durable runner, run only the approved
smoke stages, summarize the result, and stop. Do not start a pilot or production
grid without new user approval.

## 2. Confirm all paths before changing anything

The source computer and the Windows computer do not have the same directory
layout. Do not copy any absolute path from this handoff.

Before installing packages, editing code, or creating results:

1. Locate the actual `Grouped_t_copula` repository on the Windows PC.
2. Confirm the repository root by locating its `AGENTS.md` and relevant
   `scripts` directories.
3. Run `git status --short --branch` from the confirmed repository root.
4. Read every applicable `AGENTS.md` between the repository root and the
   intended script location.
5. Inspect the repository for an existing Chapter 4 or `v4_GTCScreening`
   location and for reusable simulation helpers.
6. Show the user the resolved repository root, intended script path, intended
   output root, and current Git status before launching a run.

If the repository is absent, stop and ask the user for the repository, archive,
or clone address. Do not reconstruct the project from this document.

Choose the script and output layout after inspecting the Windows repository.
Do not assume that this handoff's own location exists there. Keep the new CFG
experiment isolated from Oracle results, reports, raw scores, and unrelated
Chapter 3 or Chapter 4 caches.

Never overwrite or clean existing results. Use a unique run identifier or an
explicitly confirmed resume directory.

## 3. Install the minimum Windows environment

Use PowerShell. Prefer official/current package sources and verify commands
before executing them because Windows package identifiers may change.

Install Git if it is missing. A likely command is:

```powershell
winget install --id Git.Git -e
```

Install the current supported R release. First inspect what `winget` offers:

```powershell
winget search --name R
```

If the official R Project package is available, install that exact package.
Restart PowerShell and verify:

```powershell
git --version
where.exe Rscript
Rscript --version
```

If `Rscript` is installed but not on `PATH`, locate `Rscript.exe` under
`C:\Program Files\R` and either use its absolute path or add its containing
directory to the current PowerShell session. Record the resolved executable
path.

Install only the R packages needed by the final implementation. At minimum,
the experiment needs `copula` and `nvmix`. Prefer Windows binaries:

```powershell
Rscript -e "options(repos=c(CRAN='https://cloud.r-project.org')); install.packages(c('copula','nvmix'), dependencies=TRUE, type='binary')"
```

Verify the environment:

```powershell
Rscript -e "library(copula); library(nvmix); cat('R=', R.version.string, '\n'); cat('copula=', as.character(packageVersion('copula')), '\n'); cat('nvmix=', as.character(packageVersion('nvmix')), '\n'); print(args(copula::exchEVTest))"
```

Do not install Rtools unless binary installation fails and the error explicitly
shows that source compilation is required. If Rtools becomes necessary, select
the version matching the installed R release and explain the reason before
installing it. Do not install RStudio unless the user separately requests it.

The reference interface observed with `copula` 1.1-6 is:

```r
exchEVTest(
  x,
  N = 1000,
  estimator = c("CFG", "Pickands"),
  ties = NA,
  ties.method = ...,
  m = 100,
  derivatives = c("Cn", "An")
)
```

Confirm the installed version's actual interface. In the runner, call the data
sample size `sample_n` and the `exchEVTest()` calibration count `N_mult`; never
use the ambiguous name `N` for both.

## 4. Inspect and reuse the project's actual simulation API

Search the Windows repository before writing a new simulation helper:

```powershell
rg -n "rgStudentcopula|exchEVTest|groupings|df|scale" .
```

Use the installed `nvmix::rgStudentcopula()` API confirmed on that machine. The
intended bivariate calls are equivalent to:

```r
Sigma <- matrix(c(1, rho, rho, 1), nrow = 2, byrow = TRUE)

# Exchangeable ordinary-t null
U_null <- nvmix::rgStudentcopula(
  n = sample_n,
  groupings = c(1, 1),
  df = 5,
  scale = Sigma
)

# Strong grouped-t alternative
U_alt <- nvmix::rgStudentcopula(
  n = sample_n,
  groupings = c(1, 2),
  df = c(2, 8),
  scale = Sigma
)
```

Run the CFG statistic using the installed function's confirmed arguments. The
intended call is equivalent to:

```r
test <- copula::exchEVTest(
  x = U,
  N = N_mult,
  estimator = "CFG",
  m = cfg_m,
  derivatives = "Cn"
)
```

Check that `U` is a finite two-column matrix in `[0,1]` before calling the test.
Record both the returned statistic and p-value.

## 5. Smoke specification

Use this minimal scientific design unless an incompatibility is discovered and
reported:

| Field | Value |
|---|---:|
| Correlation | `rho = 0.7` |
| Sample size | `sample_n = 500` |
| Null | ordinary t, common `df = 5` |
| Alternative | grouped t, `df = c(2, 8)` |
| Repetitions | 12 per scenario |
| CFG calibration count | `N_mult = 99` |
| CFG grid size | `cfg_m = 50` |
| Derivative method | `Cn` |
| Rejection threshold | `alpha = 0.05` |

This creates 24 durable work units: two scenarios times 12 repetitions. Twelve
repetitions cannot estimate size or power precisely; they are sufficient only
for pipeline validation, runtime measurement, and a preliminary directional
comparison.

Do not silently add `rho = 0.3`, `sample_n = 1000`, `(5,8)`, negative
correlations, additional degrees-of-freedom families, `N_mult = 999`, more
repetitions, `exchTest+BH`, or weighted q-surface CvM.

## 6. Choose the worker count and parallel method from the actual PC

Do not assume six workers. Inspect:

- logical and physical CPU capacity where available;
- total and currently available memory;
- whether the machine is also being used interactively;
- the measured peak memory and elapsed time of a single work unit;
- Windows compatibility of the proposed parallel method.

Select and document a conservative worker count after the single-unit runtime
benchmark. Leave enough CPU and memory for Windows and Codex. If memory cannot
be measured reliably, start with fewer workers and increase only after observing
stable usage.

The implementation must satisfy these rules regardless of the chosen parallel
framework:

- it must work on Windows; do not rely on Unix fork-only behavior;
- every worker must receive deterministic, non-overlapping units and seeds;
- workers must never append concurrently to one CSV or RDS file;
- every work unit must write to its own checkpoint path;
- load balancing must not change a unit's seed;
- the actual worker count and method must be recorded in the manifest;
- worker failures must be captured as result rows, not silently dropped;
- the cluster/backend must be shut down cleanly on normal exit and errors.

Base R PSOCK clusters are acceptable, but they are not mandatory. Choose the
simplest correct Windows-compatible implementation after inspecting the
machine and repository. Avoid new parallel packages unless they materially
simplify a durable implementation.

## 7. Deterministic units and atomic checkpoints

Define one scenario-repetition combination as one durable work unit. Assign a
stable `unit_id` and deterministic seed, for example:

```r
seed <- 20260717L + unit_id
set.seed(seed)
```

The same unit must produce the same simulated sample and result after a resume,
independent of worker scheduling.

Write one checkpoint per unit. Write it atomically in the same directory:

```r
tmp <- paste0(final_path, ".tmp-", Sys.getpid())
saveRDS(result, tmp)
if (!file.rename(tmp, final_path)) {
  stop("Atomic checkpoint rename failed: ", final_path)
}
```

On restart:

1. detect an existing unit checkpoint;
2. confirm that `readRDS()` succeeds;
3. validate its run ID, unit ID, scenario, repetition, seed, and configuration;
4. skip a valid completed checkpoint by default;
5. report a corrupt or incompatible checkpoint explicitly;
6. require an explicit overwrite option before replacing valid work.

Capture errors with `tryCatch()`. An error checkpoint must include the unit
identity, seed, elapsed time, status, and full error message. Never retain all
results only in memory and write them at the end.

After all units have reached a terminal state, merge validated checkpoints into
separate raw-results and summary files. The merge must reject duplicate unit
IDs and must not treat error checkpoints as successful tests.

## 8. Terminal progress requirements

At run start, print:

- resolved repository root;
- resolved script path;
- resolved run/output/checkpoint paths;
- run ID and mode;
- R and package versions;
- detected CPU and memory information;
- selected worker count and parallel method;
- configuration and total number of units.

For every durable unit, print messages equivalent to:

```text
[START] unit=3/24 scenario=gtc_2_8 rep=3 sample_n=500 rho=0.7 seed=...
[DONE ] unit=3/24 elapsed_sec=... p_value=... checkpoint=...
[SKIP ] unit=3/24 validated_checkpoint=...
[ERROR] unit=3/24 elapsed_sec=... message=... checkpoint=...
```

Parallel output may arrive out of order, so always include `unit_id`, total
units, scenario, and repetition. Do not rely on an animated progress bar as the
only record.

At run completion, print completed, skipped, and failed counts; total elapsed
time; selected worker count; and the absolute paths of the checkpoint root,
raw-results file, summary file, and manifest.

## 9. Required result schema

Each raw result must contain at least:

```text
run_id
unit_id
scenario
dgp
sample_n
rho
df_label
groupings_label
rep
seed
estimator
N_mult
cfg_m
derivatives
statistic
p_value
reject_05
elapsed_sec
status
error_message
checkpoint_path
r_version
copula_version
nvmix_version
parallel_method
worker_count
```

Keep raw scalar results and summaries separate. Do not save simulated
pseudo-observation matrices in the durable result files unless a concrete debug
failure requires a separately labelled temporary diagnostic artifact.

Summarize each scenario using:

- requested, completed, and failed repetitions;
- rejection frequency at 0.05;
- mean and median statistic;
- median p-value and p-value quartiles;
- median per-unit runtime and total runtime;
- error count.

Include this warning in the summary output or accompanying README:

> With only 12 repetitions per scenario, rejection frequencies are smoke
> diagnostics and do not provide sufficiently precise size or power estimates.

## 10. Execute in four gated stages

### Stage A: environment validation

Generate a tiny grouped-t sample with `sample_n = 20`, `rho = 0.7`,
`groupings = c(1,2)`, and `df = c(2,8)`. Check matrix dimensions, finiteness,
and range. Run CFG with `N_mult = 19` and `cfg_m = 10`.

Stop and diagnose the environment if simulation or CFG fails.

### Stage B: single-unit durability validation

Run one null unit and one alternative unit with:

```text
sample_n = 100
N_mult = 19
cfg_m = 10
```

Verify that statistic and p-value extraction works, both checkpoints are
readable, rerunning skips them, and the merge does not duplicate them. Test an
isolated failure path if it can be done without corrupting valid work.

### Stage C: runtime and resource benchmark

Run one null unit and one alternative unit using the actual smoke settings:

```text
sample_n = 500
N_mult = 99
cfg_m = 50
```

Measure elapsed time and observe memory use. Use this evidence to select the
parallel method and worker count and estimate:

- total serial CPU time for 24 units;
- plausible parallel wall time;
- peak aggregate memory;
- the main uncertainty in the estimate.

If the smoke is plausibly longer than two minutes, report the estimate and ask
the user whether Codex should remain online while it runs or the user will run
it offline. Do not launch the full smoke before this runtime gate.

### Stage D: approved smoke

Run the 24-unit smoke only after the runtime gate and any required user
approval. Monitor it until all units complete, fail with recorded checkpoints,
or reach a clear handoff point. Merge and validate outputs only after checkpoint
coverage is reconciled.

Stop after producing the smoke summary. Do not automatically escalate.

## 11. Validate before reporting completion

Confirm all of the following:

- every requested unit has exactly one validated terminal checkpoint;
- completed, failed, and skipped counts reconcile with the unit manifest;
- seeds are unique by unit and stable across resume;
- raw results contain no duplicate unit IDs;
- all successful p-values lie in `[0,1]` and statistics are finite;
- null and alternative scenarios are both represented;
- progress and output paths were visible in the terminal;
- raw results and summaries are separate;
- actual package versions, worker count, parallel method, and runtime are saved;
- no Oracle, Chapter 3, or unrelated Chapter 4 artifacts were overwritten;
- no pilot or production run was started.

A low alternative rejection frequency does not make the implementation a
technical failure. Separate pipeline validity from the scientific signal.

## 12. Report back and stop

Report:

1. confirmed repository, script, output, and checkpoint paths;
2. commands used for environment setup and execution;
3. R, `copula`, and `nvmix` versions;
4. smoke configuration;
5. selected parallel method and worker count, with the resource rationale;
6. serial and parallel runtime estimates and actual wall time;
7. checkpoint coverage and resume verification;
8. null and alternative summaries with the low-precision warning;
9. all errors and warnings;
10. files created or modified;
11. confirmation that production was not run.

End with exactly one recommendation:

- `STOP`: environment, implementation, or numerical execution is not reliable;
- `REVISE`: the pipeline works but the design or implementation needs a narrow
  correction;
- `PROPOSE PILOT`: the smoke is technically sound and shows enough preliminary
  separation to justify proposing a more precise pilot.

Even after `PROPOSE PILOT`, do not run the pilot. Wait for explicit user
approval.
