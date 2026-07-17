# Compute Benchmarks

Project-local runtime evidence for planning long simulations and numerical jobs in
`Grouped_t_copula`.

## Activation policy

This file is **manually activated**. It is not a mandatory startup document and
does not add automatic instructions to `AGENTS.md`, Claude Code, or other tools.

Ask an agent to use it explicitly, for example:

- `读取 COMPUTE_BENCHMARKS.md 后估算运行时间。`
- `按本机 compute benchmark 评估这个 runner。`

The benchmark is project-wise, not global. Apply it only when the machine,
software, and workload are sufficiently similar to the recorded run.

## Reference machine snapshot

Observed on 2026-07-17:

| Item | Value |
| --- | --- |
| Operating environment | macOS, AC power |
| Physical memory | 8 GiB |
| Physical / logical CPUs | 8 / 8 |
| R | 4.5.2 |
| `nvmix` | 0.1.2 |
| Thermal state during reference run | no recorded thermal or performance warning |

During an early reference-run snapshot, four R workers used about 388% CPU on
the logical-core scale and approximately 0.8--1.3 GiB combined RSS. System
memory was compressed by about 3.7 GiB, but there was no page throttling or
active swap delta in that snapshot. These memory figures are diagnostic
snapshots, not fixed requirements.

## Benchmark B001: oracle family-03 numerical QC refinement

### Provenance

- Date: 2026-07-17
- Runner: `scripts/chapter4/v4_GTCScreening/refine_qc_58_rho03.R`
- Output: `scripts/chapter4/v4_GTCScreening/results/oracle_qc_refine_58_rho03/production/`
- Target: `(nu1, nu2) = (5, 8)`, `rho = 0.3`
- Comparisons: `O1_fixed`, `O2_tau`
- `L_KL = 50000`
- Six deterministic density seeds
- Four forked R workers via `parallel::mclapply()`
- Density method: Sobol, `dnvmix.doAdapt = TRUE`
- Density tolerances: `0.0005`, `0.00025`
- Profile: 21 points per seed and comparison/tolerance layer

### Measured wall time

| Comparison | Tolerance | GTC precompute | Complete layer |
| --- | ---: | ---: | ---: |
| `O1_fixed` | 0.0005 | 480.46 s | 497.13 s |
| `O1_fixed` | 0.00025 | 940.73 s | 957.53 s |
| `O2_tau` | 0.0005 | 498.22 s | 518.24 s |
| `O2_tau` | 0.00025 | 1008.74 s | 1026.16 s |
| **Total** | | **2928.15 s** | **2999.06 s (49 min 59 s)** |

The four stored `total_recorded_runtime_sec` values sum to about 2.64 worker
hours. This is the sum of recorded task elapsed times, not a hardware-level CPU
time measurement.

### Runtime interpretation

- GTC log-density precomputation consumed about 97.6% of wall time. Optimizing,
  profiling, final density ratios, neighbour evaluation, and summaries were
  comparatively cheap.
- The `0.00025` layers took about 1.9--2.0 times as long as the corresponding
  `0.0005` layers.
- Four workers performed better than a naive extrapolation from the interrupted
  six-worker attempt. Fewer simultaneous adaptive density evaluations reduced
  resource contention, so worker count should not be assumed to scale linearly.
- All four numerical QC rows passed the strict aggregate noise/gap threshold;
  this scientific result is separate from the runtime benchmark.

### Planning calibration

For the same machine and materially identical settings, use:

- expected wall time: **50--65 minutes**;
- first durable timing gate: completion of one comparison at tolerance
  `0.0005`, normally about **8--10 minutes**;
- primary uncertainty: adaptive GTC density cost, especially after changing
  tolerance, dimension, `L_KL`, degrees of freedom, scale structure, or package
  version.

Do not reuse the 50--65 minute estimate unchanged when any major workload
dimension differs. State the changed dimensions, estimate serial work and
parallel wall time separately, and use the first durable unit as a manual
recalibration gate before recommending a full production run.

## Adding future benchmarks

Append a new dated benchmark rather than replacing B001. Record at least:

1. runner and output provenance;
2. machine, R, and relevant package versions;
3. workload dimensions and worker count;
4. stage-level and total wall times;
5. peak or snapshot memory/CPU evidence when available;
6. the range in which the benchmark is safe to reuse;
7. the largest uncertainty in extrapolating it.

Keep measured observations separate from estimates. Do not treat smoke timings
as production evidence unless their scaling relationship has been validated.
