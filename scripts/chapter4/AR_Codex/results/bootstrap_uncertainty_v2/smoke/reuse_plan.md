# Method 3 uncertainty v2 reuse plan

Generated: 2026-06-13 16:27:06 CEST

Positive equicorrelation artifacts are treated as baseline-only comparisons unless all v2 fields are present.
The v1 production artifacts generally lack deterministic n = 500 / n = 200 subsample indices and the C01/C02 combined variants, so they should not be silently merged into v2 Layer 1 summaries.

- Audited raw positive-baseline files: 120
- Direct reuse candidates: 0
- Baseline-only files with missing v2 fields: 120

Default v2 production compute should run the missing negative and mixed-sign Sigma scenarios. Recompute positive baselines only when explicitly requested through `AR_CODEX_UNC_V2_SIGMAS`.
