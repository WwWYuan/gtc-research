---
label: wayfinder:map
status: open
created: 2026-07-23
---

# Chapter 3 discriminability frontier + Experiment 4/7 alignment

## Destination

Ready-to-run, pre-registered specs — coordinates aligned to `experiment4_frontier_contract.md`'s
`(nu1, nu2, rho, N)` grid — for:

(a) a coarse frontier of **traditional Gate-2 tools** (BIC nested-model comparison, corrected
`exchTest`) riding on Experiment 4's shared simulation loop, resolving the open
group-partition-factor question first; and

(b) a decision on whether that same shared loop should also evaluate every Experiment 7
candidate statistic, so the eventually-frozen method's detailed frontier comes from the same
production pass instead of a second 69,000-dataset run.

Plus a placeholder revision of the Chapter 3 §3.4 conclusion stating both required thesis claims
(existing traditional tools discriminate t from grouped-t poorly at the tested points; here is
their coarse discriminability boundary) with production numbers marked TBD.

This map stops at the production manual gate. No frontier grid (classical or new-method) is
executed inside this map — that stays behind this project's existing gate culture (see Notes).

## Notes

- **Domain:** master's thesis on grouped-t copulas (TU Delft), Chapter 3 §3.4 (finite-sample
  Gaussian/t/grouped-t discrimination) and Chapter 4 / `v4_GTCScreening` (screening-statistic
  design). Thesis manuscript source: `/Users/wei/Documents/Projects/Grouped_t_copula_writing`
  (separate repo — confirmed via `main.pdf`'s path; do not mix its git operations with this
  repo's, matching the same rule `AGENTS.md` states for `ReportWorking_VScode/overleaf_.../`).
- **Execution override (plan-don't-do):** resolving a ticket in this map includes writing/editing
  the actual contract section or draft prose it produces, not just recording a decision. The
  destination is locked specs + placeholder text, not abstract decisions alone.
- **No production compute in this map.** Any timing/cost numbers a ticket needs should come from
  small smoke-level checks (a handful of datasets), consistent with how `ch3_discrimination_contract.md`'s
  own S0 stage worked. Actual production runs (S1/S2-style stages) stay a separate, later manual
  gate, and per `AGENTS.md`'s "Experiment Recommendations" rule, any experiment recommendation
  must state estimated compute cost (workload, serial CPU time, plausible parallel wall time,
  main uncertainty) before the recommendation.
- **Skills to consult:** `thesis-report-review` skill for any edit to `ch3_tail_diagnostics_report.tex`
  or thesis prose (additive-only annotations, todonotes for gaps, fenced draft blocks for missing
  content); `academic-empirical-loop` skill if a ticket needs to reason about experiment gates or
  kill-criteria in the same style as the existing contracts.
- **Read before resolving any ticket:** `scripts/chapter3/ch3_discrimination_contract.md`
  (committed, Gate-1/2/3 decision rule — the shared protocol), `scripts/chapter4/v4_GTCScreening/experiment4_frontier_contract.md`
  (not yet run — shared-loop architecture, 23×3×2 core grid), `scripts/chapter4/v4_GTCScreening/experiment7_final_statistic_contract.md`
  (candidate-statistic shootout, smoke passed), `scripts/chapte-3-4-chapter-4-4-magical-metcalfe.md`
  (prior session's handoff reasoning — especially the "最终论证链" three-part argument),
  `THESIS_STATE.md` Experiment Log's 2026-07-22 row.
- **Priority asymmetry (author's explicit call):** the classical-method frontier should stay
  simple/coarse (R=200-300); the new-method (Experiment 4/7) frontier is the higher-priority,
  more detailed half of the eventual comparison.
- Tickets 002 and 003 both touch `experiment4_frontier_contract.md`. If both are open at once,
  whichever resolves second should re-read the file fresh before editing, not assume the version
  it started from.

## Decisions so far

(none yet — this map was just charted; see the frontier tickets below)

## Not yet specified

- How the classical-vs-new-method frontiers get visually/statistically overlaid into the
  "comparative advantage" figure(s) for later chapters — not sharp until both frontiers have
  real (post-production) numbers.
- Whether/when to re-run Experiment 4 with the Experiment-7-frozen statistic, if Ticket 003
  resolves "wait for freeze" instead of "compute all candidates now."
- Exact production scheduling (S1/S2-style pilot and production gates) for the new classical
  frontier layer — only sizes up once Ticket 002's cost estimate exists.
- Whether the already-committed `ch3_discrimination_contract.md` needs any amendment in light
  of Ticket 001's partition finding, beyond what Ticket 001 itself decides to touch.

## Out of scope

- Running any frontier grid (classical or Experiment 4/7) for real — compute spend stays behind
  the project's existing manual production gate; this map produces specs and cost estimates only.
- Redesigning Experiment 7's own candidate list, calibration protocol, or adjudication rule —
  already contracted and mid-flight (smoke passed, pilot pending its own gate). Ticket 003 only
  asks whether Experiment 4's loop should *also* evaluate those already-defined candidates.
