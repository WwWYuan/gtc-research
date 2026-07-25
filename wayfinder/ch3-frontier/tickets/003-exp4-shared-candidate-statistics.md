---
id: 003
title: Should Experiment 4's shared loop evaluate every Experiment 7 candidate statistic, so the frozen method's detailed frontier comes free?
label: wayfinder:grilling
status: open
assignee: none
blocked_by: []
---

## Question

`experiment4_frontier_contract.md` currently frontiers only the C02 / `T_chi2(q=.60)` baseline.
`experiment7_final_statistic_contract.md` is a separate shootout (baseline, `T_max`,
`CF_LINEAR_prod`, `CF_LR_prod`, `T_EC`, `T_lambda`) that will freeze ONE final statistic, but its
own pilot only covers a couple of `(nu1,nu2)` cells (`(2,8) balanced x rho in {.3,.7} x
N in {500,1000}`), not a frontier.

The two experiments already agree on a compatible q-grid and output schema — `v4_GTCScreening/task.md`'s
Experiment 7 section explicitly notes the q-grid and schema are kept compatible with
`exp4_qprofile_raw.csv` "so a future Exp-4 frontier production run can directly reuse the
statistic implementations." That anticipation was never turned into a decision. Given the
author's explicit priority — the new-method frontier is the detailed, higher-priority half of
the eventual classical-vs-new comparison — is it cheaper, and does it serve that priority better,
to compute ALL Experiment 7 candidate statistics inside Experiment 4's shared per-dataset loop
across the full grid, rather than running a second 69,000-dataset production pass once
Experiment 7 freezes its winner later?

Resolve:

1. Marginal cost of adding the Experiment 7 candidate statistics to Experiment 4's shared loop —
   is it actually near-zero given `U` is already in memory and every candidate is cheap per
   `experiment7_final_statistic_contract.md`'s own timing note (e.g. `T_EC` ~0.021s/pair), or
   does anything (e.g. the `CF_LINEAR_prod`/`CF_LR_prod` donor-template lookups) need data not
   otherwise generated in Experiment 4's loop?
2. If yes: update `experiment4_frontier_contract.md`'s Section 5/6 to add the Experiment 7
   candidate statistics to `exp4_qprofile_raw.csv` (or a sibling file), so the frozen winner's
   frontier is a query away once Experiment 7's own pilot/adjudication (separate, already-gated
   process) completes — with no redesign of Experiment 7's own shootout or adjudication rule.
3. If no (a real blocker is found): record why, and leave a fog note on the map for "re-run
   Experiment 4 with the frozen statistic" as a later, separate production decision.
4. Either way, this ticket does not reopen Experiment 7's own candidate list, calibration, or
   adjudication rule — those stay as already contracted and mid-flight.

## Resolution

