---
id: 004
title: Draft the Chapter 3 section 3.4 conclusion placeholder stating both required claims, numbers TBD
label: wayfinder:task
status: open
assignee: none
blocked_by: [002]
---

## Question

Write a placeholder revision of `scripts/chapter3/ch3_tail_diagnostics_report.tex`'s section
3.4.8 Conclusion (and confirm whether the thesis manuscript in the sibling
`Grouped_t_copula_writing` repo also needs the same prose, or takes it later via a separate
sync step) that states both claims the thesis argument chain needs:

1. Point evidence that existing traditional Gate-2 tools (BIC, corrected CvM/`exchTest`,
   `exchEVTest`) discriminate ordinary-t from grouped-t poorly at the tested scenarios —
   already available from `ch3_discrimination_contract.md`'s S0 smoke (real numbers), and, once
   it clears its own manual gate, its S1 pilot.
2. The coarse discriminability frontier from Ticket 002's new classical-diagnostics layer
   ([Design and contract the coarse classical Gate-2 frontier](002-classical-frontier-contract.md))
   — numbers marked as an explicit TBD/placeholder (e.g. a LaTeX `\todo{}` or a fenced draft
   block per the `thesis-report-review` skill's convention) until that production run clears its
   own manual gate.
3. A forward pointer to Chapter 4's purpose-built statistic (Experiment 7 / the eventual frozen
   statistic) as the answer to the weakness shown in (1) and the frontier shown in (2) —
   matching the "comparative advantage, later chapter" framing the author wants, not a premature
   claim of the new method's own numbers.

Use the `thesis-report-review` skill's annotation conventions (additive-only, todonotes for
structural gaps, fenced draft blocks for missing content) so this stays clearly a draft, not
finished prose asserting numbers that don't exist yet. Confirm with the author which file(s)
this placeholder belongs in before touching the thesis manuscript repo itself — it is a separate
git repo; do not mix its git operations with this one, per `AGENTS.md`.

## Resolution

