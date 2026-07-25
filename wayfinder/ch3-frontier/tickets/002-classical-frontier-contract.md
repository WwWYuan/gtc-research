---
id: 002
title: Design and contract the coarse classical Gate-2 frontier (BIC + exchTest) riding on Experiment 4's shared loop
label: wayfinder:grilling
status: open
assignee: none
blocked_by: [001]
---

## Question

Chapter 3's conclusion needs a *frontier* — not just point evidence — for how traditional Gate-2
tools (BIC nested-model comparison, `exchTest` exchangeability) perform across a
`(nu1, nu2, rho, N)` grid, aligned to `experiment4_frontier_contract.md`'s coordinates so it can
later be overlaid against the new-method (C02 / Experiment 7) frontier. The author wants this
layer kept simple/coarse (lower priority than the detailed new-method frontier), at R=200-300
replicates, riding on Experiment 4's already-planned shared simulation loop ("compute all cheap
quantities while U is in memory, then discard U") rather than a separate runner and a separate
69,000-dataset generation pass.

Resolve, and write the result as a new contract — either a `## Classical diagnostics layer`
section added to `experiment4_frontier_contract.md`, or a standalone
`scripts/chapter3/ch3_frontier_contract.md` that references it by section number (pick whichever
avoids duplicating the shared-loop machinery description; don't restate it twice):

1. Which subset of Experiment 4's 23 `(nu1,nu2)` pairs x 3 `rho` x 2 `N` cells gets the classical
   diagnostics computed — all of them at reduced R, or a smaller coordinate subset at full
   R=200-300? Apply Ticket 001's partition decision
   ([Does group partition affect aggregate Gate-2 discriminability?](001-partition-factor-validity.md))
   to whatever grid axes result.
2. Confirm the decision rule reused from `ch3_discrimination_contract.md`'s Gate-1/Gate-2/Gate-3
   (same statistics, same BH-across-15-pairs protocol) carries over with no drift from the
   already-registered protocol — or document any deliberate deviation and why.
3. Which classical diagnostics are in (BIC nested comparison; `exchTest` at what `N_mult`) and
   which stay excluded (e.g. `exchEVTest` is likely still too expensive for this many cells —
   confirm with a real per-pair timing number on this grid's `N`, don't assume the
   `ch3_discrimination_contract.md` numbers transfer unchanged).
4. A real compute/timing estimate (CPU-hours serial, plausible parallel wall-time on this
   project's usual worker count, main source of uncertainty) — required before any
   recommendation per `AGENTS.md`'s "Experiment Recommendations" rule, not optional.
5. What "the frontier" is reported as: a boundary curve/table (e.g. minimum detectable nu-gap as
   a function of rho and N, using a power threshold like the >=0.90 convention already used in
   `experiment4_frontier_contract.md` Section 7), a full power heatmap, or both — define the
   exact deliverable csv/table schema, mirroring `exp4_frontier.csv`'s style so the two frontiers
   can be joined later.
6. Pre-derived effect predictions and a kill criterion, matching this project's standing
   convention (see `ch3_discrimination_contract.md`'s "Pre-derived effect predictions" and "Kill
   criterion" sections) — written before any number exists, both directions pre-committed.

## Resolution

