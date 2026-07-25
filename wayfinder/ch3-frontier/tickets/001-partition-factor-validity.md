---
id: 001
title: Does group partition affect aggregate Gate-2 discriminability, or only pairwise nu-gap composition?
label: wayfinder:grilling
status: open
assignee: none
blocked_by: []
---

## Question

`ch3_discrimination_contract.md`'s A0 grid sweeps 3 partitions per GTC nu-pair
(`balanced_3v3 = (1,1,1,2,2,2)`, `one_vs_five = (1,2,2,2,2,2)`, `two_vs_four = (1,1,2,2,2,2)`),
while `experiment4_frontier_contract.md` fixes partition to `balanced_3v3` throughout its entire
69,000-dataset core grid. Neither contract argues for why partition should or shouldn't matter —
it's an inherited pilot choice in one case and an unexamined fixed default in the other.

The author's hypothesis (raised when charting this map): for an aggregate Gate-2 statistic that
pools all 15 pairwise tests into one dataset-level decision, what should matter is the *pairwise
composition* — how many of the 15 pairs are within-low-nu, within-high-nu, or between-group, and
each pair's own `(nu_i, nu_j)` gap — not the combinatorial partition label itself. A partition
that yields fewer between-group pairs could dilute an aggregate statistic even when the per-pair
signal is identical. The between-pair fraction differs sharply across the three pilot partitions:

| Partition | Within pairs | Between pairs | Between fraction |
| --- | --- | --- | --- |
| `balanced_3v3` (3+3) | 3 + 3 = 6 | 9 | 60% |
| `two_vs_four` (2+4) | 1 + 6 = 7 | 8 | 53% |
| `one_vs_five` (1+5) | 0 + 10 = 10 | 5 | 33% |

If this dilution mechanism is real, `one_vs_five` should show measurably lower aggregate power
than `balanced_3v3` at the same `(nu1,nu2,rho,N)` — a testable prediction against existing data.

Resolve:

1. Does the existing `data/ch3_pilot_results.rds` / A0 smoke output (partition-labelled) show
   any empirical difference in CvM/BIC decisions across the 3 partitions, holding
   `(nu-pair, scale, N)` fixed? Pull the breakdown if the cached data supports it — this is a
   direct check against the between-pair-fraction prediction above.
2. Is there a clean theoretical argument (via between-pair fraction, or otherwise) for what
   "partition" is actually a proxy for in an aggregate test, versus what varies independently?
3. Decide, for the new classical-frontier grid (Ticket 002 — [Design and contract the coarse
   classical Gate-2 frontier](002-classical-frontier-contract.md)): sweep partition explicitly
   as its own grid axis, fix it at one representative value (and which), or replace it with an
   explicit between-pair-fraction parameter?
4. Note whether this changes how the already-committed `ch3_discrimination_contract.md` (smoke
   already run) should be interpreted or amended before its own S1 pilot runs, or whether it's
   left as-is and only informs new work going forward.

## Resolution

