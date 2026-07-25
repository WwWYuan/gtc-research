# Local-markdown tracker conventions

This repo has no issue tracker (no GitHub remote configured, no Linear/Jira). The `wayfinder`
skill's default fallback applies: plain markdown files under `wayfinder/<map-slug>/` stand in
for issues. This file is the "tracker doc" wayfinder sessions should consult for how map/ticket
operations are expressed here.

## Layout

- `wayfinder/<map-slug>/map.md` — the map (one per effort). Frontmatter: `label: wayfinder:map`,
  `status: open|closed`.
- `wayfinder/<map-slug>/tickets/<NNN>-<slug>.md` — child tickets, one file per ticket, 3-digit
  id unique within the map.

## Ticket frontmatter

```yaml
---
id: <NNN>
title: <short title — this is the ticket's "name", used everywhere it's referenced>
label: wayfinder:research|prototype|grilling|task
status: open|closed
assignee: none|<claimant>   # "none" = unclaimed
blocked_by: [<NNN>, ...]    # ids of tickets that must be closed first; [] = unblocked
---

## Question

<the decision this ticket resolves>

## Resolution

<filled in on close: the answer, plus links to any files it touched>
```

## Operations

- **Frontier query** = open tickets where `assignee: none` and every id in `blocked_by` has
  `status: closed` on its own file.
- **Claim** = edit the ticket's `assignee` field to the claiming session/dev, before starting
  any work on it.
- **Blocking** = the `blocked_by` list on the blocked ticket. There is no separate edge file.
- **Resolve** = append the `## Resolution` section, set `status: closed`, then add one line to
  the map's `## Decisions so far` linking the ticket file (`[title](tickets/NNN-slug.md)`).
- **New tickets discovered mid-resolution** = create the file (next unused `NNN`), then wire
  `blocked_by` in a second pass once all new ids exist.
- **Fog graduation** = when a ticket's resolution makes a `## Not yet specified` item sharp
  enough to ticket, create the new ticket and delete that item from the map's fog section.
