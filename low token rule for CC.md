# Low Token Rules for Claude Code

This is the Claude Code (CC) counterpart to [`low token rule for Codex.md`](low%20token%20rule%20for%20Codex.md).
Same goal, same core principle, different tools. Read the Codex doc first if you haven't — this
file only covers where CC's mechanics differ and how the two stay in sync.

## 1. Core Principle (unchanged from Codex)

Operate in **gate-based mode**, not **constant-monitoring mode**. Before reading or printing
anything, ask: *"Will this help decide the next gate?"* If no, don't.

```text
run command -> write log / durable record -> check compact status -> update the durable record -> short chat summary
```

## 2. Tool Mapping: Codex Pattern -> CC Equivalent

| Codex pattern | CC equivalent | Notes |
| --- | --- | --- |
| `nohup ... &` + `ps aux \| grep` | `Bash` with `run_in_background: true` | The harness tracks completion and notifies automatically — do not poll `ps` in a loop. |
| `tail -50 log.txt` after a run | `Bash` (`tail -50`) or `Monitor` for streaming | Use `Monitor` with an until-loop only when you must wait on an external process the harness can't track (e.g. a shard file appearing). Don't use it to babysit a `run_in_background` job — you get notified. |
| Manual "wait a bit then check again" | `ScheduleWakeup` (only inside `/loop` dynamic mode) or just let the background-task notification fire | Never chain short `sleep` calls to poll. If genuinely idle between gates, `ScheduleWakeup` at 1200s+ is the right idle tick, not 60s. |
| `task.md` as the only status ledger | `task.md` (or `THESIS_STATE.md` Experiment Log for chapter-level results) **plus** `TaskCreate`/`TaskUpdate` for this sitting's step list | These are not the same thing — see §4. |
| Copy-paste "low-token operating rules" block at prompt top | Same block works for CC; add "use `run_in_background` for anything over ~30s" | See §3. |

## 3. Chat Update Policy for CC

Use this block at the top of a long-running CC task (mirrors the Codex block):

```text
Token-Budget Rule for Claude Code:

Use gate-only updates. Only send a chat update when:
1. a command starts (only if it will run long / in background)
2. a command finishes
3. validation passes
4. validation fails
5. a decision or action is required from the user

Do not narrate routine internal actions: checking directories, reading files, scanning
outputs, listing files, or restating "still working." Do not paste full logs, full CSVs,
full directory trees, or large tables into chat — summarize or point to the file path instead.

For anything that runs more than ~30 seconds, use Bash with run_in_background instead of
foreground-waiting or sleep-polling. You will be notified when it finishes — do not check on
it proactively in the meantime.

Detailed progress goes into task.md (or the relevant experiment log), not into chat.
```

## 4. task.md vs TaskCreate/TaskUpdate — Not The Same Thing

This is the piece that actually needs explaining, because CC has a native task tool that Codex
doesn't, and it's tempting to treat it as a replacement for `task.md`. It isn't.

- **`TaskCreate`/`TaskUpdate`/`TaskList`** are CC-session-scoped scratch space. They help *this
  sitting* track its own step list (e.g. "read PDF", "update matrix", "write log doc") and show
  progress to the user live. This state does not persist across a new `Agent` call, is not visible
  to a Codex session working the same repo, and is not something a future session can `git log` or
  `grep` for.
- **`task.md`** (per-experiment, e.g. `scripts/chapter4/AR_Codex/task.md`) and **`THESIS_STATE.md`**
  (project-level Experiment Log / Claim-Evidence Matrix) are durable, harness-agnostic, and version
  controlled. Either Codex or Claude Code can pick up from them cold.

**Rule: use both, but for different things, and mirror across at the end of a sitting.**

1. Use `TaskCreate`/`TaskUpdate` freely during a sitting for your own step list — it's cheap and
   the user sees it.
2. Before ending a sitting (or before a stage gate in a multi-day experiment), mirror any
   completed gate or decision from the native task list into the durable file: one line each,
   same style as existing `task.md` / Experiment Log entries.
3. Never let a decision (method frozen, pilot blocked, gate passed) exist *only* in
   `TaskCreate` state. If it's not in a markdown file, the next session — Codex or Claude Code —
   won't know it happened.

This is also the answer to "how do the Codex doc and the CC doc stay in sync": they don't share
tool-internal state (that's not technically possible across two different CLIs), so they are
built to converge on the same *file-based* ledger instead. Both docs point at the same rule —
"durable state lives in versioned markdown, not in whatever the current tool happens to track" —
so a project can be worked by either agent in any order without losing continuity.

## 5. Four Modes, CC Version

### Minimal Low-Token Mode (Interactive)

```text
Use minimal low-token mode.
Do not repeatedly poll directories or logs.
For anything over ~30s, use run_in_background and wait for the completion notification.
Only report: command started (if backgrounded), command finished, pass/fail, next action.
Use tail -50 or grep for error patterns only, never full logs.
```

Best for: smoke tests, short validation checks, single-pilot runs, report compilation.

### Gate-Based Pipeline Mode

```text
Use gate-based pipeline mode.
Run one gate at a time. After each gate, run a bounded validation check.
Do not continue to the next gate unless validation passes or the failure is explicitly recorded
in task.md.
All long command output goes to a log file, not chat.
Mirror each gate's outcome into task.md before moving to the next gate.
```

Best for: multi-stage production runs (e.g. the `AR_Codex` BIC/nu queue sequence).

### Audit-Only Mode

```text
Use audit-only low-token mode.
Do not run new compute. Do not modify experiment code or outputs.
Only inspect bounded file lists (find -maxdepth, head -50) and status files.
Summarize: current stage, completed outputs, missing outputs, whether the next stage is unblocked.
```

Best for: "where did we leave off" checks at the start of a session.

### Background Job Mode

```text
Bash({ command: "Rscript scripts/.../22_bic_run_queue.R", run_in_background: true })
```

Then just wait — the harness notifies on completion. Check output with `Bash` (`tail -50` on the
redirected log) or the background task's own output once notified. Do not poll with `sleep` loops;
if you need to wait on something the harness itself can't track (e.g. an external service), use
`Monitor` with an until-loop, not repeated manual checks.

## 6. Recommended Default For This Project

```text
Default CC policy:
- Audit-only mode when picking up work cold (start of a sitting).
- Gate-based pipeline mode for multi-stage chapter-4 production runs.
- Background job mode (run_in_background) for anything over ~30s; never sleep-poll.
- Mirror every completed gate/decision into task.md or THESIS_STATE.md's Experiment Log
  before the sitting ends — this is the only thing that keeps Codex and Claude Code sessions
  in sync with each other.
- Never paste full logs, full CSVs, full directory trees, or large tables into chat.
```
