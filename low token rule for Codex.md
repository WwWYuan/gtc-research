# Low Token Rules for Codex

This document defines a low-token operating style for long-running Codex tasks, especially experiments with many output files, logs, queues, and validation artifacts.

The goal is to prevent Codex from wasting tokens by repeatedly polling directories, reading large files, printing long logs, or giving frequent verbose progress updates.

---

## 1. Core Principle

Codex should operate in **gate-based mode**, not **constant-monitoring mode**.


Good pattern:

```text
At major gates only:
- start command
- command finished
- validation passed or failed
- next required action
```

For long-running jobs, Codex should let the command run and inspect results only after the command finishes, or when explicitly asked.

###  Practical Rule of Thumb

Before Codex reads or prints anything, ask:

```text
Will this output help decide the next gate?
```

If no, Codex should not read it and should not print it.

The best low-token Codex workflow is:

```text
run command -> write log -> check compact status -> update task.md -> short chat summary
```


---
## 3. How to Make the Chat Update Policy Actually Happen

The chat update policy only works if it is included as an explicit instruction in the Codex prompt.

Use this block at the top of any long-running Codex task:

```text
 Token-Budget Rule for Codex:

Use gate-only updates.

You may only send a chat update when one of these events happens:
1. a command starts
2. a command finishes
3. validation passes
4. validation fails
5. a decision or action is required from me

Do not send chat updates for routine internal actions:
- checking directories
- reading files
- scanning outputs
- polling logs
- saying you are still working
- printing file lists
- printing full logs
- printing full tables or CSV previews

For long-running commands:
- redirect stdout/stderr to logs
- do not continuously monitor logs
- inspect logs only after the command exits, or when explicitly asked
- use tail -50 or grep error patterns only
- If a command is still running, do not keep checking every few seconds. Wait for completion or inspect only when I ask.

Detailed progress must be written to task.md or a compact status file, not pasted into chat.

If no gate has been reached, remain silent.
```






## 7. Prefer Status Scripts Over Manual File Reading

For repeated checks, create a compact status script.

Example target:

```text
scripts/chapter4/AR_Codex/scripts/check_uncertainty_v2_status.sh
```

The script should output only short gate-level status:

```text
C1 production: FOUND
C1 validation_checks.csv: FOUND
C1 validation failures: 0

BIC fixed_sigma_tier_a: jobs FOUND, shards FOUND, merge FOUND
BIC fixed_sigma_tier_b: jobs FOUND, shards FOUND, merge MISSING

NU fixed_sigma_tier_a: jobs FOUND, MAE summary FOUND
NU fixed_sigma_tier_b: jobs FOUND, MAE summary MISSING

Suggested next step:
Complete BIC merge for fixed_sigma_tier_b before Workstream D.
```

Codex should read this short status output instead of scanning many result files.


---

## 9. What to Put in task.md Instead of Chat

Detailed status should go into:

```text
scripts/chapter4/AR_Codex/task.md
```

Codex should record:

```text
- current git branch
- dirty file summary
- command class run, such as smoke, Layer 1, BIC shard, merge, report
- exact command or summarized command pattern
- output paths created or reused
- validation passed or failed
- failed or incomplete jobs
- permission status for the next workstream
- unresolved risks
```

The chat should contain only a short summary.

---
## 10. 4 modes: Interactive, pipeline, audit-only, overnight
### Option A: Minimal Low-Token Mode (Interactive)

Use this when you still want Codex to run tasks interactively.

Prompt:

```text
Use minimal low-token mode.

Do not repeatedly poll directories or logs.
Redirect long command output to logs.
Only report:
1. command started
2. command finished
3. pass/fail status
4. next action

Use tail -50 or grep error only when inspecting logs.
Do not paste full logs or long file listings.
```

Best for:
- smoke tests
- short validation checks
- simple queue creation
- report compilation

---

###  Option B: Gate-Based Pipeline Mode

Use this when running C-stage compute.

Prompt:

```text
Use gate-based pipeline mode.

Run only one gate at a time.
After each gate, perform a bounded validation check.
Do not continue to the next gate unless validation passes or the failure is explicitly recorded.

Gates:
1. C1 Layer 1 validation
2. C2 BIC queue creation
3. C2 BIC shard completion
4. C2 BIC merge
5. C3 nu queue creation
6. C3 nu shard completion
7. C3 nu merge
8. D readiness check

All long command output must go to logs/uncertainty_v2/.
Chat output must be short.
Detailed status must be written to task.md.
```

Best for:
- production runs
- BIC queues
- nu queues
- multi-stage experiments

---

### Option C: Audit-Only Mode

Use this when outputs already exist and you only need to know current status.

Prompt:

```text
Use audit-only low-token mode.

Do not run new compute.
Do not modify experiment code.
Do not delete, overwrite, or regenerate outputs.
Only inspect bounded file lists and status files.
Use find -maxdepth with head -50.
Use grep for jobs, merge, summary, status, failed, incomplete, MAE, and validation files.
Summarize:
- current C stage
- completed outputs
- missing outputs
- failed or incomplete jobs
- whether Workstream D is allowed
```

Best for:
- determining whether you are at C1, C2, or C3
- checking whether BIC/nu merge completed
- deciding whether D can start

---

### Option D: Background Log Mode

Use this when a command may take a long time and you do not need Codex to watch it.

Example:

```sh
nohup env AR_CODEX_EXPERIMENT=fixed_sigma_tier_a \
AR_CODEX_SHARD_ID=1 \
AR_CODEX_SHARD_COUNT=4 \
Rscript scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R \
> scripts/chapter4/AR_Codex/logs/uncertainty_v2/bic_fixed_sigma_tier_a_shard1.log 2>&1 &
```

Check process:

```sh
ps aux | grep 22_bic_run_queue.R | grep -v grep
```

Check log:

```sh
tail -50 scripts/chapter4/AR_Codex/logs/uncertainty_v2/bic_fixed_sigma_tier_a_shard1.log
```

Best for:
- long BIC shards
- long nu shards
- overnight runs
- avoiding chat-context spam

Caution:
- Make sure you know which shard IDs are running.
- Do not start duplicate shards accidentally.
- Keep logs named clearly by experiment and shard ID.

---

## 11. Recommended Default for This Project

For Method 3 Uncertainty v2, use this default:

```text
Default Codex policy:
- Use audit-only mode when checking current state.
- Use gate-based pipeline mode when running C-stage tasks.
- Use background log mode for long BIC/nu shards.
- Never use constant-monitoring mode.
- Never paste full logs, full CSVs, full directory trees, or large tables into chat.
- Always write detailed gate records to task.md.
```

---

## 15. Copy-Paste Prompt for Future Codex Runs

Use this prompt at the top of future Codex tasks:

```text
Low-token operating rules:

Use gate-based execution, not constant monitoring.
Do not repeatedly poll directories, CSVs, RDS files, or logs.
Do not print full logs, full tables, large file listings, or large previews.
Redirect long-running command output to logs/uncertainty_v2/*.log.
Inspect logs only with tail -50 or grep error patterns.
List files only with find -maxdepth and head -50.
Chat updates should be short and only at major gates.
Detailed status belongs in task.md, not in chat.
If a command is still running, do not keep checking every few seconds.
Do not continue to the next workstream unless the gate validation passes or failures are explicitly recorded.
```



