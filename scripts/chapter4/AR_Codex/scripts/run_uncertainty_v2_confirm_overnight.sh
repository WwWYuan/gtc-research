#!/usr/bin/env bash
set -euo pipefail

cd /Users/wei/Documents/Projects/Grouped_t_copula

EXP=uncertainty_v2_confirm
STRATEGY=warm_joint_default
LOGDIR=scripts/chapter4/AR_Codex/logs/uncertainty_v2_confirm_overnight
mkdir -p "$LOGDIR"

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOGDIR/status.log"; }

bic_selected_path() {
  echo "scripts/chapter4/AR_Codex/results/bic_queue/$EXP/bic_selected_${STRATEGY}.csv"
}

layer1_bic_path() {
  echo "scripts/chapter4/AR_Codex/results/layer1/$EXP/layer1_replicates_with_bic.csv"
}

nu_jobs_path() {
  echo "scripts/chapter4/AR_Codex/results/nu_queue/$EXP/nu_jobs.csv"
}

nu_results_path() {
  echo "scripts/chapter4/AR_Codex/results/nu_queue/$EXP/nu_mae_results_${STRATEGY}.csv"
}

row_count() {
  f="$1"
  if [ ! -f "$f" ]; then
    echo 0
    return
  fi
  lines="$(wc -l < "$f")"
  if [ "$lines" -le 0 ]; then
    echo 0
  else
    echo $((lines - 1))
  fi
}

bic_merge_ready() {
  [ "$(row_count "$(bic_selected_path)")" -eq 600 ] &&
    [ "$(row_count "$(layer1_bic_path)")" -eq 600 ]
}

wait_for_bic_workers() {
  while pgrep -f "22_bic_run_queue.R" >/dev/null; do
    log "Waiting for existing BIC worker to finish."
    sleep 300
  done
}

expected_lines() {
  case "$1" in
    1|2|3) echo 632 ;;
    4) echo 631 ;;
  esac
}

actual_lines() {
  f="scripts/chapter4/AR_Codex/results/bic_queue/$EXP/shards/${EXP}_${STRATEGY}_shard$(printf "%03d" "$1")_of004.csv"
  [ -f "$f" ] && wc -l < "$f" || echo 0
}

run_bic_shard_if_needed() {
  i="$1"
  exp_lines="$(expected_lines "$i")"
  got_lines="$(actual_lines "$i")"

  if [ "$got_lines" -ge "$exp_lines" ]; then
    log "BIC shard $i complete: $got_lines/$exp_lines lines."
    return
  fi

  log "Running BIC shard $i: $got_lines/$exp_lines lines."
  env AR_CODEX_EXPERIMENT="$EXP" \
      AR_CODEX_SHARD_ID="$i" \
      AR_CODEX_SHARD_COUNT=4 \
      AR_CODEX_BIC_TIMEOUT_SEC=0 \
      Rscript scripts/chapter4/AR_Codex/scripts/22_bic_run_queue.R \
      > "$LOGDIR/bic_shard_${i}.log" 2>&1
}

validate_bic_shards() {
  ok=1
  for i in 1 2 3 4; do
    exp_lines="$(expected_lines "$i")"
    got_lines="$(actual_lines "$i")"
    log "BIC shard $i lines: $got_lines/$exp_lines"
    [ "$got_lines" -ge "$exp_lines" ] || ok=0
  done
  [ "$ok" -eq 1 ]
}

wait_for_bic_workers

for pass in 1 2 3; do
  log "BIC completion pass $pass."
  for i in 1 2 3 4; do
    run_bic_shard_if_needed "$i"
  done
  if validate_bic_shards; then
    break
  fi
  if [ "$pass" -eq 3 ]; then
    log "BIC shard validation failed after 3 passes. Stop before merge."
    exit 1
  fi
done

if bic_merge_ready; then
  log "BIC merge outputs already complete; skipping BIC merge rerun."
else
  log "Running BIC merge."
  set +e
  env AR_CODEX_EXPERIMENT="$EXP" \
    Rscript scripts/chapter4/AR_Codex/scripts/23_bic_merge_queue.R \
    > "$LOGDIR/bic_merge.log" 2>&1
  merge_status=$?
  set -e
  if bic_merge_ready; then
    log "BIC merge outputs complete."
  else
    log "BIC merge failed before required outputs. Exit status: $merge_status."
    tail -50 "$LOGDIR/bic_merge.log" >> "$LOGDIR/status.log" || true
    exit 1
  fi
fi

if [ "$(row_count "$(nu_jobs_path)")" -gt 0 ]; then
  log "Nu queue already exists: $(row_count "$(nu_jobs_path)") jobs."
else
  log "Creating nu queue."
  env AR_CODEX_EXPERIMENT="$EXP" \
    Rscript scripts/chapter4/AR_Codex/scripts/30_nu_make_queue.R \
    > "$LOGDIR/nu_make_queue.log" 2>&1
fi

for i in 1 2 3 4; do
  log "Running nu shard $i."
  env AR_CODEX_EXPERIMENT="$EXP" \
      AR_CODEX_SHARD_ID="$i" \
      AR_CODEX_SHARD_COUNT=4 \
      AR_CODEX_BIC_TIMEOUT_SEC=0 \
      Rscript scripts/chapter4/AR_Codex/scripts/31_nu_run_queue.R \
      > "$LOGDIR/nu_shard_${i}.log" 2>&1
done

if [ "$(row_count "$(nu_results_path)")" -gt 0 ]; then
  log "Nu merge output already exists: $(row_count "$(nu_results_path)") rows."
else
  log "Running nu merge."
  env AR_CODEX_EXPERIMENT="$EXP" \
    Rscript scripts/chapter4/AR_Codex/scripts/32_nu_merge_queue.R \
    > "$LOGDIR/nu_merge.log" 2>&1
fi

test -f "$(nu_results_path)"
log "Pipeline complete through nu merge."
