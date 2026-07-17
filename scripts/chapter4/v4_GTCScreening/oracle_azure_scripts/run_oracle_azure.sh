#!/usr/bin/env bash
# Azure entry point. O1 and O2-KL are independent checkpointed stages; the
# merger is read-only and produces the contract's final full-output folder.
set -uo pipefail

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$SCRIPT_DIR"
while [[ "$ROOT" != "/" && ! -f "$ROOT/THESIS_STATE.md" ]]; do
  ROOT="$(dirname "$ROOT")"
done
if [[ ! -f "$ROOT/THESIS_STATE.md" ]]; then
  echo "Cannot locate project root containing THESIS_STATE.md" >&2
  exit 1
fi
cd "$ROOT"
CORES="${GTC_ORACLE_CORES:-12}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

mkdir -p scripts/chapter4/v4_GTCScreening/results/logs
GTC_ORACLE_O1_CORES="$CORES" Rscript scripts/chapter4/v4_GTCScreening/run_oracle_o1_parallel.R o1 \
  2>&1 | tee -a scripts/chapter4/v4_GTCScreening/results/logs/oracle_azure_o1_terminal.log
O1_STATUS=${PIPESTATUS[0]}
GTC_ORACLE_CORES="$CORES" Rscript scripts/chapter4/v4_GTCScreening/run_oracle_o2kl_azure.R full \
  2>&1 | tee -a scripts/chapter4/v4_GTCScreening/results/logs/oracle_azure_o2kl_terminal.log
O2_STATUS=${PIPESTATUS[0]}
Rscript scripts/chapter4/v4_GTCScreening/merge_oracle_full_azure.R
MERGE_STATUS=$?

printf 'Pipeline stages finished: O1=%d O2=%d merge/report=%d. Inspect oracle_stage_status.csv and oracle_run_states.csv before scientific use.\n' \
  "$O1_STATUS" "$O2_STATUS" "$MERGE_STATUS"
if (( O1_STATUS != 0 || O2_STATUS != 0 || MERGE_STATUS != 0 )); then
  exit 1
fi
exit 0
