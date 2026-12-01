#!/usr/bin/env bash
# Send the planned turns of a run, starting at <start_turn>. With --continue, the start turn was
# interrupted by a usage limit and is resumed with prompts/continue_after_limit.md.
#   drive_run.sh <run_dir> [start_turn] [--continue]
# A turn that ends on the Claude usage limit is resumed after the reset plus LIMIT_RESUME_MARGIN_SECONDS
# (default 300), provided that time falls before QUEUE_STOP_EPOCH (unset: always wait) and the turn has
# had fewer than MAX_LIMIT_CONTINUATIONS (default 6) continuations in this call; otherwise the run
# is paused or stopped.
# Runs whose run_meta.json sets require_final_report (two-agent runs from 2026-10-06): when the last
# turn ends without results/final_report.md, the session is resumed with prompts/incomplete_stage.md,
# at most MAX_INCOMPLETE_CONTINUATIONS (default 2) times; after that the run is stopped as incomplete.
# The outcome goes to transcripts/drive_status.txt:
#   completed | stopped_at_turn_N | paused_usage_limit_at_turn_N | stopped_usage_limit_retries_at_turn_N
#   | stopped_incomplete_at_turn_N
set -uo pipefail
H="$(cd "$(dirname "$0")" && pwd)"
RUN="$1"; T="${2:-1}"; MODE="${3:-}"
RUN_TURN="${RUN_TURN:-$H/run_turn.sh}"
MAX_CONT="${MAX_LIMIT_CONTINUATIONS:-6}"
MAX_INC="${MAX_INCOMPLETE_CONTINUATIONS:-2}"
MARGIN="${LIMIT_RESUME_MARGIN_SECONDS:-300}"
N="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["turns_planned"])' "$RUN/run_meta.json")"
REQUIRE_REPORT="$(python3 -c 'import json,sys; print(1 if json.load(open(sys.argv[1])).get("require_final_report") else 0)' "$RUN/run_meta.json")"
STATUS_FILE="$RUN/transcripts/drive_status.txt"
cont=0
[[ "$MODE" == "--continue" ]] && cont=1

next_cont() {  # first unused continuation number for turn $1
  local k=1
  while [[ -e "$RUN/transcripts/turn${1}.cont${k}.stream.jsonl" ]]; do k=$((k + 1)); done
  echo "$k"
}
next_inc() {  # first unused incomplete-stage continuation number for turn $1
  local k=1
  while [[ -e "$RUN/transcripts/turn${1}.inc${k}.stream.jsonl" ]]; do k=$((k + 1)); done
  echo "$k"
}
report_missing() { [[ "$REQUIRE_REPORT" == "1" && ! -s "$RUN/workspace/results/final_report.md" ]]; }
json_get() { python3 -c 'import json,sys; v=json.loads(sys.argv[1]).get(sys.argv[2]); print("" if v is None else (int(v) if isinstance(v, bool) else v))' "$1" "$2"; }

status="completed"
inc=0
pending_inc=0
while (( T <= N )); do
  if (( cont > 0 )); then
    k="$(next_cont "$T")"; label="turn${T}.cont${k}"
    echo "== turn $T/$N continuation $k $(date -u +%H:%M:%SZ)"
    bash "$RUN_TURN" "$RUN" "$T" continue "$k"; rc=$?
  elif (( pending_inc > 0 )); then
    k="$(next_inc "$T")"; label="turn${T}.inc${k}"
    echo "== turn $T/$N incomplete-stage continuation $k $(date -u +%H:%M:%SZ)"
    bash "$RUN_TURN" "$RUN" "$T" incomplete "$k"; rc=$?
  else
    label="turn${T}"
    echo "== turn $T/$N $(date -u +%H:%M:%SZ)"
    bash "$RUN_TURN" "$RUN" "$T"; rc=$?
  fi
  if (( rc == 0 )); then
    cont=0; pending_inc=0
    if (( T == N )) && report_missing; then
      if (( inc < MAX_INC )); then
        inc=$((inc + 1)); pending_inc=1
        echo "turn $T ended without results/final_report.md; sending incomplete-stage continuation $inc" >&2
        continue
      fi
      status="stopped_incomplete_at_turn_$T"; echo "turn $T: still no final report after $MAX_INC continuations" >&2
      break
    fi
    T=$((T + 1)); continue
  fi

  info="$(python3 "$H/limit_status.py" "$RUN/transcripts/${label}.stream.jsonl")"
  if [[ "$(json_get "$info" limit)" != "1" ]]; then
    status="stopped_at_turn_$T"; echo "turn $T did not finish successfully (not a usage limit); later turns not sent" >&2
    break
  fi
  if (( cont >= MAX_CONT )); then
    status="stopped_usage_limit_retries_at_turn_$T"; echo "turn $T: too many usage-limit continuations" >&2
    break
  fi
  now="$(date +%s)"
  reset="$(json_get "$info" reset_epoch)"
  wake=$(( ${reset:-$((now + 3600 - MARGIN))} + MARGIN ))
  if [[ -n "${QUEUE_STOP_EPOCH:-}" ]] && (( wake >= QUEUE_STOP_EPOCH )); then
    status="paused_usage_limit_at_turn_$T"
    # The scheduler reads this so that it does not retry in windows that close before the reset
    # (a weekly limit can be days away).
    echo "$wake" > "$RUN/transcripts/resume_not_before.txt"
    echo "usage limit at turn $T; resume time $(date -d "@$wake" '+%F %T %Z') is outside the queue window, pausing" >&2
    break
  fi
  echo "usage limit at turn $T; waiting until $(date -d "@$wake" '+%F %T %Z')" >&2
  if (( wake > now )); then sleep $(( wake - now )); fi
  cont=$((cont + 1))
done
echo "$status" > "$STATUS_FILE"
echo "drive status: $status"
