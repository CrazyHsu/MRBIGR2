#!/usr/bin/env bash
# Run evaluation runs one after another inside night windows, so that agent runs do not compete
# with interactive use of the same Claude subscription. One queue can span several nights.
#   run_queue.sh [--dry-run] [--start HH:MM] [--latest-start HH:MM] [--stop HH:MM] [--tz ZONE] \
#                [--extra-window START/LATEST/STOP ...] <arm>:<label>[:pilot] ...
# Defaults: start 00:00, latest start 08:00, stop 10:00, Asia/Shanghai. --extra-window adds a one-off
# window in local time (e.g. 2026-09-19T23:00/2026-09-20T16:00/2026-09-20T17:00) for days when the
# subscription is free for longer; when windows overlap, the one that stays open longest is used.
# - An item starts only inside a window, no later than --latest-start, and only if its expected
#   duration (positive_control 4 h, blinded arms 2.5 h, negative_control 2 h; two-agent arms:
#   positive 4.5 h, anonymous 3 h, smoke 0.5 h) ends before --stop;
#   otherwise the queue sleeps until the next window.
# - Inside a run, a usage-limit wait is allowed only if the resume time is before --stop; otherwise
#   the run is paused and the queue resumes it (resume_run.sh) in the next window before moving on.
# - An item whose run directory already exists is not started again: a completed run is skipped,
#   a paused run is resumed, any other state is logged and skipped. The queue can therefore be
#   restarted with the full list after an interruption.
# Log: harness/queue_<UTC time>.log (QUEUE_LOG overrides). Test hooks: RUN_ARM_CMD, RESUME_RUN_CMD,
# QUEUE_RUN_ROOT, QUEUE_FAKE_CLOCK (a file holding the epoch that stands in for "now").
set -uo pipefail
H="$(cd "$(dirname "$0")" && pwd)"
RERUN="${QUEUE_RUN_ROOT:-$(cd "$H/.." && pwd)}"
RUN_ARM="${RUN_ARM_CMD:-$H/run_arm.sh}"
RESUME_RUN="${RESUME_RUN_CMD:-$H/resume_run.sh}"
DRY=0; START=00:00; LATEST=08:00; STOP=10:00; ZONE=Asia/Shanghai
items=()
extras=()
while (( $# )); do
  case "$1" in
    --dry-run) DRY=1; shift ;;
    --start) START="$2"; shift 2 ;;
    --latest-start) LATEST="$2"; shift 2 ;;
    --stop) STOP="$2"; shift 2 ;;
    --tz) ZONE="$2"; shift 2 ;;
    --extra-window) extras+=(--extra "$2"); shift 2 ;;
    *) items+=("$1"); shift ;;
  esac
done
(( ${#items[@]} )) || { echo "usage: run_queue.sh [options] <arm>:<label>[:pilot] ..." >&2; exit 2; }
LOG="${QUEUE_LOG:-$H/queue_$(date -u +%Y%m%dT%H%MZ).log}"
(( DRY )) && LOG=/dev/null
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" | tee -a "$LOG"; }
local_time() { TZ="$ZONE" date -d "@$1" '+%F %H:%M %Z'; }
now_epoch() { if [[ -n "${QUEUE_FAKE_CLOCK:-}" ]]; then cat "$QUEUE_FAKE_CLOCK"; else date +%s; fi; }
pause_for() {
  (( $1 > 0 )) || return 0
  if [[ -n "${QUEUE_FAKE_CLOCK:-}" ]]; then echo $(( $(cat "$QUEUE_FAKE_CLOCK") + $1 )) > "$QUEUE_FAKE_CLOCK"
  else sleep "$1"; fi
}
estimate() {
  case "$1" in
    positive_control) echo 14400 ;;
    negative_control) echo 7200 ;;
    two_agent_positive) echo 16200 ;;
    two_agent_anonymous) echo 10800 ;;
    two_agent_smoke) echo 1800 ;;
    *) echo 9000 ;;
  esac
}
run_dir_for() {  # must match the groups in new_run.py
  case "$1" in
    positive_control) echo "$RERUN/positive_control/$2" ;;
    two_agent_positive) echo "$RERUN/two_agent/positive_control/$2" ;;
    two_agent_anonymous) echo "$RERUN/two_agent/blinded_anonymous/$2" ;;
    two_agent_smoke) echo "$RERUN/two_agent/smoke/$2" ;;
    *) echo "$RERUN/blinded_pilot/$1/$2" ;;
  esac
}
status_of() { python3 -c 'import json,sys; print(json.load(open(sys.argv[1])).get("status", ""))' "$1/run_meta.json" 2>/dev/null; }

SLOT_STOP=""
wait_for_slot() {  # wait_for_slot <seconds needed> [not before epoch] [still open after epoch]; sets SLOT_STOP
  local need="$1" after="${2:-}" open_after="${3:-}" now S L E
  while true; do
    now="$(now_epoch)"
    read -r S L E <<< "$(python3 "$H/queue_window.py" --start "$START" --latest-start "$LATEST" \
                          --stop "$STOP" --tz "$ZONE" --now "$now" ${after:+--after "$after"} \
                          ${open_after:+--stop-after "$open_after"} ${extras[@]+"${extras[@]}"})"
    if (( now < S )); then
      log "waiting until $(local_time "$S")"
      if (( DRY )); then SLOT_STOP="$E"; return 0; fi
      pause_for $(( S - now ))
      now="$(now_epoch)"
    fi
    if (( now <= L && now + need <= E )); then SLOT_STOP="$E"; return 0; fi
    after="$E"   # not enough time left in this window: use the next one
  done
}

log "queue ${items[*]}; start $START-$LATEST, stop $STOP ($ZONE)${extras[*]:+; ${extras[*]}}$( (( DRY )) && echo ' [dry run]')"
for item in "${items[@]}"; do
  IFS=: read -r ARM LABEL PILOT <<< "$item"
  RUN="$(run_dir_for "$ARM" "$LABEL")"
  ST=""
  SLOT_STOP=""
  if [[ -d "$RUN" ]]; then
    ST="$(status_of "$RUN")"
    case "$ST" in
      completed) log "skip $ARM $LABEL: already completed"; continue ;;
      paused_usage_limit_at_turn_*) ;;
      *) log "skip $ARM $LABEL: run directory exists with status '${ST:-none}'"; continue ;;
    esac
  else
    wait_for_slot "$(estimate "$ARM")"
    log "START $ARM $LABEL (usage-limit waits only before $(local_time "$SLOT_STOP"))"
    (( DRY )) && continue
    QUEUE_STOP_EPOCH="$SLOT_STOP" bash "$RUN_ARM" "$ARM" "$LABEL" ${PILOT:+--pilot} >> "$LOG" 2>&1
    ST="$(status_of "$RUN")"
    log "END $ARM $LABEL status=${ST:-unknown}"
  fi
  tries=0
  while [[ "$ST" == paused_usage_limit_at_turn_* ]] && (( tries < 10 )); do
    tries=$((tries + 1))
    # Resume only in a window that is still open at the reset time the run recorded: a weekly limit
    # can be days away, and retrying every night would waste the attempts.
    NOT_BEFORE=""
    if [[ -s "$RUN/transcripts/resume_not_before.txt" ]]; then
      NOT_BEFORE="$(tr -dc '0-9' < "$RUN/transcripts/resume_not_before.txt")"
      [[ -n "$NOT_BEFORE" ]] && log "$ARM $LABEL waits for the usage-limit reset at $(local_time "$NOT_BEFORE")"
    fi
    wait_for_slot 3600 "$SLOT_STOP" "$NOT_BEFORE"
    log "RESUME $ARM $LABEL ($ST; usage-limit waits only before $(local_time "$SLOT_STOP"))"
    (( DRY )) && break
    QUEUE_STOP_EPOCH="$SLOT_STOP" bash "$RESUME_RUN" "$RUN" >> "$LOG" 2>&1
    ST="$(status_of "$RUN")"
    log "END $ARM $LABEL status=${ST:-unknown}"
  done
done
bash "$H/skills_guard.sh" status | tee -a "$LOG"
