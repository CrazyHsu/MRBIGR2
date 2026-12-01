#!/usr/bin/env bash
# Resume a run paused on a usage limit (run_meta.json status paused_usage_limit_at_turn_N): the
# interrupted turn gets prompts/continue_after_limit.md, then the remaining turns follow.
#   resume_run.sh <run_dir>
set -euo pipefail
H="$(cd "$(dirname "$0")" && pwd)"
RUN="$1"
STATUS="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1])).get("status", ""))' "$RUN/run_meta.json")"
[[ "$STATUS" =~ ^paused_usage_limit_at_turn_([0-9]+)$ ]] || { echo "run is not paused on a usage limit: $STATUS" >&2; exit 2; }
T="${BASH_REMATCH[1]}"

bash "$H/skills_guard.sh" hide
trap 'bash "$H/skills_guard.sh" restore' EXIT

echo "resume: $RUN at turn $T"
bash "$H/drive_run.sh" "$RUN" "$T" --continue
bash "$H/finish_run.sh" "$RUN" "$(cat "$RUN/transcripts/drive_status.txt")"
