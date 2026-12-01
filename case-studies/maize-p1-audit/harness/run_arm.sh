#!/usr/bin/env bash
# Hide the user-level MRBIGR skills, create a run, drive all turns (waiting out usage limits when
# allowed, see drive_run.sh), export provenance, and always restore the skills.
#   run_arm.sh <arm> <label> [--pilot]
set -euo pipefail
H="$(cd "$(dirname "$0")" && pwd)"
ARM="$1"; LABEL="$2"; PILOT="${3:-}"

bash "$H/skills_guard.sh" hide
trap 'bash "$H/skills_guard.sh" restore' EXIT

RUN="$(python3 "$H/new_run.py" --arm "$ARM" --label "$LABEL" $PILOT)"
echo "run: $RUN"
bash "$H/drive_run.sh" "$RUN" 1
bash "$H/finish_run.sh" "$RUN" "$(cat "$RUN/transcripts/drive_status.txt")"
