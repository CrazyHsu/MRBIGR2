#!/usr/bin/env bash
# One pilot run per arm, sequentially (pilots are not counted in the pre-registered results).
#   run_pilots.sh [label]      default label: pilot01
set -uo pipefail
H="$(cd "$(dirname "$0")" && pwd)"
LABEL="${1:-pilot01}"
LOG="$H/pilots_${LABEL}.log"

for ARM in blinded_anonymous blinded_named negative_control positive_control; do
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) START $ARM $LABEL" | tee -a "$LOG"
  bash "$H/run_arm.sh" "$ARM" "$LABEL" --pilot >> "$LOG" 2>&1
  echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) END   $ARM $LABEL exit=$?" | tee -a "$LOG"
done
bash "$H/skills_guard.sh" status | tee -a "$LOG"
