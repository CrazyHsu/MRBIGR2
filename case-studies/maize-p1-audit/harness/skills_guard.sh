#!/usr/bin/env bash
# Temporarily hide the user-level MRBIGR skills from Claude Code during evaluation runs
# (they contain case-specific examples), and put them back afterwards.
#   skills_guard.sh hide | restore | status
# Nothing is deleted: folders are moved to $HIDDEN and back; every action is logged.
set -euo pipefail

NAMES=(gwas-pipeline qtl-to-target causal-network functional-enrichment reproduce-v1-case)
SKILLS="$HOME/.claude/skills"
HIDDEN="$HOME/.claude_skills_hidden_by_claude_rev20260916"
LOG="$(cd "$(dirname "$0")" && pwd)/skills_guard.log"

log() { printf '%s\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)" "$*" | tee -a "$LOG"; }

case "${1:-status}" in
  hide)
    mkdir -p "$HIDDEN"
    for n in "${NAMES[@]}"; do
      if [[ -e "$SKILLS/$n" ]]; then
        if [[ -e "$HIDDEN/$n" ]]; then
          log "REFUSE hide $n: $HIDDEN/$n already exists"; exit 1
        fi
        mv "$SKILLS/$n" "$HIDDEN/$n"
        log "hidden $n"
      else
        log "skip hide $n: not present in $SKILLS"
      fi
    done
    ;;
  restore)
    for n in "${NAMES[@]}"; do
      if [[ -e "$HIDDEN/$n" ]]; then
        if [[ -e "$SKILLS/$n" ]]; then
          log "REFUSE restore $n: $SKILLS/$n already exists"; exit 1
        fi
        mv "$HIDDEN/$n" "$SKILLS/$n"
        log "restored $n"
      fi
    done
    rmdir "$HIDDEN" 2>/dev/null || true
    ;;
  status)
    for n in "${NAMES[@]}"; do
      state="absent"
      [[ -e "$SKILLS/$n" ]] && state="ACTIVE (visible to Claude Code)"
      [[ -e "$HIDDEN/$n" ]] && state="hidden"
      printf '%-24s %s\n' "$n" "$state"
    done
    ;;
  *)
    echo "usage: $0 hide|restore|status" >&2; exit 2
    ;;
esac
