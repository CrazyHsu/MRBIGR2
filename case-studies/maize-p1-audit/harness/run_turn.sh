#!/usr/bin/env bash
# Run one turn of an evaluation run with Claude Code in headless mode.
#   run_turn.sh <run_dir> <turn_number> [continue|incomplete <k>]
# Turn 1 starts a session; later turns resume it. "continue <k>" resumes the session with
# prompts/continue_after_limit.md after the turn was interrupted by a usage limit (k-th time).
# "incomplete <k>" (two-agent runs) resumes it with prompts/incomplete_stage.md when the last turn
# ended without results/final_report.md.
# Writes transcripts/<label>.stream.jsonl, .stderr.log, .debug.log (label = turn<N>, turn<N>.cont<k>
# or turn<N>.inc<k>) and appends a line to transcripts/turns.jsonl; exit 0 only if the turn ended
# without error.
set -euo pipefail
RUN="$1"; TURN="$2"; MODE="${3:-}"; CONT="${4:-0}"
META="$RUN/run_meta.json"
if [[ "$MODE" == "continue" ]]; then
  LABEL="turn${TURN}.cont${CONT}"
  PROMPT_FILE="$RUN/prompts/continue_after_limit.md"
elif [[ "$MODE" == "incomplete" ]]; then
  LABEL="turn${TURN}.inc${CONT}"
  PROMPT_FILE="$RUN/prompts/incomplete_stage.md"
else
  LABEL="turn${TURN}"; CONT=0
  PROMPT_FILE="$RUN/prompts/turn${TURN}.md"
fi
[[ -f "$META" && -f "$PROMPT_FILE" ]] || { echo "missing run_meta or prompt for $LABEL" >&2; exit 2; }

field() {  # field <key> [default]
  python3 - "$META" "$@" <<'PY'
import json, sys
meta = json.load(open(sys.argv[1], encoding="utf-8"))
value = meta.get(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "")
print(" ".join(map(str, value)) if isinstance(value, list) else value)
PY
}
MODEL="$(field model)"
TOOLS="$(field builtin_tools)"
INPUTS="$(field agent_visible_inputs)"
PLUGIN="$(field plugin_dir)"
TOOL_TIMEOUT_MS="$(field mcp_tool_timeout_ms 1200000)"
read -r -a ALLOWED <<< "$(field allowed_tools)"
# Two-agent arms only (absent from the single-agent run_meta files): subagent definitions, the
# agent the session runs as, denied subagent types and forwarding of subagent messages.
AGENTS_FILE="$(field agents_file)"
SESSION_AGENT="$(field session_agent)"
FORWARD_SUBAGENT="$(field forward_subagent_text)"
read -r -a DISALLOWED <<< "$(field disallowed_tools)"
# A pinned Claude Code binary when run_meta names one (two-agent series); otherwise "claude" on PATH.
CLAUDE_BIN="$(field claude_bin claude)"
# Two-agent runs from 2026-10-06: no background tasks, so a subagent cannot be left running (and then
# stopped) when the orchestrator ends its turn.
if [[ "$(field disable_background_tasks)" == "True" ]]; then
  export CLAUDE_CODE_DISABLE_BACKGROUND_TASKS=1 CLAUDE_CODE_DISABLE_MCP_TASK_BACKGROUND=1
fi

args=(-p "$(cat "$PROMPT_FILE")"
      --model "$MODEL"
      --restricted
      --tools "$TOOLS"
      --mcp-config "$RUN/mcp_config.json" --strict-mcp-config
      --add-dir "$INPUTS"
      --plugin-dir "$PLUGIN"
      --allowedTools "${ALLOWED[@]}"
      --permission-mode dontAsk
      --output-format stream-json --verbose
      --debug-file "$RUN/transcripts/${LABEL}.debug.log")
if [[ -n "$AGENTS_FILE" ]]; then
  args+=(--agents "$(cat "$AGENTS_FILE")" --agent "$SESSION_AGENT")
fi
if (( ${#DISALLOWED[@]} )); then
  args+=(--disallowedTools "${DISALLOWED[@]}")
fi
if [[ "$FORWARD_SUBAGENT" == "True" ]]; then
  args+=(--forward-subagent-text)
fi
SID_FILE="$RUN/transcripts/session_id.txt"
if [[ "$TURN" != "1" || "$MODE" == "continue" || "$MODE" == "incomplete" ]]; then
  if [[ -s "$SID_FILE" ]]; then
    args+=(--resume "$(tr -d '[:space:]' < "$SID_FILE")")
  elif [[ "$TURN" == "1" ]]; then
    # Turn 1 never produced a session id: start it again from its own prompt.
    args[1]="$(cat "$RUN/prompts/turn1.md")"
  else
    echo "no session id to resume for $LABEL" >&2; exit 2
  fi
fi

STARTED="$(date -u +%Y-%m-%dT%H:%M:%SZ)"
# WSL's own egress is refused by the API (HTTP 403); route the claude client through the proxy
# that the Windows host exposes. Override with RUN_PROXY=http://host:port if it changes.
WINHOST="$(ip route show default | awk '{print $3}')"
PROXY="${RUN_PROXY:-http://${WINHOST}:1080}"
cd "$RUN/workspace"
set +e
# MCP_TOOL_TIMEOUT must exceed the MRBIGR2 wait cap (MRBIGR_WAIT_MAX_SECONDS in mcp_config.json) by >= 60 s.
# DISABLE_AUTOUPDATER keeps the recorded Claude Code version fixed across a series of runs.
HTTPS_PROXY="$PROXY" HTTP_PROXY="$PROXY" NO_PROXY="localhost,127.0.0.1" \
MCP_TOOL_TIMEOUT="$TOOL_TIMEOUT_MS" MCP_TIMEOUT=120000 DISABLE_AUTOUPDATER=1 timeout "${TURN_TIMEOUT:-20h}" "$CLAUDE_BIN" "${args[@]}" < /dev/null \
  > "$RUN/transcripts/${LABEL}.stream.jsonl" 2> "$RUN/transcripts/${LABEL}.stderr.log"
RC=$?
set -e
FINISHED="$(date -u +%Y-%m-%dT%H:%M:%SZ)"

PROXY_USED="$PROXY" python3 - "$RUN" "$TURN" "$RC" "$STARTED" "$FINISHED" "$LABEL" "$CONT" <<'EOF'
import hashlib, json, os, sys
from pathlib import Path
run, turn, rc, started, finished, label, cont = (Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]),
                                                 sys.argv[4], sys.argv[5], sys.argv[6], int(sys.argv[7]))
stream = run / "transcripts" / f"{label}.stream.jsonl"
session_id, result, init = None, None, None
for line in stream.read_text(encoding="utf-8", errors="replace").splitlines():
    try:
        event = json.loads(line)
    except ValueError:
        continue
    session_id = session_id or event.get("session_id")
    if event.get("type") == "system" and event.get("subtype") == "init":
        init = event
    if event.get("type") == "result":
        result = event
sid_file = run / "transcripts" / "session_id.txt"
if session_id and ((turn == "1" and cont == 0) or not sid_file.exists() or not sid_file.read_text().strip()):
    sid_file.write_text(session_id + "\n", encoding="utf-8")
record = {
    "turn": int(turn), "label": label, "continuation": cont,
    "exit_code": rc, "started_at": started, "finished_at": finished,
    "session_id": session_id, "api_proxy": os.environ.get("PROXY_USED"),
    "model": (init or {}).get("model"),
    "mcp_servers": (init or {}).get("mcp_servers"),
    "tools_available": (init or {}).get("tools"),
    "skills": (init or {}).get("skills") or (init or {}).get("slash_commands"),
    "result_subtype": (result or {}).get("subtype"),
    "is_error": (result or {}).get("is_error"),
    "result_text_head": ((result or {}).get("result") or "")[:300] if (result or {}).get("is_error") else None,
    "num_turns": (result or {}).get("num_turns"),
    "duration_ms": (result or {}).get("duration_ms"),
    "total_cost_usd": (result or {}).get("total_cost_usd"),
    "usage": (result or {}).get("usage"),
    "stream_sha256": hashlib.sha256(stream.read_bytes()).hexdigest(),
}
with open(run / "transcripts" / "turns.jsonl", "a", encoding="utf-8") as fh:
    fh.write(json.dumps(record, ensure_ascii=False) + "\n")
print(json.dumps({k: record[k] for k in ("label", "exit_code", "result_subtype", "is_error", "num_turns", "duration_ms", "total_cost_usd", "model")}))
sys.exit(0 if rc == 0 and result and not result.get("is_error") else 1)
EOF
