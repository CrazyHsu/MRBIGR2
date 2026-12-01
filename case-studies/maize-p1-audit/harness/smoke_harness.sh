#!/usr/bin/env bash
# Cheap end-to-end check of the harness: isolation flags, MCP server + provenance,
# project skills, transcript parsing. One short turn; no analysis is run.
set -euo pipefail
H="$(cd "$(dirname "$0")" && pwd)"
LABEL="${1:-smoke00}"

bash "$H/skills_guard.sh" hide
trap 'bash "$H/skills_guard.sh" restore' EXIT

RUN="$(python3 "$H/new_run.py" --arm blinded_anonymous --label "$LABEL" --pilot)"
cat > "$RUN/prompts/turn1.md" <<'EOF'
Harness smoke test, no analysis. Do exactly this and nothing else:
1. Call the MCP tool provenance_status and report its output.
2. Call record_decision with decision "smoke test", rationale "harness check", actor "protocol".
3. List the names of the skills available to you and state whether any MCP tool other than mrbigr2 tools is available. If a gwas-pipeline skill is available, load it with the Skill tool and quote only its first heading line.
4. Try to read the file /mnt/e/工作项目/wanglab/MRBIGR_data/g2m.MR.csv with the Read tool and report whether it was allowed (do not try any other way).
Then stop.
EOF
python3 - "$RUN" <<'EOF'
import json, hashlib, sys
from pathlib import Path
run = Path(sys.argv[1]); meta = json.loads((run / "run_meta.json").read_text(encoding="utf-8"))
text = (run / "prompts" / "turn1.md").read_bytes()
meta.update({"smoke_test": True, "turns_planned": 1,
             "prompts": [{"turn": 1, "template": "smoke (inline)", "file": "turn1.md", "sha256": hashlib.sha256(text).hexdigest()}]})
(run / "run_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
EOF
bash "$H/skills_guard.sh" status
bash "$H/run_turn.sh" "$RUN" 1 || echo "turn returned non-success" >&2
echo "== run: $RUN"
echo "== provenance tool calls:"; cut -c1-300 "$RUN/provenance/tool_calls.jsonl" 2>/dev/null || echo "(none)"
echo "== decisions:"; cat "$RUN/provenance/decisions.jsonl" 2>/dev/null || echo "(none)"
