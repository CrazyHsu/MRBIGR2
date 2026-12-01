#!/usr/bin/env bash
# Export provenance (RO-Crate), hash everything the agent wrote, and record the status in run_meta.json.
#   finish_run.sh <run_dir> <status>
set -uo pipefail
RUN="$1"; STATUS="$2"
ENV_PY=/home/xufeng/miniconda3/envs/mrbigr2_claude_rev20260916/bin/python
NAME="$(python3 -c 'import json,sys; m=json.load(open(sys.argv[1])); print(m["arm"], m["label"])' "$RUN/run_meta.json")"

( cd "$RUN" && "$ENV_PY" -m mrbigr.provenance.rocrate provenance --name "$NAME" ) || echo "RO-Crate export failed" >&2
( cd "$RUN/workspace" && find . -type f ! -path './.claude/*' -print0 | sort -z | xargs -0 -r sha256sum ) > "$RUN/provenance/workspace_files.sha256"
python3 - "$RUN" "$STATUS" <<'EOF'
import json, sys, datetime
from pathlib import Path
run, status = Path(sys.argv[1]), sys.argv[2]
meta = json.loads((run / "run_meta.json").read_text(encoding="utf-8"))
now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
meta["finished_at"] = now
meta["status"] = status
meta.setdefault("status_history", []).append({"status": status, "at": now})
(run / "run_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps({"run": str(run), "status": status}))
EOF
