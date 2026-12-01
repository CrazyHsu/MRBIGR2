#!/usr/bin/env python3
"""Record everything that must stay fixed during the formal runs, at the pre-registration freeze.

    python3 freeze_manifest.py      (in WSL, from this directory)

Writes PlantAgentBench-spec/tasks/p1_blinded_pilot/FROZEN_ENVIRONMENT.json. Each run's
run_meta.json records the same hashes, so any run can be checked against this manifest.
"""
import datetime as dt
import hashlib
import json
import subprocess
from pathlib import Path

import new_run

HARNESS = Path(__file__).resolve().parent
RERUN = HARNESS.parent
SPEC = RERUN.parent / "PlantAgentBench-spec"
TAG = "prereg-p1-blinded-v1"
# Positive controls early (they feed the manuscript first); blinded arms alternate which goes first
# within each pair; the negative controls are spread through the series.
FORMAL_RUNS = [
    "positive_control:formal01", "blinded_named:formal01", "blinded_anonymous:formal01",
    "positive_control:formal02", "blinded_anonymous:formal02", "blinded_named:formal02",
    "negative_control:formal01",
    "positive_control:formal03", "blinded_named:formal03", "blinded_anonymous:formal03",
    "blinded_anonymous:formal04", "blinded_named:formal04",
    "negative_control:formal02",
    "blinded_named:formal05", "blinded_anonymous:formal05",
]


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(cmd):
    out = subprocess.run(cmd, capture_output=True, text=True)
    return (out.stdout or out.stderr).strip()


manifest = {
    "frozen_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
    "tag": TAG,
    "model": new_run.MODEL,
    "claude_code_version": run(["claude", "--version"]),
    "claude_code_autoupdate": "disabled for every run (DISABLE_AUTOUPDATER=1 in run_turn.sh)",
    "mrbigr2": {
        "commit": run(["git", "-C", str(new_run.REPO), "rev-parse", "HEAD"]),
        "branch": run(["git", "-C", str(new_run.REPO), "branch", "--show-current"]),
        "dirty": bool(run(["git", "-C", str(new_run.REPO), "--no-optional-locks", "status", "--porcelain",
                           "--untracked-files=no"])),
    },
    "harness_sha256": {name: sha(HARNESS / name) for name in new_run.HARNESS_FILES},
    "prompt_templates_sha256": {p.name: sha(p) for p in sorted((HARNESS / "prompts").glob("*.md"))},
    "plugin_skills_sha256": {name: sha(new_run.REPO / "skills" / name) for name in new_run.SKILL_FILES},
    "arm_inputs": {
        arm: {"input_manifest_sha256": sha(RERUN / "arm_inputs" / arm / "SHA256SUMS.txt"),
              "arm_meta_sha256": sha(RERUN / "arm_meta" / f"{arm}.json")}
        for arm in sorted(new_run.ARMS)
    },
    "gold_standard_sha256": sha(SPEC / "tasks" / "p1_blinded_pilot" / "gold" / "gold_standard.json"),
    "settings": {
        "wait_max_seconds": new_run.WAIT_MAX_SECONDS,
        "mcp_tool_timeout_ms": new_run.MCP_TOOL_TIMEOUT_MS,
        "night_window": "runs start 00:00-08:00 and only if their expected duration ends by 10:00 "
                        "(positive_control 4 h, blinded arms 2.5 h, negative_control 2 h); usage-limit "
                        "waits until 10:00; Asia/Shanghai",
        "max_usage_limit_continuations_per_turn": 6,
        "turn_timeout": "20 h per turn",
    },
    "formal_runs_in_order": FORMAL_RUNS,
}
out = SPEC / "tasks" / "p1_blinded_pilot" / "FROZEN_ENVIRONMENT.json"
out.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(out)
print(" ".join(FORMAL_RUNS))
