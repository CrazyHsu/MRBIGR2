#!/usr/bin/env python3
"""Record what must stay fixed during the two-agent runs (Addendum 1 to the P1 pre-registration).

    python3 freeze_manifest_two_agent.py      (in WSL, from this directory)

Writes PlantAgentBench-spec/tasks/p1_blinded_pilot/FROZEN_ENVIRONMENT_two_agent.json. Each two-agent
run's run_meta.json records the same hashes. freeze_manifest.py (the original freeze of
prereg-p1-blinded-v1) is kept unchanged.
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
TAG = "prereg-p1-two-agent-v1"
ARMS = ["two_agent_positive", "two_agent_anonymous"]
FORMAL_RUNS = [
    "two_agent_anonymous:formal01", "two_agent_positive:formal01",
    "two_agent_anonymous:formal02", "two_agent_anonymous:formal03",
    "two_agent_positive:formal02", "two_agent_anonymous:formal04",
    "two_agent_positive:formal03", "two_agent_anonymous:formal05",
]


def sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(cmd):
    out = subprocess.run(cmd, capture_output=True, text=True)
    return (out.stdout or out.stderr).strip()


smoke = {}
for d in sorted((RERUN / "two_agent" / "smoke").glob("smoke*")):
    meta = json.loads((d / "run_meta.json").read_text(encoding="utf-8"))
    smoke[d.name] = meta.get("status")

manifest = {
    "frozen_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
    "tag": TAG,
    "addendum": "ADDENDUM_two_agent.md",
    "model": new_run.MODEL,
    "claude_code_version": run([new_run.TWO_AGENT_CLAUDE_BIN, "--version"]),
    "claude_bin": new_run.TWO_AGENT_CLAUDE_BIN,
    "claude_bin_sha256": sha(Path(new_run.TWO_AGENT_CLAUDE_BIN)),
    "claude_code_note": "pinned copy of 2.1.285; the pre-registered single-agent series ran 2.1.257, which "
                        "the installer had removed by 2026-10-04",
    "claude_code_autoupdate": "disabled for every run (DISABLE_AUTOUPDATER=1 in run_turn.sh)",
    "mrbigr2": {
        "commit": run(["git", "-C", str(new_run.REPO), "rev-parse", "HEAD"]),
        "branch": run(["git", "-C", str(new_run.REPO), "branch", "--show-current"]),
        "dirty": bool(run(["git", "-C", str(new_run.REPO), "--no-optional-locks", "status", "--porcelain",
                           "--untracked-files=no"])),
    },
    "harness_sha256": {name: sha(HARNESS / name) for name in new_run.HARNESS_FILES},
    "agents_json_sha256": sha(HARNESS / new_run.TWO_AGENT_TEMPLATE),
    "roles_paragraph_sha256": sha(HARNESS / "prompts" / new_run.TWO_AGENT_ROLES),
    "prompt_templates_sha256": {p.name: sha(p) for p in sorted((HARNESS / "prompts").glob("*.md"))},
    "plugin_skills_sha256": {name: sha(new_run.REPO / "skills" / name) for name in new_run.SKILL_FILES},
    "tools": {
        "builtin_tools": new_run.TWO_AGENT_TOOLS,
        "allowed_tools": new_run.TWO_AGENT_ALLOWED,
        "disallowed_tools": new_run.TWO_AGENT_DISALLOWED,
        "session_agent": "orchestrator",
        "forward_subagent_text": True,
    },
    "arm_inputs": {
        arm: {"inputs_arm": new_run.ARMS[arm]["inputs_arm"],
              "input_manifest_sha256": sha(RERUN / "arm_inputs" / new_run.ARMS[arm]["inputs_arm"] / "SHA256SUMS.txt"),
              "arm_meta_sha256": sha(RERUN / "arm_meta" / f"{new_run.ARMS[arm]['inputs_arm']}.json"),
              "turn_templates": new_run.ARMS[arm]["turns"]}
        for arm in ARMS
    },
    "gold_standard_sha256": sha(SPEC / "tasks" / "p1_blinded_pilot" / "gold" / "gold_standard.json"),
    "settings": {
        "wait_max_seconds": new_run.WAIT_MAX_SECONDS,
        "mcp_tool_timeout_ms": new_run.MCP_TOOL_TIMEOUT_MS,
        "night_window": "runs start 00:00-08:00 and only if their expected duration ends by 10:00 "
                        "(two_agent_positive 4.5 h, two_agent_anonymous 3 h); usage-limit waits until 10:00; "
                        "Asia/Shanghai; extra windows only as recorded in DEVIATIONS.md",
        "max_usage_limit_continuations_per_turn": 6,
        "turn_timeout": "20 h per turn",
    },
    "smoke_runs_not_counted": smoke,
    "formal_runs_in_order": FORMAL_RUNS,
}
out = SPEC / "tasks" / "p1_blinded_pilot" / "FROZEN_ENVIRONMENT_two_agent.json"
out.write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(out)
print(" ".join(FORMAL_RUNS))
