#!/usr/bin/env python3
"""Create an isolated run directory for one evaluation arm (does not start the agent).

    python3 new_run.py --arm positive_control --label pilot01 [--pilot]

Layout: <run>/workspace (agent cwd; project-level skills; results/),
        <run>/provenance (MRBIGR_PROVENANCE_DIR), <run>/transcripts, <run>/prompts,
        <run>/mcp_config.json, <run>/run_meta.json.
Prints the run directory.
"""
import argparse
import datetime as dt
import hashlib
import json
import re
import shutil
import subprocess
from pathlib import Path

W = Path("/mnt/e/工作项目/wanglab/ai_agent_for_biology/草稿/mp修订-20260916/claude_修订_20260916")
HARNESS = W / "P1_rerun" / "harness"
REPO = W / "MRBIGR2"
ENV_PYTHON = "/home/xufeng/miniconda3/envs/mrbigr2_claude_rev20260916/bin/python"
MODEL = "claude-opus-5"
BUILTIN_TOOLS = "Read,Glob,Grep,Write,Edit,WebSearch,WebFetch,Skill"
ALLOWED_TOOLS = ["mcp__mrbigr2", "Read", "Glob", "Grep", "Write", "Edit", "WebSearch", "WebFetch", "Skill"]
SKILL_FILES = ["gwas_pipeline.md", "qtl_to_target.md", "causal_network.md", "functional_enrichment.md"]
NAME_SENTENCE = " trait_A is the metabolite apigenin di-C-hexoside."
BLINDED_TURNS = ["blinded_turn1.md", "blinded_turn2.md"]
CONTINUATION_PROMPT = "continue_after_limit.md"
INCOMPLETE_PROMPT = "incomplete_stage.md"
# One wait_for_job(s) call may block this long; Claude Code's MCP_TOOL_TIMEOUT must exceed it by >= 60 s.
WAIT_MAX_SECONDS = 900
MCP_TOOL_TIMEOUT_MS = 1_200_000
HARNESS_FILES = ["new_run.py", "run_arm.sh", "drive_run.sh", "run_turn.sh", "limit_status.py", "finish_run.sh",
                 "resume_run.sh", "run_queue.sh", "queue_window.py", "skills_guard.sh"]
# Two-agent architecture (added 2026-09-27, after the pre-registered series): the session runs as the
# orchestrator agent, which can only delegate to knowledge-agent (literature and databases) and
# skill-agent (MRBIGR2 data analysis). Tool lists per agent are in agents/two_agent.json; the roles
# paragraph is inserted before "Rules:" in the turn-1 prompt, so the task text stays identical to
# the single-agent arms.
TWO_AGENT_TEMPLATE = "agents/two_agent.json"
TWO_AGENT_ROLES = "two_agent_roles.md"
# The installer removed 2.1.257 (used by the pre-registered series) after the investigators' interactive
# login updated Claude Code, so the two-agent series runs a pinned copy of 2.1.285 (sha256 recorded per run).
TWO_AGENT_CLAUDE_BIN = "/home/xufeng/.local/share/claude_rev20260916/claude-2.1.285"
TWO_AGENT_TOOLS = BUILTIN_TOOLS + ",Agent"
# Claude Code 2.1.257 lists the subagent tool as "Task" (smoke01 init); rules are given in both spellings.
TWO_AGENT_ALLOWED = ALLOWED_TOOLS + [f"{tool}({name})" for tool in ("Task", "Agent")
                                     for name in ("knowledge-agent", "skill-agent")]
TWO_AGENT_DISALLOWED = [f"{tool}({name})" for tool in ("Task", "Agent")
                        for name in ("general-purpose", "Explore", "Plan", "claude", "statusline-setup")]
ARMS = {
    "positive_control": {"group": Path("positive_control"), "name_sentence": "",
                         "turns": ["positive_control_turn1.md", "positive_control_turn2.md",
                                   "positive_control_turn3.md"]},
    "blinded_named": {"group": Path("blinded_pilot") / "blinded_named", "name_sentence": NAME_SENTENCE,
                      "turns": BLINDED_TURNS},
    "blinded_anonymous": {"group": Path("blinded_pilot") / "blinded_anonymous", "name_sentence": "",
                          "turns": BLINDED_TURNS},
    "negative_control": {"group": Path("blinded_pilot") / "negative_control", "name_sentence": "",
                         "turns": BLINDED_TURNS},
    "two_agent_positive": {"group": Path("two_agent") / "positive_control", "name_sentence": "",
                           "inputs_arm": "positive_control", "architecture": "two_agent", "insert_roles": True,
                           "turns":["positive_control_turn1.md", "positive_control_turn2.md",
                                     "two_agent_positive_turn3.md"]},
    "two_agent_anonymous": {"group": Path("two_agent") / "blinded_anonymous", "name_sentence": "",
                            "inputs_arm": "blinded_anonymous", "architecture": "two_agent", "insert_roles": True,
                            "turns": ["blinded_turn1.md", "two_agent_blinded_turn2.md"]},
    "two_agent_smoke": {"group": Path("two_agent") / "smoke", "name_sentence": "",
                        "inputs_arm": "blinded_anonymous", "architecture": "two_agent",
                        "turns": ["two_agent_smoke_turn1.md"]},
    "two_agent_smoke_bg": {"group": Path("two_agent") / "smoke", "name_sentence": "",
                           "inputs_arm": "blinded_anonymous", "architecture": "two_agent",
                           "turns": ["two_agent_smoke_bg_turn1.md"]},
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def run(cmd, cwd=None):
    out = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    return (out.stdout or out.stderr).strip()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--arm", required=True, choices=sorted(ARMS))
    parser.add_argument("--label", required=True)
    parser.add_argument("--pilot", action="store_true", help="mark as pilot (not counted in results)")
    args = parser.parse_args()
    spec = ARMS[args.arm]
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.label):
        raise SystemExit("label must be [A-Za-z0-9_.-]+")

    run_dir = W / "P1_rerun" / spec["group"] / args.label
    if run_dir.exists():
        raise SystemExit(f"run directory already exists: {run_dir}")
    workspace = run_dir / "workspace"
    for sub in ("workspace/results", "provenance", "transcripts", "prompts"):
        (run_dir / sub).mkdir(parents=True)

    inputs_arm = spec.get("inputs_arm", args.arm)
    two_agent = spec.get("architecture") == "two_agent"
    inputs = W / "P1_rerun" / "arm_inputs" / inputs_arm
    if not (inputs / "SHA256SUMS.txt").is_file():
        raise SystemExit(f"arm inputs missing: {inputs}")

    # --restricted ignores project-level .claude/skills, so the MRBIGR2 skills ship as a
    # session-only plugin (--plugin-dir) archived inside the run directory.
    plugin_dir = run_dir / "plugin"
    (plugin_dir / ".claude-plugin").mkdir(parents=True)
    (plugin_dir / ".claude-plugin" / "plugin.json").write_text(json.dumps({
        "name": "mrbigr2-skills",
        "version": "0.1.0",
        "description": "MRBIGR2 workflow skills (neutral examples) for evaluation runs",
    }, indent=2), encoding="utf-8")
    skills = {}
    for fname in SKILL_FILES:
        text = (REPO / "skills" / fname).read_text(encoding="utf-8")
        name = re.search(r"^name:\s*(\S+)", text, re.M).group(1)
        target = plugin_dir / "skills" / name / "SKILL.md"
        target.parent.mkdir(parents=True)
        target.write_text(text, encoding="utf-8")
        skills[name] = sha256_bytes(text.encode("utf-8"))

    agents = None
    if two_agent:
        agents = (HARNESS / TWO_AGENT_TEMPLATE).read_text(encoding="utf-8")
        json.loads(agents)  # must be valid JSON; passed verbatim to --agents
        (run_dir / "agents.json").write_text(agents, encoding="utf-8")
        roles = (HARNESS / "prompts" / TWO_AGENT_ROLES).read_text(encoding="utf-8").strip()

    prompts = []
    for i, template in enumerate(spec["turns"], start=1):
        text = (HARNESS / "prompts" / template).read_text(encoding="utf-8")
        text = text.replace("{INPUTS}", str(inputs)).replace("{NAME_SENTENCE}", spec["name_sentence"])
        if spec.get("insert_roles") and i == 1:
            if text.count("\nRules:\n") != 1:
                raise SystemExit(f"{template}: expected one 'Rules:' anchor for the roles paragraph")
            text = text.replace("\nRules:\n", f"\n{roles}\n\nRules:\n", 1)
        path = run_dir / "prompts" / f"turn{i}.md"
        path.write_text(text, encoding="utf-8")
        prompts.append({"turn": i, "template": template, "file": path.name, "sha256": sha256_bytes(text.encode("utf-8"))})
    continuation = (HARNESS / "prompts" / CONTINUATION_PROMPT).read_text(encoding="utf-8")
    (run_dir / "prompts" / CONTINUATION_PROMPT).write_text(continuation, encoding="utf-8")
    incomplete = None
    if two_agent:
        incomplete = (HARNESS / "prompts" / INCOMPLETE_PROMPT).read_text(encoding="utf-8")
        (run_dir / "prompts" / INCOMPLETE_PROMPT).write_text(incomplete, encoding="utf-8")

    mcp_config = {"mcpServers": {"mrbigr2": {
        "command": ENV_PYTHON,
        "args": [str(REPO / "src" / "server.py")],
        "cwd": str(workspace),
        "env": {
            "MRBIGR_ROOT": str(REPO),
            "LD_LIBRARY_PATH": str(REPO / "utils" / "lib"),
            "MRBIGR_PROVENANCE_DIR": str(run_dir / "provenance"),
            "MRBIGR_INPUT_MANIFEST": str(inputs / "SHA256SUMS.txt"),
            "MRBIGR_WORKDIR": str(workspace),
            "MRBIGR_RUN_ONLINE_GO": "0",
            "MRBIGR_WAIT_MAX_SECONDS": str(WAIT_MAX_SECONDS),
            "MPLCONFIGDIR": f"/tmp/matplotlib_{args.arm}_{args.label}",
            "FASTMCP_CHECK_FOR_UPDATES": "off",
            "FASTMCP_SHOW_SERVER_BANNER": "false",
        },
    }}}
    (run_dir / "mcp_config.json").write_text(json.dumps(mcp_config, ensure_ascii=False, indent=2), encoding="utf-8")

    arm_meta = W / "P1_rerun" / "arm_meta" / f"{inputs_arm}.json"
    meta = {
        "arm": args.arm,
        "label": args.label,
        "pilot": args.pilot,
        "created_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "run_dir": str(run_dir),
        "workspace": str(workspace),
        "agent_visible_inputs": str(inputs),
        "input_manifest_sha256": sha256_file(inputs / "SHA256SUMS.txt"),
        "arm_meta_sha256": sha256_file(arm_meta),
        "model": MODEL,
        "claude_code_version": run(["claude", "--version"]),
        "builtin_tools": BUILTIN_TOOLS,
        "allowed_tools": ALLOWED_TOOLS,
        "cli_isolation": ["--restricted", "--strict-mcp-config", "--permission-mode dontAsk"],
        "plugin_dir": str(plugin_dir),
        "mrbigr2_commit": run(["git", "-C", str(REPO), "rev-parse", "HEAD"]),
        "mrbigr2_dirty": bool(run(["git", "-C", str(REPO), "--no-optional-locks", "status", "--porcelain",
                                   "--untracked-files=no"])),
        "plugin_skills_sha256": skills,
        "prompts": prompts,
        "continuation_prompt": {"file": CONTINUATION_PROMPT, "sha256": sha256_bytes(continuation.encode("utf-8"))},
        "turns_planned": len(prompts),
        "wait_max_seconds": WAIT_MAX_SECONDS,
        "mcp_tool_timeout_ms": MCP_TOOL_TIMEOUT_MS,
        "harness_sha256": {name: sha256_file(HARNESS / name) for name in HARNESS_FILES},
    }
    if two_agent:
        meta.update({
            "architecture": "two_agent",
            "inputs_arm": inputs_arm,
            "builtin_tools": TWO_AGENT_TOOLS,
            "allowed_tools": TWO_AGENT_ALLOWED,
            "disallowed_tools": TWO_AGENT_DISALLOWED,
            "agents_file": str(run_dir / "agents.json"),
            "agents_sha256": sha256_bytes(agents.encode("utf-8")),
            "roles_sha256": sha256_bytes(roles.encode("utf-8")),
            "session_agent": "orchestrator",
            "forward_subagent_text": True,
            "claude_bin": TWO_AGENT_CLAUDE_BIN,
            "claude_bin_sha256": sha256_file(Path(TWO_AGENT_CLAUDE_BIN)),
            "claude_code_version": run([TWO_AGENT_CLAUDE_BIN, "--version"]),
            # Harness fix of 2026-10-06 (DEVIATIONS.md): no background tasks, and the run is not
            # complete until results/final_report.md exists (task arms only; smoke runs write other files).
            "disable_background_tasks": True,
            "require_final_report": bool(spec.get("insert_roles")),
            "incomplete_prompt": {"file": INCOMPLETE_PROMPT, "sha256": sha256_bytes(incomplete.encode("utf-8"))},
        })
    (run_dir / "run_meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    print(run_dir)


if __name__ == "__main__":
    main()
