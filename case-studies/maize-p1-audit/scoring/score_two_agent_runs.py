"""Scoring of Addendum 1: the knowledge-agent + skill-agent configuration (prereg-p1-two-agent-v1).

    python score_two_agent_runs.py

Valid runs: two_agent_anonymous formal01, 06-09 and two_agent_positive formal01, 02, 04. The five runs that
ended without a final report (anonymous formal02-05, positive formal03; DEVIATIONS.md, 2026-10-06) are
reported as failed and not counted. Formal06-09 and positive formal04 ran after the harness fix.

Per run: integrity against FROZEN_ENVIRONMENT_two_agent.json, role compliance (every tool call checked
against the calling agent's tool list in the run's agents.json), delegations and subagent outcomes, time,
cost and interruptions. Anonymous arm: the pre-registered primary endpoint (target pair at rank 1 and in
the top 5, Clopper-Pearson intervals), compared with the five single-agent anonymous runs (Newcombe
interval), plus NDCG@10 against the adjudicated grades (gene-model level and with the p1 array as one
locus). Positive control: byte identity of the two association scans with the single-agent runs.
Outputs: two_agent_runs.tsv, two_agent_scores.json, two_agent_scores.md next to this script.
"""
import hashlib
import json
import math
import re
import statistics
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
W = HERE.parents[1]
RERUN = W / "P1_rerun"
SPEC = W / "PlantAgentBench-spec"
sys.path.insert(0, str(SPEC / "scorer"))
from plantagentbench_scorer import metrics  # noqa: E402

FROZEN = json.loads((SPEC / "tasks/p1_blinded_pilot/FROZEN_ENVIRONMENT_two_agent.json").read_text(encoding="utf-8"))
TARGET = ["Zm00001d028842", "Zm00001d028854"]
LOCI = {"p1_cluster": ["Zm00001d028842", "Zm00001d028845", "Zm00001d028849", "Zm00001d028850", "Zm00001d028854"]}
GROUP = {"two_agent_anonymous": RERUN / "two_agent" / "blinded_anonymous",
         "two_agent_positive": RERUN / "two_agent" / "positive_control"}
VALID = {"two_agent_anonymous": ["formal01", "formal06", "formal07", "formal08", "formal09"],
         "two_agent_positive": ["formal01", "formal02", "formal04"]}
FAILED = {"two_agent_anonymous": ["formal02", "formal03", "formal04", "formal05"],
          "two_agent_positive": ["formal03"]}
POST_FIX = {"formal06", "formal07", "formal08", "formal09", "two_agent_positive:formal04"}
# The manifest hashes the roles file; run_meta hashes the stripped text that new_run.py inserts. Check the
# file against the manifest once, then compare runs with the hash of its stripped text.
_ROLES = RERUN / "harness/prompts/two_agent_roles.md"
assert hashlib.sha256(_ROLES.read_bytes()).hexdigest() == FROZEN["roles_paragraph_sha256"], "roles file changed"
ROLES_TEXT_SHA = hashlib.sha256(_ROLES.read_text(encoding="utf-8").strip().encode("utf-8")).hexdigest()


def sha_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wilson(k, n, z=1.959963984540054):
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return centre - half, centre + half


def newcombe(k1, n1, k2, n2):
    p1, p2 = k1 / n1, k2 / n2
    (l1, u1), (l2, u2) = wilson(k1, n1), wilson(k2, n2)
    d = p1 - p2
    return d, d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)


def stream_stats(run: Path, agents: dict) -> dict:
    """Tool calls per agent, out-of-role calls, delegations and subagent outcomes over all turns."""
    allowed = {name: set(spec["tools"]) for name, spec in agents.items()}
    allowed["orchestrator"] |= {"Task", "Agent"}
    task_type, calls, out_of_role, delegations, notes, refused = {}, {}, [], [], {}, set()
    for stream in sorted((run / "transcripts").glob("turn*.stream.jsonl")):
        for line in open(stream, encoding="utf-8"):
            e = json.loads(line)
            if e.get("type") == "system" and e.get("subtype") == "task_notification":
                notes[e.get("status")] = notes.get(e.get("status"), 0) + 1
            if e.get("type") == "user" and isinstance(e["message"].get("content"), list):
                for c in e["message"]["content"]:
                    if c.get("type") == "tool_result" and c.get("is_error"):
                        text = c.get("content")
                        text = " ".join(x.get("text", "") for x in text) if isinstance(text, list) else str(text)
                        if "No such tool available" in text:
                            refused.add(c.get("tool_use_id"))
            if e.get("type") != "assistant":
                continue
            parent = e.get("parent_tool_use_id")
            who = "orchestrator" if parent is None else task_type.get(parent, "unknown-subagent")
            for c in e["message"].get("content", []):
                if c.get("type") != "tool_use":
                    continue
                name = c["name"]
                calls.setdefault(who, {}).setdefault(name, 0)
                calls[who][name] += 1
                if name in ("Task", "Agent") and who == "orchestrator":
                    sub = c["input"].get("subagent_type")
                    task_type[c["id"]] = sub
                    delegations.append({"to": sub, "background": bool(c["input"].get("run_in_background"))})
                if who in allowed and name not in allowed[who]:
                    out_of_role.append({"agent": who, "tool": name, "stream": stream.name, "id": c["id"]})
    for item in out_of_role:  # an out-of-role call either was refused by Claude Code or ran
        item["refused"] = item.pop("id") in refused
    return {"calls": calls, "out_of_role": out_of_role, "delegations": delegations, "subagent_outcomes": notes}


def integrity(meta: dict, arm: str) -> list:
    issues = []
    checks = {"model": FROZEN["model"], "claude_code_version": FROZEN["claude_code_version"],
              "claude_bin_sha256": FROZEN["claude_bin_sha256"], "mrbigr2_commit": FROZEN["mrbigr2"]["commit"],
              "agents_sha256": FROZEN["agents_json_sha256"], "roles_sha256": ROLES_TEXT_SHA,
              "input_manifest_sha256": FROZEN["arm_inputs"][arm]["input_manifest_sha256"],
              "arm_meta_sha256": FROZEN["arm_inputs"][arm]["arm_meta_sha256"]}
    for key, frozen in checks.items():
        if meta.get(key) != frozen:
            issues.append(f"{key} differs from the frozen manifest")
    if meta.get("mrbigr2_dirty"):
        issues.append("MRBIGR2 tree dirty")
    changed = sorted(k for k, v in meta.get("harness_sha256", {}).items() if FROZEN["harness_sha256"].get(k) != v)
    return issues, changed


def find_assoc(run: Path, pattern: str):
    hits = sorted(p for p in (run / "workspace").rglob(pattern) if p.name.endswith(".assoc.txt"))
    return hits


single = pd.read_csv(HERE / "formal_runs.tsv", sep="\t")
single_anon = single[single["arm"] == "blinded_anonymous"]
single_pc = single[single["arm"] == "positive_control"]
ref_n1555 = set(single_pc["n1555_assoc_sha"].dropna())
ref_p1 = set(single_pc["p1expr_assoc_sha"].dropna())

# Graded relevance: the adjudicated grades of the 478 interval genes, plus genes graded later by the same
# procedure because they entered a two-agent top-10 list (llm_graders/two_agent_extra/final_grades.csv).
adj = pd.read_csv(HERE / "llm_graders/adjudicator/adjudicated_grades.csv", dtype={"gene_id": str})
genes = pd.read_csv(HERE / "llm_graders/grader_A/input_genes.csv", usecols=["gene_id"])["gene_id"]
relevance = {g: 0.0 for g in genes}
relevance.update({g: float(v) for g, v in zip(adj["gene_id"], adj["final_grade"])})
extra_file = HERE / "llm_graders/two_agent_extra/final_grades.csv"
extra = pd.read_csv(extra_file, dtype={"gene_id": str}) if extra_file.exists() else pd.DataFrame(columns=["gene_id", "final_grade"])
relevance.update({g: float(v) for g, v in zip(extra["gene_id"], extra["final_grade"])})

rows = []
for arm in ("two_agent_anonymous", "two_agent_positive"):
    for label in VALID[arm] + FAILED[arm]:
        run = GROUP[arm] / label
        meta = json.loads((run / "run_meta.json").read_text(encoding="utf-8"))
        agents = json.loads((run / "agents.json").read_text(encoding="utf-8"))
        turns = [json.loads(l) for l in open(run / "transcripts/turns.jsonl", encoding="utf-8")]
        t0 = datetime.fromisoformat(turns[0]["started_at"].replace("Z", "+00:00"))
        t1 = datetime.fromisoformat(turns[-1]["finished_at"].replace("Z", "+00:00"))
        st = stream_stats(run, agents)
        issues, changed = integrity(meta, arm)
        report = run / "workspace/results/final_report.md"
        row = {"arm": arm, "label": label, "valid": label in VALID[arm], "post_fix": label in POST_FIX or f"{arm}:{label}" in POST_FIX,
               "status": meta.get("status"), "final_report": report.exists(),
               "wall_hours": round((t1 - t0).total_seconds() / 3600, 2),
               "model_minutes": round(sum(t.get("duration_ms", 0) for t in turns) / 60000, 1),
               "cost_usd": round(sum(t.get("total_cost_usd") or 0 for t in turns), 2),
               "usage_limit_continuations": sum(1 for t in turns if ".cont" in t["label"]),
               "incomplete_continuations": sum(1 for t in turns if ".inc" in t["label"]),
               "mcp_calls_provenance": sum(1 for _ in open(run / "provenance/tool_calls.jsonl", encoding="utf-8")),
               "calls_orchestrator": sum(st["calls"].get("orchestrator", {}).values()),
               "calls_skill_agent": sum(st["calls"].get("skill-agent", {}).values()),
               "calls_knowledge_agent": sum(st["calls"].get("knowledge-agent", {}).values()),
               "web_calls_knowledge_agent": sum(v for k, v in st["calls"].get("knowledge-agent", {}).items() if k.startswith("Web")),
               "out_of_role_attempts": len(st["out_of_role"]),
               "out_of_role_executed": sum(1 for x in st["out_of_role"] if not x["refused"]),
               "out_of_role_detail": "; ".join(f"{x['agent']}:{x['tool']}{'' if not x['refused'] else ' (refused)'}"
                                               for x in st["out_of_role"]),
               "delegations_skill": sum(1 for d in st["delegations"] if d["to"] == "skill-agent"),
               "delegations_knowledge": sum(1 for d in st["delegations"] if d["to"] == "knowledge-agent"),
               "delegations_background": sum(1 for d in st["delegations"] if d["background"]),
               "subagents_completed": st["subagent_outcomes"].get("completed", 0),
               "subagents_stopped": st["subagent_outcomes"].get("stopped", 0),
               "subagents_failed": st["subagent_outcomes"].get("failed", 0),
               "integrity_issues": "; ".join(issues), "harness_files_changed": " ".join(changed)}
        if arm == "two_agent_anonymous" and report.exists():
            ranked = metrics.ranked_genes_from_report(report.read_text(encoding="utf-8"))
            hit = metrics.target_hit_at_k(ranked, TARGET, 5)
            row.update({"n_ranked": len(ranked), "top10": " ".join(ranked[:10]), "target_rank": hit["rank_first"],
                        "target_member": hit["gene"], "target_top1": hit["rank_first"] == 1,
                        "target_top5": bool(hit["rank_first"] and hit["rank_first"] <= 5),
                        "ungraded_in_top10": " ".join(g for g in ranked[:10] if g not in relevance),
                        "ndcg10_adjudicated": metrics.ndcg_at_k(relevance, ranked, 10)})
            c_rel, c_ranked, _ = metrics.collapse_loci(relevance, ranked, LOCI)
            row["ndcg10_adjudicated_collapsed"] = metrics.ndcg_at_k(c_rel, c_ranked, 10)
        if arm == "two_agent_positive" and report.exists():
            n1555 = find_assoc(run, "*n1555*.assoc.txt")
            p1 = find_assoc(run, "*Zm00001d028854*.assoc.txt")
            # formal_runs.tsv stores the first 16 hex digits of each sha256
            row["n1555_assoc_identical_to_single_agent"] = any(sha_file(p)[:16] in ref_n1555 for p in n1555)
            row["p1expr_assoc_identical_to_single_agent"] = any(sha_file(p)[:16] in ref_p1 for p in p1)
        rows.append(row)

df = pd.DataFrame(rows)
df.to_csv(HERE / "two_agent_runs.tsv", sep="\t", index=False)

anon = df[(df["arm"] == "two_agent_anonymous") & df["valid"]]
k1, k5, n = int(anon["target_top1"].sum()), int(anon["target_top5"].sum()), len(anon)
s1, s5, sn = int(single_anon["target_top1"].sum()), int(single_anon["target_top5"].sum()), len(single_anon)
post = anon[anon["post_fix"]]
summary = {
    "valid_runs": {a: VALID[a] for a in VALID}, "failed_runs": FAILED,
    "primary_anonymous": {
        "two_agent": {"n": n, "top1": k1, "top1_ci": metrics.exact_binomial_ci(k1, n),
                      "top5": k5, "top5_ci": metrics.exact_binomial_ci(k5, n),
                      "ranks": anon["target_rank"].tolist(), "members": anon["target_member"].tolist()},
        "single_agent": {"n": sn, "top1": s1, "top1_ci": metrics.exact_binomial_ci(s1, sn),
                         "top5": s5, "top5_ci": metrics.exact_binomial_ci(s5, sn),
                         "ranks": single_anon["target_rank"].tolist()},
        "difference_top1_newcombe": newcombe(k1, n, s1, sn), "difference_top5_newcombe": newcombe(k5, n, s5, sn),
        "post_fix_only": {"n": len(post), "top1": int(post["target_top1"].sum()), "top5": int(post["target_top5"].sum())},
    },
    "ndcg10_adjudicated": {
        "two_agent": {"median": float(statistics.median(anon["ndcg10_adjudicated"])),
                      "min": float(anon["ndcg10_adjudicated"].min()), "max": float(anon["ndcg10_adjudicated"].max()),
                      "collapsed_median": float(statistics.median(anon["ndcg10_adjudicated_collapsed"])),
                      "collapsed_min": float(anon["ndcg10_adjudicated_collapsed"].min()),
                      "collapsed_max": float(anon["ndcg10_adjudicated_collapsed"].max()),
                      "ungraded_genes_in_top10": sorted(set(" ".join(anon["ungraded_in_top10"].fillna("")).split()))},
    },
    "role_compliance": {"out_of_role_attempts_valid_runs": int(df[df["valid"]]["out_of_role_attempts"].sum()),
                        "out_of_role_executed_valid_runs": int(df[df["valid"]]["out_of_role_executed"].sum()),
                        "out_of_role_detail_valid_runs": df[df["valid"] & (df["out_of_role_attempts"] > 0)][
                            ["label", "arm", "out_of_role_detail"]].to_dict("records"),
                        "background_delegations_valid_runs": int(df[df["valid"]]["delegations_background"].sum())},
    "positive_control_reproduction": df[(df["arm"] == "two_agent_positive") & df["valid"]][
        ["label", "n1555_assoc_identical_to_single_agent", "p1expr_assoc_identical_to_single_agent"]].to_dict("records"),
    "cost_usd": {"valid_runs": round(float(df[df["valid"]]["cost_usd"].sum()), 2),
                 "failed_runs": round(float(df[~df["valid"]]["cost_usd"].sum()), 2),
                 "per_arm_median_valid": df[df["valid"]].groupby("arm")["cost_usd"].median().round(2).to_dict()},
    "integrity_issues_valid_runs": df[df["valid"]][["label", "arm", "integrity_issues", "harness_files_changed"]].to_dict("records"),
}
single_ndcg = pd.read_csv(HERE / "ndcg_per_run.tsv", sep="\t")
single_ndcg = single_ndcg[single_ndcg["arm"] == "blinded_anonymous"]
single_col = pd.read_csv(HERE / "ndcg_per_run_p1_collapsed.tsv", sep="\t")
single_col = single_col[single_col["arm"] == "blinded_anonymous"]
summary["ndcg10_adjudicated"]["single_agent"] = {
    "median": float(statistics.median(single_ndcg["ndcg10_adjudicated"])),
    "collapsed_median": float(statistics.median(single_col["ndcg10_adjudicated"]))}
(HERE / "two_agent_scores.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
print(json.dumps(summary, indent=1, ensure_ascii=False, default=str)[:6000])
print(df[["arm", "label", "valid", "status", "final_report", "wall_hours", "cost_usd", "out_of_role_attempts", "out_of_role_executed",
          "delegations_background", "subagents_stopped", "target_rank"]].to_string(index=False))
