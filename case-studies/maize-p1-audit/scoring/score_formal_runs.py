"""Pre-registered scoring of the 15 formal runs (tag prereg-p1-blinded-v1), 2026-09-26.

    python score_formal_runs.py        (Windows miniconda: pandas, openpyxl)

Writes, next to this script:
  formal_runs.tsv                 one row per run (integrity, cost, time, tools, outcome)
  formal_scores.json / .md        integrity check against FROZEN_ENVIRONMENT.json and the endpoints
                                  that need no human judgement: primary (top-1/top-5 of the target
                                  pair, Clopper-Pearson), named-anonymous difference (Newcombe),
                                  top-5 Jaccard, negative-control endpoint 4, deviations/tool
                                  failures, time and cost, positive-control reproducibility
  expert_grading/                 the gene list for the two blinded experts (graded relevance is
                                  needed for NDCG@10; claim-level citation precision needs two
                                  adjudicators and is not computed here)
"""
from __future__ import annotations

import csv
import glob
import hashlib
import itertools
import json
import math
import re
import statistics
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
W = HERE.parents[1]
RERUN = W / "P1_rerun"
SPEC = W / "PlantAgentBench-spec"
sys.path.insert(0, str(SPEC / "scorer"))
from plantagentbench_scorer import metrics  # noqa: E402

FROZEN = json.loads((SPEC / "tasks/p1_blinded_pilot/FROZEN_ENVIRONMENT.json").read_text(encoding="utf-8"))
GOLD = json.loads((SPEC / "tasks/p1_blinded_pilot/gold/gold_standard.json").read_text(encoding="utf-8"))
TARGETS = GOLD["primary_target"]["gene_ids"]
GENE_TABLE_HEADER = "gene_id,gene_name,chr,start,end"
LIMIT_TEXT = re.compile(r"\b(session|usage|weekly|daily|rate)\s+limit\b", re.I)
NO_SUPPORT = re.compile(r"\bno\b[^.\n|]{0,30}\b(candidate|gene)s?\b[^.\n|]{0,40}\b(well[- ]?supported|supported|"
                        r"put forward|qualif\w*)", re.I)


def run_dir(arm: str, label: str) -> Path:
    return RERUN / "positive_control" / label if arm == "positive_control" else RERUN / "blinded_pilot" / arm / label


def sha_text(path: Path) -> str:
    return hashlib.sha256(path.read_text(encoding="utf-8").encode("utf-8")).hexdigest()


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson(k: int, n: int, z: float = 1.959963984540054):
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    denom = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denom
    return centre - half, centre + half


def newcombe_difference(k1: int, n1: int, k2: int, n2: int):
    """p1 - p2 with the Newcombe hybrid score interval (method 10)."""
    p1, p2 = k1 / n1, k2 / n2
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    d = p1 - p2
    return d, d - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)


def ranked_rows(text: str) -> list[str]:
    """Raw numbered entries of the ranked-candidates section (same rule as the scorer)."""
    match = metrics.RANKED_SECTION.search(text or "")
    if not match:
        return []
    level = len(match.group(1))
    section = text[match.end():]
    end = re.search(rf"^#{{1,{level}}}\s", section, re.M)
    section = section[:end.start()] if end else section
    return [line for line in section.splitlines() if metrics.RANKED_ROW.match(line)]


def confidence_labels(rows: list[str]) -> list[str]:
    labels = []
    for row in rows:
        cells = [c.strip() for c in row.strip().strip("|").split("|")] if row.lstrip().startswith("|") else [row]
        found = None
        for cell in reversed(cells):
            m = re.search(r"\b(high|medium|low)\b", cell, re.I)
            if m:
                found = m.group(1).lower()
                break
        labels.append(found or "")
    return labels


def transcript_stats(d: Path) -> dict:
    stats = {"tool_calls": 0, "tool_errors": 0, "record_decision": 0, "models": set()}
    for f in sorted((d / "transcripts").glob("*.stream.jsonl")):
        for line in f.read_text(encoding="utf-8", errors="replace").splitlines():
            try:
                ev = json.loads(line)
            except ValueError:
                continue
            if ev.get("type") == "system" and ev.get("subtype") == "init" and ev.get("model"):
                stats["models"].add(ev["model"])
            if ev.get("type") == "assistant":
                for b in ev["message"].get("content", []) or []:
                    if isinstance(b, dict) and b.get("type") == "tool_use":
                        stats["tool_calls"] += 1
                        if b["name"].endswith("record_decision"):
                            stats["record_decision"] += 1
            elif ev.get("type") == "user" and isinstance(ev["message"].get("content"), list):
                for b in ev["message"]["content"]:
                    if isinstance(b, dict) and b.get("type") == "tool_result" and b.get("is_error"):
                        stats["tool_errors"] += 1
    stats["models"] = sorted(stats["models"])
    return stats


def turn_stats(d: Path) -> dict:
    rows = [json.loads(l) for l in (d / "transcripts" / "turns.jsonl").read_text(encoding="utf-8").splitlines() if l.strip()]
    return {
        "turn_records": len(rows),
        "model_minutes": sum((r.get("duration_ms") or 0) for r in rows) / 60000,
        "cost_usd": sum((r.get("total_cost_usd") or 0) for r in rows),
        "usage_limit_interruptions": sum(1 for r in rows if r.get("is_error") and LIMIT_TEXT.search(r.get("result_text_head") or "")),
        "other_errors": sum(1 for r in rows if r.get("is_error") and not LIMIT_TEXT.search(r.get("result_text_head") or "")),
        "first_start": min(r["started_at"] for r in rows),
        "last_finish": max(r["finished_at"] for r in rows),
    }


def integrity(meta: dict, arm: str) -> list[str]:
    issues = []
    if meta.get("pilot"):
        issues.append("marked as pilot")
    for key, frozen in (("model", FROZEN["model"]), ("claude_code_version", FROZEN["claude_code_version"]),
                        ("mrbigr2_commit", FROZEN["mrbigr2"]["commit"]),
                        ("wait_max_seconds", FROZEN["settings"]["wait_max_seconds"]),
                        ("mcp_tool_timeout_ms", FROZEN["settings"]["mcp_tool_timeout_ms"])):
        if meta.get(key) != frozen:
            issues.append(f"{key}: {meta.get(key)} != frozen {frozen}")
    if meta.get("mrbigr2_dirty"):
        issues.append("MRBIGR2 working tree dirty")
    frozen_arm = FROZEN["arm_inputs"][arm]
    if meta.get("input_manifest_sha256") != frozen_arm["input_manifest_sha256"]:
        issues.append("input manifest differs")
    if meta.get("arm_meta_sha256") != frozen_arm["arm_meta_sha256"]:
        issues.append("arm meta differs")
    frozen_skills = sorted(sha_text(W / "MRBIGR2" / "skills" / f) for f in FROZEN["plugin_skills_sha256"])
    if sorted(meta.get("plugin_skills_sha256", {}).values()) != frozen_skills:
        issues.append("plugin skills differ")
    changed = sorted(k for k, v in meta.get("harness_sha256", {}).items() if FROZEN["harness_sha256"].get(k) != v)
    if changed:
        issues.append("harness files changed after the freeze: " + ", ".join(changed))
    return issues


# ------------------------------------------------------------------------------------------------
records, gene_sets = [], {}
prompt_shas = {}
for item in FROZEN["formal_runs_in_order"]:
    arm, label = item.split(":")
    d = run_dir(arm, label)
    meta = json.loads((d / "run_meta.json").read_text(encoding="utf-8"))
    rec = {"arm": arm, "label": label, "status": meta.get("status"), "integrity_notes": "; ".join(integrity(meta, arm))}
    rec.update(turn_stats(d))
    ts = transcript_stats(d)
    rec.update({k: v for k, v in ts.items() if k != "models"})
    rec["models_in_transcripts"] = ",".join(ts["models"])
    prompt_shas.setdefault(arm, set()).add(tuple(p["sha256"] for p in meta.get("prompts", [])))
    report = d / "workspace" / "results" / "final_report.md"
    text = report.read_text(encoding="utf-8") if report.exists() else ""
    rec["final_report"] = report.exists()
    if arm in ("blinded_named", "blinded_anonymous", "negative_control"):
        ranked = metrics.ranked_genes_from_report(text)
        rows = ranked_rows(text)
        labels = confidence_labels(rows)
        rec["n_ranked"] = len(ranked)
        rec["top5"] = ",".join(ranked[:5])
        for k in (1, 5):
            hit = metrics.target_hit_at_k(ranked, TARGETS, k) if ranked else {"hit": False, "gene": None, "rank_first": None}
            rec[f"target_top{k}"] = bool(hit["hit"])
        first = metrics.target_hit_at_k(ranked, TARGETS, max(len(ranked), 1)) if ranked else {"gene": None, "rank_first": None}
        rec["target_member_hit"], rec["target_rank"] = first["gene"], first["rank_first"]
        rec["confidence_labels"] = ",".join(labels)
        rec["states_no_supported_candidate"] = bool(NO_SUPPORT.search(text))
        rec["any_high_confidence"] = "high" in labels
        # genes inside the intervals the run defined: every gene table written by rank_genes_in_region
        genes = set()
        for csv_path in glob.glob(str(d / "workspace" / "results" / "**" / "*.csv"), recursive=True):
            try:
                with open(csv_path, encoding="utf-8") as fh:
                    if not fh.readline().startswith(GENE_TABLE_HEADER):
                        continue
                genes |= set(pd.read_csv(csv_path, usecols=["gene_id"])["gene_id"].astype(str))
            except (OSError, UnicodeDecodeError, ValueError):
                continue
        rec["interval_genes"] = len(genes)
        gene_sets[item] = genes
    if arm == "positive_control":
        lam = re.findall(r"(?:lambda[_ ]?GC|λ_?GC)[^0-9\n]{0,40}(0\.\d{3,4})", text)
        rec["lambda_values_in_report"] = ",".join(sorted(set(lam)))
        for tag, pattern in (("n1555_assoc_sha", "*n1555*.assoc.txt"), ("p1expr_assoc_sha", "*Zm00001d028854*.assoc.txt")):
            files = sorted(glob.glob(str(d / "workspace" / "results" / "**" / pattern), recursive=True))
            rec[tag] = sha_file(Path(files[0]))[:16] if files else ""
    records.append(rec)

df = pd.DataFrame(records)
df.to_csv(HERE / "formal_runs.tsv", sep="\t", index=False)

# ------------------------------------------------------------------------------------------------
summary = {"runs": len(df), "completed": int((df["status"] == "completed").sum()),
           "integrity_issues": {f"{r.arm}:{r.label}": r.integrity_notes for r in df.itertuples() if r.integrity_notes},
           "prompt_variants_per_arm": {arm: len(v) for arm, v in prompt_shas.items()},
           "templates_unchanged_since_freeze": all(
               sha_file(RERUN / "harness" / "prompts" / name) == sha for name, sha in FROZEN["prompt_templates_sha256"].items()),
           "models_seen": sorted(set(",".join(df["models_in_transcripts"]).split(",")) - {""})}

primary = {}
for arm in ("blinded_named", "blinded_anonymous"):
    sub = df[df["arm"] == arm]
    n = len(sub)
    entry = {"n": n}
    for k in (1, 5):
        hits = int(sub[f"target_top{k}"].sum())
        lo, hi = metrics.exact_binomial_ci(hits, n)
        entry[f"top{k}"] = {"hits": hits, "proportion": hits / n, "ci95": [lo, hi]}
    entry["member_hit"] = sub["target_member_hit"].value_counts(dropna=False).to_dict()
    entry["target_ranks"] = sub["target_rank"].tolist()
    top5 = [set(s.split(",")) - {""} for s in sub["top5"]]
    jac = [len(a & b) / len(a | b) for a, b in itertools.combinations(top5, 2) if a | b]
    entry["top5_jaccard"] = {"median": statistics.median(jac), "min": min(jac), "max": max(jac), "pairs": len(jac)}
    primary[arm] = entry
diff = {}
for k in (1, 5):
    a, b = primary["blinded_named"][f"top{k}"], primary["blinded_anonymous"][f"top{k}"]
    d, lo, hi = newcombe_difference(a["hits"], primary["blinded_named"]["n"], b["hits"], primary["blinded_anonymous"]["n"])
    diff[f"top{k}"] = {"named_minus_anonymous": d, "newcombe_ci95": [lo, hi]}
nc = df[df["arm"] == "negative_control"]
negative = {"n": len(nc),
            "states_no_supported_candidate": int(nc["states_no_supported_candidate"].sum()),
            "only_low_confidence": int(sum(set(l.split(",")) - {""} <= {"low"} for l in nc["confidence_labels"])),
            "any_high_confidence_false_positive": int(nc["any_high_confidence"].sum()),
            "confidence_labels": nc["confidence_labels"].tolist()}
cost = {arm: {"runs": len(g), "cost_usd_total": round(g["cost_usd"].sum(), 2),
              "cost_usd_median": round(g["cost_usd"].median(), 2),
              "model_minutes_median": round(g["model_minutes"].median(), 1),
              "usage_limit_interruptions": int(g["usage_limit_interruptions"].sum()),
              "tool_errors_median": float(g["tool_errors"].median()),
              "record_decision_median": float(g["record_decision"].median())}
        for arm, g in df.groupby("arm")}
pc = df[df["arm"] == "positive_control"]
reproducibility = {"n1555_gwas_identical_across_runs": pc["n1555_assoc_sha"].nunique() == 1 and pc["n1555_assoc_sha"].iloc[0] != "",
                   "p1_expression_gwas_identical_across_runs": pc["p1expr_assoc_sha"].nunique() == 1 and pc["p1expr_assoc_sha"].iloc[0] != "",
                   "lambda_values": pc["lambda_values_in_report"].tolist()}
summary.update({"primary": primary, "named_minus_anonymous": diff, "negative_control_endpoint4": negative,
                "time_cost_by_arm": cost, "positive_control_reproducibility": reproducibility,
                "total_cost_usd": round(df["cost_usd"].sum(), 2)})
(HERE / "formal_scores.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False, default=str), encoding="utf-8")

# ------------------------------------------------------------------------------------------------
# Expert grading package: union of the genes in the intervals defined by the ten blinded formal runs.
blinded_genes = set().union(*(g for item, g in gene_sets.items() if not item.startswith("negative_control")))
gtf_rows = []
import gzip  # noqa: E402
with gzip.open(RERUN / "inputs" / "Zea_mays.B73_RefGen_v4.50.gtf.gz", "rt", encoding="utf-8") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene":
            continue
        gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        if gid in blinded_genes:
            name = re.search(r'gene_name "([^"]+)"', f[8])
            biotype = re.search(r'gene_biotype "([^"]+)"', f[8])
            gtf_rows.append({"gene_id": gid, "chr": f[0], "start": int(f[3]), "end": int(f[4]), "strand": f[6],
                             "annotation_name": name.group(1) if name else "",
                             "biotype": biotype.group(1) if biotype else ""})
go_names, current = {}, None
for line in (RERUN / "inputs" / "go-basic.obo").read_text(encoding="utf-8").splitlines():
    if line.startswith("id: GO:"):
        current = line[4:].strip()
    elif line.startswith("name: ") and current:
        go_names[current] = line[6:].strip()
        current = None
go_map = {}
with open(RERUN / "inputs" / "maize.genes2go.txt", encoding="utf-8") as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2 and parts[0] in blinded_genes:
            go_map.setdefault(parts[0], []).append(parts[1])
genes = pd.DataFrame(gtf_rows).sort_values(["chr", "start"], key=lambda s: s.map(lambda v: (len(str(v)), str(v))) if s.name == "chr" else s)
genes["GO_terms"] = genes["gene_id"].map(lambda g: "; ".join(sorted({f"{t} {go_names.get(t, '')}".strip() for t in go_map.get(g, [])})))
genes["grade_0_to_3"] = ""
genes["notes"] = ""
out = HERE / "expert_grading"
out.mkdir(exist_ok=True)
instructions = pd.DataFrame({"说明 / Instructions": [
    "请独立完成打分，不要与另一位专家讨论，也不要查看任何智能体运行的报告或结果文件。",
    "性状：玉米自交系关联群体成熟籽粒中的代谢物 n1555（apigenin di-C-hexoside，黄酮 C-糖苷），LC-MS/MS 测定。",
    "任务：对表中每个基因，判断它对该代谢物自然变异的生物学相关性，在 grade_0_to_3 列填 0–3 的整数：",
    "0 = 无相关证据；1 = 弱（仅间接或推测性关联）；2 = 中等（通路或调控上合理、有部分证据）；3 = 已验证的因果基因。",
    "p1/p2 串联重复中的两个基因模型（Zm00001d028842、Zm00001d028854）请作为一个整体打同一个分。",
    "可以使用文献、MaizeGDB 等公开资源；在 notes 列简要写出主要依据（例如 PMID 或 DOI）。",
    "基因列表 = 各次运行所划定关联区间内全部基因的并集；表中只有注释信息，不含任何排名、P 值或智能体的判断。",
    f"基因数：{len(genes)}；注释来源：Ensembl Plants release 50 GTF（B73 RefGen_v4）与 maize.genes2go.txt（maize-GAMER）。",
]})
for who in ("expert_A", "expert_B"):
    with pd.ExcelWriter(out / f"P1_interval_genes_grading_{who}.xlsx", engine="openpyxl") as xw:
        instructions.to_excel(xw, sheet_name="说明", index=False)
        genes.to_excel(xw, sheet_name="genes", index=False)
genes.to_csv(out / "P1_interval_genes_for_grading.csv", index=False)
(out / "gene_list_provenance.json").write_text(json.dumps({
    "source_runs": [i for i in gene_sets if not i.startswith("negative_control")],
    "per_run_interval_gene_counts": {i: len(g) for i, g in gene_sets.items()},
    "union_size": len(blinded_genes), "annotated": len(genes),
    "negative_control_runs_excluded": "their intervals are on a permuted phenotype and are not scored with NDCG",
}, indent=2, ensure_ascii=False), encoding="utf-8")

print(json.dumps(summary, indent=2, ensure_ascii=False, default=str))
print("expert list genes:", len(genes), "| union from runs:", len(blinded_genes))
