"""Worked capability-gate assignment for the maize p1 positive control (Supplementary Note 1).

    python worked_gate_assignment.py   -> worked_gate_assignment.json, worked_gate_assignment.md

Read-only: uses the six valid positive-control runs (three single-agent, three knowledge agent + skill
agent), the published MRBIGR reference tables and the PlantAgentBench v0.1 reference scorer
(PlantAgentBench-spec/scorer). Nothing is re-run.

Declared outputs. The positive-control task card asks for rerun reproducibility of "declared outputs"
but does not list them. For this illustration we declare, after the runs, the two association scans
(n1555 and p1 expression), the only outputs produced with identical, investigator-specified settings in
all six runs. The MR table is compared numerically where a run produced one.

Reference outputs. MRBIGR results for the same data (Xu et al., 2025a): the gene-QTL table
(genes.region_gwas_qtl_res.csv, MRBIGR_data release 20241019) for the reference p1-expression locus, and
the gene-to-metabolite MR table used for the submitted Figure 4 (g2m.MR.csv, 22 May 2024) for effect sizes.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RERUN = HERE.parent
W = RERUN.parent
sys.path.insert(0, str(W / "PlantAgentBench-spec" / "scorer"))
from plantagentbench_scorer import gates, metrics  # noqa: E402

MRBIGR_DATA = Path("E:/工作项目/wanglab/MRBIGR_data")
REF_MR = MRBIGR_DATA / "g2m.MR.csv"
REF_QTL = MRBIGR_DATA / "MRBIGR_data.20241019" / "genes.region_gwas_qtl_res.csv"
METABOLITES = RERUN / "inputs" / "102_metabolites.E3_log2.normalized_phe.csv"
INSTRUMENT = "chr1.s_48424403"
P1 = "Zm00001d028854"

RUNS = [
    ("single agent", "formal01", RERUN / "positive_control" / "formal01"),
    ("single agent", "formal02", RERUN / "positive_control" / "formal02"),
    ("single agent", "formal03", RERUN / "positive_control" / "formal03"),
    ("knowledge agent + skill agent", "formal01", RERUN / "two_agent" / "positive_control" / "formal01"),
    ("knowledge agent + skill agent", "formal02", RERUN / "two_agent" / "positive_control" / "formal02"),
    ("knowledge agent + skill agent", "formal04", RERUN / "two_agent" / "positive_control" / "formal04"),
]
EXCLUDE = ("reverse", "rev_", "perm", "sensitivity", "probe")


def find_one(run: Path, pattern: str, must: str) -> Path | None:
    hits = [p for p in (run / "workspace").rglob(pattern)
            if must.lower() in p.as_posix().lower() and not any(x in p.as_posix().lower() for x in EXCLUDE)]
    hits.sort(key=lambda p: len(p.as_posix()))
    return hits[0] if hits else None


def metabolite_mr_table(run: Path) -> Path | None:
    hits = [p for p in (run / "workspace").rglob("*single_mr.csv")
            if "metab" in p.as_posix().lower() and not any(x in p.as_posix().lower() for x in EXCLUDE)]
    hits.sort(key=lambda p: len(p.as_posix()))
    return hits[0] if hits else None


def lead_snp(assoc: Path) -> dict:
    df = pd.read_csv(assoc, sep="\t", usecols=["chr", "rs", "ps", "p_wald"])
    row = df.loc[df["p_wald"].idxmin()]
    return {"snp": row["rs"], "chrom": str(row["chr"]), "pos": int(row["ps"]), "p": float(row["p_wald"])}


def provenance_completeness(run: Path) -> dict:
    required = ("tool", "arguments", "started_at", "finished_at", "status")
    calls = [json.loads(line) for line in (run / "provenance" / "tool_calls.jsonl").read_text(encoding="utf-8").splitlines()
             if line.strip()]
    complete, file_refs, fingerprinted = 0, 0, 0
    for c in calls:
        ok = all(c.get(k) not in (None, "") for k in required) and isinstance(c.get("arguments"), dict)
        for f in (c.get("files_in_arguments") or []) + (c.get("files_in_result") or []):
            if f.get("type") == "file":
                file_refs += 1
                if f.get("sha256"):
                    fingerprinted += 1
                else:
                    ok = False
        complete += ok
    prov = run / "provenance"
    return {"tool_calls": len(calls), "complete_calls": complete,
            "completeness": complete / len(calls) if calls else math.nan,
            "file_references": file_refs, "file_references_with_sha256": fingerprinted,
            "run_manifest": (prov / "run_manifest.json").exists(),
            "ro_crate": (prov / "ro-crate-metadata.json").exists()}


def main():
    metabolites = [c for c in pd.read_csv(METABOLITES, index_col=0, nrows=1).columns]
    ref = pd.read_csv(REF_MR)
    ref = ref[(ref["mTrait"] == P1) & (ref["snp"] == INSTRUMENT) & ref["pTrait"].isin(metabolites)]
    ref = ref.set_index("pTrait")["effect"]
    qtl = pd.read_csv(REF_QTL)
    q = qtl[qtl["phe_name"] == P1].iloc[0]
    ref_locus = {"lead": q["SNP"], "chrom": str(q["CHR"]), "start": int(q["qtl_start"]), "end": int(q["qtl_end"])}

    runs, manifests = [], []
    for arm, label, run in RUNS:
        n1555 = find_one(run, "*.assoc.txt", "n1555")
        p1 = find_one(run, f"*{P1}*.assoc.txt", P1)
        mr_path = metabolite_mr_table(run)
        entry = {"arm": arm, "run": label, "n1555_assoc": str(n1555.relative_to(run)) if n1555 else None,
                 "p1_assoc": str(p1.relative_to(run)) if p1 else None,
                 "n1555_sha256": metrics.sha256_file(n1555) if n1555 else None,
                 "p1_sha256": metrics.sha256_file(p1) if p1 else None,
                 "mr_table": str(mr_path.relative_to(run)) if mr_path else None,
                 "provenance": provenance_completeness(run)}
        entry["p1_lead"] = lead_snp(p1) if p1 else None
        if mr_path is not None:
            mr = pd.read_csv(mr_path)
            mr = mr[(mr["instrument"] == INSTRUMENT) & mr["outcome"].isin(metabolites)].set_index("outcome")["b_xy"]
            entry["_mr"] = mr
        runs.append(entry)
        manifests.append({k: v for k, v in (("n1555_gwas", entry["n1555_sha256"]),
                                            ("p1_expression_gwas", entry["p1_sha256"])) if v})

    rerun = metrics.rerun_reproducibility(manifests)
    illustrated = runs[0]
    shared = illustrated["_mr"].index.intersection(ref.index)
    x, y = illustrated["_mr"].loc[shared].values, ref.loc[shared].values
    ccc = metrics.lins_ccc(x, y)
    agreement = {
        "metabolites_compared": int(len(shared)),
        "lins_ccc": ccc, "pearson_r": float(np.corrcoef(x, y)[0, 1]),
        "mean_bias": metrics.mean_bias(x, y), "sign_concordance": metrics.sign_concordance(x, y),
        "slope_through_origin": float(np.sum(x * y) / np.sum(x * x)),
        # MR estimate = b_zy / b_zx; with identical b_zy, the reference b_zx = agent b_zx * slope(agent on reference)
        "agent_b_zx": float(pd.read_csv(RUNS[0][2] / illustrated["mr_table"]).query("instrument == @INSTRUMENT")["b_zx"].iloc[0]),
        "reference_locus": ref_locus,
        "ld_aware_locus_recall": metrics.ld_aware_locus_recall([ref_locus], [illustrated["p1_lead"]]),
    }
    agreement["implied_reference_b_zx"] = agreement["agent_b_zx"] / agreement["slope_through_origin"]
    # MR estimates reproduced across runs that produced the table (numerical, not byte, comparison)
    mr_runs = [r for r in runs if "_mr" in r]
    base = mr_runs[0]["_mr"]
    mr_rerun = {f"{r['arm']} {r['run']}": float(np.max(np.abs(r["_mr"].reindex(base.index).values - base.values)))
                for r in mr_runs[1:]}
    prov_values = [r["provenance"]["completeness"] for r in runs]
    reference_agreement = min(agreement["lins_ccc"], agreement["ld_aware_locus_recall"])
    evidence = {
        "L1": {"citation_precision": None, "identifier_resolution_accuracy": None, "n_claims": None},
        "L2": {"rerun_reproducibility": rerun, "fault_detection_rate": None,
               "reference_agreement": reference_agreement, "provenance_completeness": min(prov_values)},
        "L3": {}, "L4": {},
    }
    profile = gates.capability_profile(evidence)
    th = gates.DEFAULT_THRESHOLDS["L2"]
    criteria = {k: {"value": v, "threshold": th[k], "meets_threshold": (v >= th[k]) if v is not None else None}
                for k, v in evidence["L2"].items()}
    out = {
        "task": "p1_positive_control (illustrative)", "scorer": "PlantAgentBench-spec/scorer v0.1",
        "declared_outputs": ["n1555 association scan", "p1-expression association scan"],
        "runs": [{k: v for k, v in r.items() if k != "_mr"} for r in runs],
        "rerun_reproducibility": rerun,
        "mr_estimates_max_abs_difference_vs_first_run": mr_runs[0]["arm"] + " " + mr_runs[0]["run"],
        "mr_rerun_max_abs_difference": mr_rerun,
        "reference_agreement": agreement,
        "evidence": evidence, "l2_criteria": criteria, "profile": profile,
    }
    (HERE / "worked_gate_assignment.json").write_text(json.dumps(out, indent=2, ensure_ascii=False, default=str),
                                                      encoding="utf-8")
    lines = ["# Worked gate assignment: maize p1 positive control", "",
             f"Rerun reproducibility (2 declared outputs x {len(runs)} runs): {rerun:.2f}",
             f"MR estimates at {INSTRUMENT}, max |difference| from {mr_runs[0]['arm']} {mr_runs[0]['run']}: "
             + "; ".join(f"{k} {v:.2g}" for k, v in mr_rerun.items()),
             f"Reference agreement ({illustrated['arm']} {illustrated['run']} vs MRBIGR, {len(shared)} metabolites): "
             f"Lin's CCC {ccc:.3f}, Pearson r {agreement['pearson_r']:.4f}, mean bias {agreement['mean_bias']:.3f}, "
             f"sign concordance {agreement['sign_concordance']:.2f}, slope {agreement['slope_through_origin']:.3f}; "
             f"LD-aware locus recall {agreement['ld_aware_locus_recall']:.2f}",
             "Provenance completeness per run: " + ", ".join(f"{r['arm']} {r['run']} {r['provenance']['completeness']:.3f} "
                                                            f"({r['provenance']['complete_calls']}/{r['provenance']['tool_calls']})"
                                                            for r in runs),
             "", "| Gate | Status | Reasons |", "|---|---|---|"]
    for g, res in profile.items():
        lines.append(f"| {g} | {res['status']} | {'; '.join(res['reasons'])} |")
    (HERE / "worked_gate_assignment.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
