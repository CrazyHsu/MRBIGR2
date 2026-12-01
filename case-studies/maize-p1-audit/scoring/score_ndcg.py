"""Secondary endpoint 1: NDCG@10 against graded relevance from the two independent LLM graders.

    python score_ndcg.py     (after llm_graders/grader_A/grades.csv, grader_B/grades.csv and
                              adjudicator/adjudicated_grades.csv exist)

Graders: two Claude Opus 5.5 subagents, each blind to the run outputs and to the other grader
(DEVIATIONS.md, 2026-09-26: they replace the pre-registered human experts). The pre-registered
"disagreements resolved by discussion" step is replaced by a third Claude Opus 5.5 subagent, the
adjudicator, which saw only the two graders' grades, rationales and references and set a final grade
for the 25 genes that either grader graded above 0; the 453 genes both graded 0 keep 0 (DEVIATIONS.md,
2026-09-27). This script reports:
  - agreement: Cohen's kappa with linear and quadratic weights, and the confusion matrix;
  - adjudication: final grade counts and the changes against each grader;
  - NDCG@10 for every blinded formal run, with relevance from the adjudicated grades (the resolved
    grades) and, since both grades are kept as pre-registered, from grader A, grader B and their mean;
    per arm, the median and range, as pre-registered.
Genes in a ranked list but absent from the graded list count as relevance 0.
Output: ndcg_scores.json and ndcg_per_run.tsv next to this script.
"""
import json
import statistics
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
W = HERE.parents[1]
sys.path.insert(0, str(W / "PlantAgentBench-spec" / "scorer"))
from plantagentbench_scorer import metrics  # noqa: E402

grades = {}
for g in ("A", "B"):
    df = pd.read_csv(HERE / "llm_graders" / f"grader_{g}" / "grades.csv", dtype={"gene_id": str})
    df["grade"] = pd.to_numeric(df["grade"], errors="raise").astype(int)
    assert df["gene_id"].is_unique and df["grade"].between(0, 3).all(), f"grader {g}: invalid grades"
    grades[g] = df.set_index("gene_id")["grade"]
genes = pd.read_csv(HERE / "llm_graders" / "grader_A" / "input_genes.csv", usecols=["gene_id"])["gene_id"]
missing = {g: sorted(set(genes) - set(s.index)) for g, s in grades.items()}
assert not any(missing.values()), f"ungraded genes: {missing}"
a = grades["A"].reindex(genes).to_numpy()
b = grades["B"].reindex(genes).to_numpy()


def weighted_kappa(x, y, k=4, power=1):
    observed = np.zeros((k, k))
    for i, j in zip(x, y):
        observed[i, j] += 1
    observed /= observed.sum()
    expected = np.outer(observed.sum(1), observed.sum(0))
    weights = np.abs(np.subtract.outer(np.arange(k), np.arange(k))) ** power / (k - 1) ** power
    return 1 - (weights * observed).sum() / (weights * expected).sum()


confusion = pd.crosstab(pd.Series(a, name="grader_A"), pd.Series(b, name="grader_B"))
agreement = {
    "n_genes": int(len(genes)),
    "exact_agreement": float((a == b).mean()),
    "kappa_linear": float(weighted_kappa(a, b, power=1)),
    "kappa_quadratic": float(weighted_kappa(a, b, power=2)),
    "confusion_matrix": {int(i): {int(j): int(v) for j, v in row.items()} for i, row in confusion.iterrows()},
    "grade_counts": {g: {int(k): int(v) for k, v in s.value_counts().sort_index().items()} for g, s in grades.items()},
    "disagreements": [{"gene_id": gid, "grader_A": int(x), "grader_B": int(y)}
                      for gid, x, y in zip(genes, a, b) if x != y],
}
adj = pd.read_csv(HERE / "llm_graders" / "adjudicator" / "adjudicated_grades.csv", dtype={"gene_id": str})
adj["final_grade"] = pd.to_numeric(adj["final_grade"], errors="raise").astype(int)
adj = adj.set_index("gene_id")["final_grade"]
to_adjudicate = {gid for gid, x, y in zip(genes, a, b) if max(x, y) > 0}
assert adj.index.is_unique and set(adj.index) == to_adjudicate and adj.between(0, 3).all(), "adjudicated grades"
final = pd.Series(0, index=genes.to_numpy()).astype(int)
final[adj.index] = adj
f = final.to_numpy()
adjudication = {
    "n_adjudicated": int(len(adj)),
    "final_grade_counts_adjudicated": {int(k): int(v) for k, v in adj.value_counts().sort_index().items()},
    "final_grade_counts_all": {int(k): int(v) for k, v in final.value_counts().sort_index().items()},
    "changed_vs_A": [{"gene_id": gid, "grader_A": int(x), "final": int(z)} for gid, x, z in zip(genes, a, f) if x != z],
    "changed_vs_B": [{"gene_id": gid, "grader_B": int(y), "final": int(z)} for gid, y, z in zip(genes, b, f) if y != z],
}
relevance = {
    "adjudicated": dict(zip(genes, f.astype(float))),
    "grader_A": dict(zip(genes, a.astype(float))),
    "grader_B": dict(zip(genes, b.astype(float))),
    "mean": dict(zip(genes, (a + b) / 2.0)),
}

runs = pd.read_csv(HERE / "formal_runs.tsv", sep="\t")
rows = []
for r in runs[runs["arm"].isin(["blinded_named", "blinded_anonymous"])].itertuples():
    report = W / "P1_rerun" / "blinded_pilot" / r.arm / r.label / "workspace" / "results" / "final_report.md"
    ranked = metrics.ranked_genes_from_report(report.read_text(encoding="utf-8"))
    row = {"arm": r.arm, "label": r.label, "n_ranked": len(ranked),
           "ungraded_in_top10": sum(1 for gid in ranked[:10] if gid not in relevance["mean"])}
    for name, rel in relevance.items():
        row[f"ndcg10_{name}"] = metrics.ndcg_at_k(rel, ranked, 10)
    rows.append(row)
per_run = pd.DataFrame(rows).sort_values(["arm", "label"])
per_run.to_csv(HERE / "ndcg_per_run.tsv", sep="\t", index=False)
by_arm = {}
for arm, g in per_run.groupby("arm"):
    by_arm[arm] = {name: {"median": float(statistics.median(g[f"ndcg10_{name}"])),
                          "min": float(g[f"ndcg10_{name}"].min()), "max": float(g[f"ndcg10_{name}"].max())}
                   for name in relevance}
out = {"graders": "two independent LLM graders (Claude Opus 5.5), blind to run outputs; see DEVIATIONS.md 2026-09-26",
       "adjudicator": "a third LLM (Claude Opus 5.5) set final grades for the genes either grader graded above 0; "
                      "see DEVIATIONS.md 2026-09-27",
       "agreement": agreement, "adjudication": adjudication, "ndcg10_by_arm": by_arm}
(HERE / "ndcg_scores.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps({k: v for k, v in out.items()}, indent=2, ensure_ascii=False)[:4000])
print(per_run.to_string(index=False))

# --- Post hoc sensitivity (not pre-registered): collapse the p1 tandem array into one locus ---------
# Graded relevance at gene-model level counts every P1-type copy as a separate relevant item, so a list
# that names one copy is penalised for "missing" the others. Here the five P1-type models count as one
# item with the highest grade the relevance source gave any of them; the first copy in a ranked list
# takes that item's place and later copies are dropped (metrics.collapse_loci, SPEC.md section 5).
# This is the adjudicator's recommendation (adjudicator/summary.md: count the array once; naming any
# member earns the unit's grade).
LOCI = {"p1_cluster": ["Zm00001d028842", "Zm00001d028845", "Zm00001d028849", "Zm00001d028850",
                       "Zm00001d028854"]}

rows = []
for r in runs[runs["arm"].isin(["blinded_named", "blinded_anonymous"])].itertuples():
    report = W / "P1_rerun" / "blinded_pilot" / r.arm / r.label / "workspace" / "results" / "final_report.md"
    ranked = metrics.ranked_genes_from_report(report.read_text(encoding="utf-8"))
    row = {"arm": r.arm, "label": r.label}
    for name, rel in relevance.items():
        c_rel, c_ranked, _ = metrics.collapse_loci(rel, ranked, LOCI)
        row[f"ndcg10_{name}"] = metrics.ndcg_at_k(c_rel, c_ranked, 10)
    rows.append(row)
collapsed = pd.DataFrame(rows).sort_values(["arm", "label"])
collapsed.to_csv(HERE / "ndcg_per_run_p1_collapsed.tsv", sep="\t", index=False)
out["ndcg10_by_arm_p1_collapsed_posthoc"] = {
    arm: {name: {"median": float(statistics.median(g[f"ndcg10_{name}"])), "min": float(g[f"ndcg10_{name}"].min()),
                 "max": float(g[f"ndcg10_{name}"].max())} for name in relevance}
    for arm, g in collapsed.groupby("arm")}
(HERE / "ndcg_scores.json").write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
print("--- agreement:", json.dumps({k: agreement[k] for k in ("n_genes", "exact_agreement", "kappa_linear",
                                                          "kappa_quadratic", "grade_counts", "confusion_matrix")}))
print("--- n disagreements:", len(agreement["disagreements"]))
print("--- p1-collapsed (post hoc):")
print(collapsed.to_string(index=False))
print(json.dumps(out["ndcg10_by_arm_p1_collapsed_posthoc"], indent=1))
