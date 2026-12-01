"""Supplementary Data 1: source data for Figure 4 and Supplementary Figure S1, and the result tables of the
positive control and the blinded pilot (read-only assembly of existing files).

    python build_supplementary_data1.py   -> manuscript/revision_docx/Supplementary_Data_1.xlsx
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

HERE = Path(__file__).resolve().parent
RERUN = HERE.parent
W = RERUN.parent
SRC = W / "figures" / "revision_20261011" / "source_data"
PC = RERUN / "positive_control" / "formal01" / "workspace" / "results"
OUT = W / "manuscript" / "revision_docx" / "Supplementary_Data_1.xlsx"
sys.path.insert(0, str(W / "PlantAgentBench-spec" / "scorer"))
from plantagentbench_scorer import metrics  # noqa: E402

BLINDED = ([("single agent, named", RERUN / "blinded_pilot" / "blinded_named" / f"formal0{i}") for i in range(1, 6)]
           + [("single agent, anonymous", RERUN / "blinded_pilot" / "blinded_anonymous" / f"formal0{i}")
              for i in range(1, 6)]
           + [("negative control (permuted phenotype)", RERUN / "blinded_pilot" / "negative_control" / f"formal0{i}")
              for i in (1, 2)]
           + [("knowledge agent + skill agent, anonymous", RERUN / "two_agent" / "blinded_anonymous" / f"formal0{i}")
              for i in (1, 6, 7, 8, 9)])


def ranked_lists() -> pd.DataFrame:
    rows = []
    for arm, run in BLINDED:
        rep = run / "workspace" / "results" / "final_report.md"
        ranked = metrics.ranked_genes_from_report(rep.read_text(encoding="utf-8")) if rep.exists() else []
        for i, g in enumerate(ranked, start=1):
            rows.append({"arm": arm, "run": run.name, "rank": i, "gene_model": g})
        if not ranked:
            rows.append({"arm": arm, "run": run.name, "rank": None, "gene_model": "(no parsable ranked list)"})
    return pd.DataFrame(rows)


def main():
    readme = [
        ("Fig4A_tool_calls, Fig4A_decisions", "Trajectory of positive-control run formal01 (Figure 4A)."),
        ("Fig4BC_single_agent, Fig4BC_two_agent", "Per-run target rank, model time and cost (Figure 4B, C)."),
        ("Fig4D_evidence_chains", "Evidence chain from P1 to n1555 in the three knowledge agent + skill agent "
                                  "positive-control runs (Figure 4D)."),
        ("S1A_manhattan, S1B_qq", "Points plotted in Supplementary Figure S1A and S1B (P > 0.01 thinned to 10%)."),
        ("S1C_intervals, S1C_genes, S1C_points", "Supplementary Figure S1C: intervals, protein-coding genes and "
                                                  "association points in the region."),
        ("S1D_MR_lead_instrument", "Single-instrument MR estimates at chr1.s_48424403 (Supplementary Figure S1D)."),
        ("S1E_GO_BH_0.05", "GO terms with BH-adjusted P < 0.05 (Supplementary Figure S1E)."),
        ("PC_MR_408_tests", "Positive control: single-instrument MR from p1 expression to the 102 metabolites, "
                            "four instruments (408 tests), with Bonferroni and BH adjustment and Steiger tests."),
        ("PC_bidirectional_genes", "Positive control: genes passing P < 1e-4 in both MR directions, with the "
                                   "instruments used."),
        ("PC_GO_all_terms", "Positive control: GO enrichment of the p1-associated set, all tested terms."),
        ("BP_ranked_lists", "Blinded pilot: final ranked candidate lists of every formal run (as parsed by the "
                            "pre-registered rule)."),
        ("BP_graded_relevance", "Blinded pilot: graded relevance (0-3) of the 478 genes in the runs' intervals by "
                                "two AI graders, and the AI adjudication of the 25 genes either rated above 0."),
        ("figure_numbers", "Summary numbers quoted in the text and legends."),
        ("Note", "The full forward gene-to-gene MR table (102,236 tests) and every other run output are in the "
                 "archived evidence package."),
    ]
    sheets = {"README": pd.DataFrame(readme, columns=["sheet", "content"]),
              "Fig4A_tool_calls": pd.read_csv(SRC / "Fig4a_tool_calls.csv"),
              "Fig4A_decisions": pd.read_csv(SRC / "Fig4a_decisions.csv"),
              "Fig4BC_single_agent": pd.read_csv(SRC / "Fig4bc_formal_runs.csv"),
              "Fig4BC_two_agent": pd.read_csv(SRC / "Fig4bc_two_agent_runs.csv")}
    chains = json.loads((HERE / "two_agent_evidence_chains.json").read_text(encoding="utf-8"))
    rows = []
    for link in chains["links"]:
        base = {k: v for k, v in link.items() if not isinstance(v, (dict, list))}
        per_run = {k: v for k, v in link.items() if isinstance(v, (dict, list))}
        base.update({k: json.dumps(v, ensure_ascii=False) for k, v in per_run.items()})
        rows.append(base)
    sheets["Fig4D_evidence_chains"] = pd.DataFrame(rows)
    sheets["S1A_manhattan"] = pd.read_csv(SRC / "S1a_manhattan_n1555_display_points.csv")
    sheets["S1B_qq"] = pd.read_csv(SRC / "S1b_qq_points.csv")
    sheets["S1C_intervals"] = pd.read_csv(SRC / "S1c_intervals.csv")
    sheets["S1C_genes"] = pd.read_csv(SRC / "S1c_regional_genes.csv")
    sheets["S1C_points"] = pd.read_csv(SRC / "S1c_regional_points.csv")
    sheets["S1D_MR_lead_instrument"] = pd.read_csv(SRC / "S1d_mr_P1_to_102_metabolites_lead_instrument.csv")
    sheets["S1E_GO_BH_0.05"] = pd.read_csv(SRC / "S1e_go_terms_BH_below_0.05.csv")
    sheets["PC_MR_408_tests"] = pd.read_csv(PC / "mr" / "P1_to_metabolites.single_mr.csv")
    sheets["PC_bidirectional_genes"] = pd.read_csv(PC / "mr" / "P1_bidirectional_gene_table.csv")
    sheets["PC_GO_all_terms"] = pd.read_csv(PC / "enrich" / "P1_associated_go_all_terms.csv")
    sheets["BP_ranked_lists"] = ranked_lists()
    ga = pd.read_csv(HERE / "llm_graders" / "grader_A" / "grades.csv", dtype={"gene_id": str})
    gb = pd.read_csv(HERE / "llm_graders" / "grader_B" / "grades.csv", dtype={"gene_id": str})
    adj = pd.read_csv(HERE / "llm_graders" / "adjudicator" / "adjudicated_grades.csv", dtype={"gene_id": str})
    keep_a = [c for c in ga.columns if c in ("gene_id", "grade", "rationale", "reference")]
    keep_b = [c for c in gb.columns if c in ("gene_id", "grade", "rationale", "reference")]
    g = ga[keep_a].merge(gb[keep_b], on="gene_id", how="outer", suffixes=("_grader_A", "_grader_B"))
    g = g.merge(adj, on="gene_id", how="left")
    sheets["BP_graded_relevance"] = g
    num = json.loads((SRC / "figure_numbers.json").read_text(encoding="utf-8"))
    sheets["figure_numbers"] = pd.DataFrame([{"key": k, "value": json.dumps(v, ensure_ascii=False)}
                                             for k, v in num.items()])
    with pd.ExcelWriter(OUT, engine="openpyxl") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name[:31], index=False)
    wb = load_workbook(OUT)
    for ws in wb.worksheets:
        ws.freeze_panes = "A2"
        for c in ws[1]:
            c.font = Font(bold=True)
            c.fill = PatternFill("solid", fgColor="DDDDDD")
        for col in ws.iter_cols(min_row=1, max_row=min(ws.max_row, 200)):
            longest = max((len(str(c.value)) for c in col if c.value is not None), default=8)
            ws.column_dimensions[get_column_letter(col[0].column)].width = min(50, max(9, longest * 0.9))
    wb.save(OUT)
    print("written", OUT, {k: len(v) for k, v in sheets.items()})


if __name__ == "__main__":
    main()
