"""Which copy of the p1 tandem array? Evidence behind the Section 3.6 rewrite (post hoc, read-only).

    python p1_copy_check.py   -> p1_copy_check.json (and ensembl_cache.json on first run)

Collects, without re-running anything:
1. gene-model identity: Ensembl ID history (v4 -> v5 and the v5 gene names; REST, cached) and the gene
   annotation shipped with the MODAS and MRBIGR data;
2. expression evidence: the p1-copy expression scans at the lead SNP and their colocalisation with the
   metabolite (positive control for Zm00001d028854; anonymous blinded run formal01 for Zm00001d028842);
3. positional ranking in the positive control (why distance favours Zm00001d028842);
4. the published MRBIGR gene-QTL table (MODAS prescreen + regiongwas on the MODAS expression file);
5. provenance of the expression data (MODAS_data release vs. the frozen P1 inputs);
6. where each copy appears in the final ranked lists of the blinded runs (post hoc; the pre-registered
   endpoint counts either copy).
"""
from __future__ import annotations

import hashlib
import io
import json
import re
import sys
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RERUN = HERE.parent
W = RERUN.parent
sys.path.insert(0, str(W / "PlantAgentBench-spec" / "scorer"))
from plantagentbench_scorer import metrics  # noqa: E402

P2_V4, P1_V4, TRUNC = "Zm00001d028842", "Zm00001d028854", "Zm00001d028850"
LEAD = "chr1.s_48424403"
MRBIGR_DATA = Path("E:/工作项目/wanglab/MRBIGR_data")
MODAS_ZIP = Path("E:/工作项目/wanglab/MRBIGR/MRBIGR-pcomm-20240522/pcomm_revise.20240709/MODAS_data.zip")
NAMED_FLAVONOID = {"Zm00001d037383": "UGT1 (UDP-glucosyl transferase1)", "Zm00001d052673": "c2 (colorless2)",
                   "Zm00001d037382": "UGT708A6", "Zm00001d017077": "pr1 (red aleurone1)",
                   "Zm00001d047452": "F2H1 (flavanone 2-hydroxylase, CYP93G5)", "Zm00001d006446": "sm2 (salmon silk2)",
                   "Zm00001d044122": "a1 (anthocyaninless1)", "Zm00001d037784": "sm1 (salmon silks1)"}
BLINDED = ([("single agent, named", RERUN / "blinded_pilot" / "blinded_named" / f"formal0{i}") for i in range(1, 6)]
           + [("single agent, anonymous", RERUN / "blinded_pilot" / "blinded_anonymous" / f"formal0{i}")
              for i in range(1, 6)]
           + [("knowledge agent + skill agent, anonymous", RERUN / "two_agent" / "blinded_anonymous" / f"formal0{i}")
              for i in (1, 6, 7, 8, 9)])


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def ensembl(cache_path: Path) -> dict:
    cache = json.loads(cache_path.read_text(encoding="utf-8")) if cache_path.exists() else {}
    def get(url):
        if url not in cache:
            req = urllib.request.Request(url, headers={"Content-Type": "application/json",
                                                       "User-Agent": "manuscript-p1-check/0.1"})
            with urllib.request.urlopen(req, timeout=60) as r:
                cache[url] = json.loads(r.read().decode("utf-8"))
        return cache[url]
    out = {}
    for gid in (P2_V4, P1_V4, TRUNC):
        arc = get(f"https://rest.ensembl.org/archive/id/{gid}?content-type=application/json")
        repl = [r["stable_id"] for r in arc.get("possible_replacement", [])]
        names = {}
        for r in repl:
            lk = get(f"https://rest.ensembl.org/lookup/id/{r}?content-type=application/json")
            names[r] = {"display_name": lk.get("display_name"), "start": lk.get("start"), "end": lk.get("end"),
                        "assembly": lk.get("assembly_name")}
        out[gid] = {"possible_replacement": arc.get("possible_replacement"), "v5": names}
    cache_path.write_text(json.dumps(cache, indent=1), encoding="utf-8")
    return out


def assoc_at(path: Path, snp: str) -> dict:
    df = pd.read_csv(path, sep="\t", usecols=["rs", "beta", "se", "p_wald"])
    top = df.loc[df["p_wald"].idxmin()]
    row = df[df["rs"] == snp]
    return {"p_at_lead": float(row["p_wald"].iloc[0]) if len(row) else None,
            "beta_at_lead": float(row["beta"].iloc[0]) if len(row) else None,
            "top_snp": top["rs"], "top_p": float(top["p_wald"])}


def coloc(path: Path) -> dict:
    d = json.loads(path.read_text(encoding="utf-8"))
    return {k: d[k] for k in ("PP.H3", "PP.H4", "nsnps", "n1", "n2", "top_snp", "region")}


def main():
    out = {"post_hoc": True, "note": "Read-only; nothing is re-run. The pre-registered endpoint counts either copy."}
    out["ensembl_id_history"] = ensembl(HERE / "ensembl_cache.json")

    # expression evidence
    pc = RERUN / "positive_control" / "formal01" / "workspace" / "results"
    an = RERUN / "blinded_pilot" / "blinded_anonymous" / "formal01" / "workspace" / "results"
    out["expression_evidence"] = {
        P1_V4: {"scan": assoc_at(pc / "gwas" / "P1_expression" / f"{P1_V4}.assoc.txt", LEAD),
                "coloc_with_n1555": coloc(pc / "coloc" / "P1expr_vs_n1555.coloc_summary.json"),
                "source": "positive control formal01"},
        P2_V4: {"scan": assoc_at(an / "eqtl" / f"eqtl_{P2_V4}_{P2_V4}.assoc.txt", LEAD),
                "coloc_with_trait_A": coloc(an / "coloc" / f"coloc_{P2_V4}.coloc_summary.json"),
                "source": "blinded anonymous formal01 (trait_A = n1555)"},
    }

    # positional ranking in the positive control
    rk = pd.read_csv(pc / "qtl" / "n1555_P1cluster.genes_ranked.csv")
    out["positional_ranking"] = {
        "genes_ranked": int(len(rk)),
        **{g: rk[rk["gene_id"] == g][["n_snps", "min_p", "distance_to_lead_bp", "rank_min_p", "rank_distance"]]
           .iloc[0].to_dict() for g in (P2_V4, P1_V4)},
        "rule": "rank by the minimum P of SNPs within the gene +/- 2 kb",
    }

    # MRBIGR gene-QTL table
    q = pd.read_csv(MRBIGR_DATA / "MRBIGR_data.20241019" / "genes.region_gwas_qtl_res.csv")
    lead_genes = q[q["SNP"] == LEAD].sort_values("P")
    out["mrbigr_gene_qtl"] = {
        "qtl_rows": int(len(q)), "genes_with_qtl": int(q["phe_name"].nunique()),
        "copies": {g: q[q["phe_name"] == g][["CHR", "qtl_start", "qtl_end", "SNP", "P"]].to_dict("records")
                   for g in (P2_V4, P1_V4, TRUNC)},
        "named_flavonoid_genes_with_lead_at_lead_snp": [
            {"gene": g, "name": NAMED_FLAVONOID[g], "P": float(p)}
            for g, p in zip(lead_genes["phe_name"], lead_genes["P"]) if g in NAMED_FLAVONOID],
        "named_flavonoid_genes_elsewhere": {
            g: q[q["phe_name"] == g][["SNP", "P"]].to_dict("records") for g in NAMED_FLAVONOID
            if g not in set(lead_genes["phe_name"])},
    }

    # provenance of the expression data
    z = zipfile.ZipFile(MODAS_ZIP)
    v4_member = z.read("MODAS_data/transcriptome/AMP_kernel_transcriptome_v4.gz")
    func = z.read("MODAS_data/maize_genefunc.txt").decode("utf-8", "replace").splitlines()
    ex = pd.read_csv(io.BytesIO(z.read("MODAS_data/example_data/example.exp.csv")), index_col=0)
    exq = pd.read_csv(io.BytesIO(z.read("MODAS_data/example_data/example_qtl_res.csv")))
    v4 = pd.read_csv(RERUN / "inputs" / "AMP_kernel_transcriptome_v4.gz", index_col=0,
                     usecols=lambda c: c in ("Unnamed: 0", P1_V4, P2_V4))
    fp = pd.read_csv(MRBIGR_DATA / "AMP_kernel_transcriptome_v4_FPKM.gz", index_col=0, na_values=["-"])
    expressed = (fp > 0).mean()
    out["expression_data"] = {
        "modas_v4_sha256": sha256_bytes(v4_member),
        "frozen_input_v4_sha256": metrics.sha256_file(RERUN / "inputs" / "AMP_kernel_transcriptome_v4.gz"),
        "modas_member_date": "%04d-%02d-%02d" % z.getinfo("MODAS_data/transcriptome/AMP_kernel_transcriptome_v4.gz").date_time[:3],
        "modas_annotation": {g: next((l.split("\t")[3].strip() for l in func if l.startswith(g)), None)
                             for g in (P2_V4, TRUNC, P1_V4)},
        "modas_example_exposures": list(ex.columns),
        "modas_example_p1_equals_v4": bool(np.nanmax(np.abs(ex[P1_V4].values - v4[P1_V4].reindex(ex.index).values)) == 0),
        "modas_example_qtl_for_p1": exq[exq["phe_name"] == P1_V4][["SNP", "P"]].to_dict("records"),
        "matrix_genes": int(fp.shape[1]), "matrix_lines": int(fp.shape[0]),
        "last_two_columns": list(fp.columns[-2:]),
        "columns_with_missing_in_v4": [c for c in v4.columns if v4[c].isna().any()],
        "fraction_lines_expressed": {g: float(expressed[g]) for g in (P2_V4, P1_V4)},
        "min_fraction_expressed_other_genes": float(expressed.drop([P2_V4, P1_V4]).min()),
        "mean_fpkm": {g: float(fp[g].mean()) for g in (P2_V4, P1_V4)},
    }

    # blinded runs: where each copy appears
    rows = []
    for arm, run in BLINDED:
        rep = run / "workspace" / "results" / "final_report.md"
        text = rep.read_text(encoding="utf-8") if rep.exists() else ""
        ranked = metrics.ranked_genes_from_report(text)
        rows.append({"arm": arm, "run": run.name, "report": rep.exists(), "n_ranked": len(ranked),
                     "rank_P2_copy_028842": ranked.index(P2_V4) + 1 if P2_V4 in ranked else None,
                     "rank_p1_copy_028854": ranked.index(P1_V4) + 1 if P1_V4 in ranked else None,
                     "mentions_028854": len(re.findall(P1_V4, text))})
    df = pd.DataFrame(rows)
    out["blinded_runs"] = rows
    summary = {}
    for arm, g in df.groupby("arm", sort=False):
        r = g["rank_p1_copy_028854"]
        summary[arm] = {"runs": int(len(g)), "p1_copy_listed": int(r.notna().sum()),
                        "p1_copy_top10": int((r <= 10).sum()), "p1_copy_top5": int((r <= 5).sum()),
                        "p1_copy_top1": int((r == 1).sum()), "runs_mentioning_p1_copy": int((g["mentions_028854"] > 0).sum()),
                        "ranks_p1_copy": [None if pd.isna(x) else int(x) for x in r],
                        "ranks_P2_copy": [None if pd.isna(x) else int(x) for x in g["rank_P2_copy_028842"]]}
    out["blinded_summary_post_hoc"] = summary
    (HERE / "p1_copy_check.json").write_text(json.dumps(out, indent=2, ensure_ascii=False, default=str),
                                             encoding="utf-8")
    print(json.dumps(out, indent=1, ensure_ascii=False, default=str)[:6000])


if __name__ == "__main__":
    main()
