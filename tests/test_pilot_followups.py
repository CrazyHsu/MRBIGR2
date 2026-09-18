"""Silent-failure fixes prompted by the evaluation runs of 2026-09-17.

- ``subset_plink`` returned a bare ``False`` when PLINK failed because the output directory did
  not exist, so the caller saw no reason.
- ``haplotype_test`` (MCP wrapper) returned an empty response instead of saying why.
- ``detect_qtl`` reports a region when a cluster holds enough suggestive SNPs, even if its lead
  SNP does not pass p1; the output did not say which rule applied.
"""
from __future__ import annotations

import importlib.util
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
REPO_SRC = REPO_ROOT / "src"
if str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from mrbigr.core import geno, qtl  # noqa: E402


class FakeMCP:
    def __init__(self) -> None:
        self.tools = {}

    def tool(self):
        def decorate(fn):
            self.tools[fn.__name__] = fn
            return fn

        return decorate


def _peak_server():
    spec = importlib.util.spec_from_file_location(
        "peak_mcp_test_server", REPO_ROOT / "tool-mcps" / "peak_mcp" / "src" / "server.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    mcp = FakeMCP()
    module.register(mcp)
    return mcp.tools


def _gwas_table(rows):
    return pd.DataFrame(rows, columns=["chr", "ps", "rs", "p_wald"])


def test_detect_qtl_says_which_rule_a_region_met(tmp_path: Path) -> None:
    strong = [(1, 1000 + i * 100, f"chr1.s_{1000 + i * 100}", 1e-9 if i == 0 else 1e-6) for i in range(3)]
    suggestive = [(2, 5_000_000 + i * 100, f"chr2.s_{5_000_000 + i * 100}", 1e-6) for i in range(6)]
    gwas = tmp_path / "scan.assoc.txt"
    _gwas_table(strong + suggestive).to_csv(gwas, sep="\t", index=False)

    regions = qtl.detect_qtl(str(gwas), p1=1e-7, p2=1e-5, p2n=5, window=500_000)

    by_chr = regions.set_index("CHR")
    assert by_chr.loc[1, "qualifies_by"] == "lead_below_p1"
    assert bool(by_chr.loc[1, "lead_below_p1"]) is True
    assert by_chr.loc[2, "qualifies_by"] == "cluster_size"
    assert bool(by_chr.loc[2, "lead_below_p1"]) is False
    assert int(by_chr.loc[2, "n_snps_below_p2"]) == 6


def test_detect_qtl_drops_small_clusters_without_a_strong_lead(tmp_path: Path) -> None:
    gwas = tmp_path / "weak.assoc.txt"
    _gwas_table([(3, 900 + i, f"chr3.s_{900 + i}", 1e-6) for i in range(3)]).to_csv(gwas, sep="\t", index=False)

    assert len(qtl.detect_qtl(str(gwas), p1=1e-7, p2=1e-5, p2n=5, window=500_000)) == 0


def test_subset_plink_creates_the_output_directory_and_reports_counts(tmp_path: Path, monkeypatch) -> None:
    target = tmp_path / "new_dir" / "subset"

    def fake_run(cmd, capture_output=True, text=True):
        out = Path(cmd[cmd.index("--out") + 1])
        Path(str(out) + ".bed").write_bytes(b"\x6c\x1b\x01")
        Path(str(out) + ".bim").write_text("1\tsnp1\t0\t1\tA\tG\n1\tsnp2\t0\t2\tA\tG\n", encoding="utf-8")
        Path(str(out) + ".fam").write_text("L1 L1 0 0 0 -9\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, "done", "")

    monkeypatch.setattr(geno.subprocess, "run", fake_run)
    info = geno.subset_plink(str(tmp_path / "input"), str(target), chromosomes=[3])

    assert info["success"] is True
    assert info["n_variants"] == 2 and info["n_samples"] == 1
    assert target.parent.is_dir()


def test_subset_plink_reports_the_plink_error(tmp_path: Path, monkeypatch) -> None:
    def fake_run(cmd, capture_output=True, text=True):
        return subprocess.CompletedProcess(cmd, 2, "", "Error: Failed to open x.log.")

    monkeypatch.setattr(geno.subprocess, "run", fake_run)
    info = geno.subset_plink(str(tmp_path / "input"), str(tmp_path / "out" / "subset"), proportion=0.1)

    assert info["success"] is False
    assert info["returncode"] == 2
    assert "Failed to open" in info["error"]
    assert "--thin" in info["command"]


def test_haplotype_test_tool_returns_records(tmp_path: Path) -> None:
    pheno = tmp_path / "pheno.csv"
    pheno.write_text("ID,trait_A\n" + "".join(f"L{i},{i % 5 + 1}.0\n" for i in range(20)), encoding="utf-8")
    geno_csv = tmp_path / "geno.csv"
    geno_csv.write_text("FID,IID,snp1_A\n" + "".join(f"L{i},L{i},{i % 3}\n" for i in range(20)), encoding="utf-8")

    result = _peak_server()["haplotype_test"](str(pheno), str(geno_csv), "snp1", "anova")

    assert result["status"] == "ok"
    assert result["n_results"] == 1
    record = result["results"][0]
    assert record["snp"] == "snp1" and record["trait"] == "trait_A"
    assert record["n_groups"] == 3 and 0 <= record["pvalue"] <= 1


def test_haplotype_test_tool_explains_an_empty_result(tmp_path: Path) -> None:
    pheno = tmp_path / "pheno.csv"
    pheno.write_text("ID,trait_A\nL1,1.0\nL2,2.0\n", encoding="utf-8")
    geno_csv = tmp_path / "geno.csv"
    geno_csv.write_text("FID,IID,other_snp_A\nL1,L1,0\nL2,L2,1\n", encoding="utf-8")

    result = _peak_server()["haplotype_test"](str(pheno), str(geno_csv), "snp1", "t-test")

    assert result["status"] == "no_result"
    assert result["reason"] == "snp_not_in_genotype_table"
    assert result["genotype_columns_head"]
