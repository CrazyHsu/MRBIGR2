"""Gene ranking inside a GWAS interval and LD-defined intervals."""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from mrbigr.core import locus  # noqa: E402


def _assoc(path: Path, rows) -> None:
    lines = ["chr\trs\tps\tp_wald"] + [f"{c}\t{r}\t{p}\t{pv}" for c, r, p, pv in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_rank_genes_lists_every_gene_with_explicit_ranks(tmp_path: Path) -> None:
    _assoc(tmp_path / "t.assoc.txt", [
        (1, "s1", 1_000, 1e-3), (1, "s2", 5_500, 1e-12), (1, "s3", 9_000, 1e-6),
        (1, "s4", 30_000, 0.2), (2, "x", 5_500, 1e-30),
    ])
    genes = pd.DataFrame({
        "chr": ["1", "1", "1", "1", "2"], "start": [5_000, 8_500, 20_000, 60_000, 5_000],
        "end": [6_000, 9_500, 21_000, 61_000, 6_000], "strand": ["+"] * 5,
        "gene_id": ["gA", "gB", "gNoSnp", "gOutside", "gOtherChr"], "gene_name": [None] * 5,
    })
    genes.to_csv(tmp_path / "genes.csv", index=False)

    table = locus.rank_genes_in_region(tmp_path / "t.assoc.txt", tmp_path / "genes.csv", "chr1", 0, 40_000,
                                       flank=500, output_file=tmp_path / "ranked.csv")

    assert list(table["gene_id"]) == ["gA", "gB", "gNoSnp"]
    assert table.attrs["lead_snp"] == "s2"
    assert table.set_index("gene_id").loc["gA", "distance_to_lead_bp"] == 0
    assert table.set_index("gene_id").loc["gB", "min_p_snp"] == "s3"
    assert table.set_index("gene_id").loc["gNoSnp", "rank_min_p"] == 3
    assert pd.isna(table.set_index("gene_id").loc["gNoSnp", "min_p"])
    assert (tmp_path / "ranked.csv").is_file()


def test_rank_genes_rejects_unknown_lead(tmp_path: Path) -> None:
    _assoc(tmp_path / "t.assoc.txt", [(1, "s1", 1_000, 1e-3)])
    pd.DataFrame({"chr": ["1"], "start": [900], "end": [1100], "gene_id": ["g"]}).to_csv(tmp_path / "g.csv", index=False)

    with pytest.raises(ValueError, match="lead SNP"):
        locus.rank_genes_in_region(tmp_path / "t.assoc.txt", tmp_path / "g.csv", 1, 0, 5_000, lead_snp="nope")


def test_keep_file_from_phenotype_uses_non_missing_samples(tmp_path: Path) -> None:
    (tmp_path / "g.fam").write_text("F1 s1 0 0 0 1\nF2 s2 0 0 0 1\nF3 s3 0 0 0 1\n", encoding="utf-8")
    (tmp_path / "phe.csv").write_text("ID,trait\ns1,1.0\ns2,\ns3,2.0\ns9,5\n", encoding="utf-8")

    keep, n = locus.keep_file_from_phenotype(tmp_path / "g", tmp_path / "phe.csv", "trait", tmp_path / "k.txt")

    assert n == 2
    assert Path(keep).read_text(encoding="utf-8").split() == ["F1", "s1", "F3", "s3"]


def test_ld_interval_on_bundled_genotypes(tmp_path: Path) -> None:
    geno = REPO_ROOT / "data" / "geno_output_qc"
    if not Path(str(geno) + ".bed").is_file() or not Path(locus.PLINK_BIN).is_file():
        pytest.skip("bundled genotype data or plink not available")
    bim = pd.read_csv(str(geno) + ".bim", sep=r"\s+", header=None, nrows=2000)
    lead = str(bim.iloc[1000, 1])

    strict = locus.ld_interval(geno, lead, tmp_path / "strict", window_kb=500, r2_threshold=0.8)
    loose = locus.ld_interval(geno, lead, tmp_path / "loose", window_kb=500, r2_threshold=0.1)

    assert strict["n_snps_in_ld"] >= 1                     # the lead SNP itself
    assert loose["n_snps_in_ld"] >= strict["n_snps_in_ld"]
    assert loose["interval_start"] <= strict["interval_start"] <= strict["interval_end"] <= loose["interval_end"]
