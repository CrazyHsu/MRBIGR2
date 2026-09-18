"""Concurrent GEMMA jobs writing into one output_dir must not share the phenotype .fam.

Reproduces a defect found by an evaluation run on 2026-09-17: several eQTL scans launched in
parallel with the same ``output_dir`` produced association files whose values were identical
across different genes, because every call wrote the same ``<genotype>.link.fam``.
"""
from __future__ import annotations

import sys
import threading
from pathlib import Path

import pandas as pd

REPO_SRC = Path(__file__).resolve().parent.parent / "src"
if str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from mrbigr.core import gwas  # noqa: E402


def _fake_genotypes(tmp_path: Path, n_samples: int = 6):
    prefix = tmp_path / "geno"
    Path(str(prefix) + ".bed").write_bytes(b"\x6c\x1b\x01")
    Path(str(prefix) + ".bim").write_text("1\tsnp1\t0\t100\tA\tG\n", encoding="utf-8")
    samples = [f"L{i}" for i in range(n_samples)]
    Path(str(prefix) + ".fam").write_text("\n".join(f"{s} {s} 0 0 0 -9" for s in samples) + "\n",
                                          encoding="utf-8")
    return str(prefix), samples


def test_concurrent_gwas_lmm_keep_their_own_phenotypes(tmp_path: Path, monkeypatch) -> None:
    geno, samples = _fake_genotypes(tmp_path)
    kinship = tmp_path / "kinship.cXX.txt"
    kinship.write_text("1\n", encoding="utf-8")
    out_dir = tmp_path / "results"
    out_dir.mkdir()

    barrier = threading.Barrier(2, timeout=60)
    fam_seen, bfile_seen = {}, {}

    def fake_run(cmds, num_threads, label):
        """Both jobs have written their .fam by the time anyone reads one."""
        prefix = cmds[0].split("-bfile ")[1].split()[0]
        name = threading.current_thread().name
        bfile_seen[name] = prefix
        barrier.wait()
        fam_seen[name] = Path(prefix + ".fam").read_text(encoding="utf-8")
        return [0] * len(cmds)

    monkeypatch.setattr(gwas, "_run_shell_commands", fake_run)

    values = {"geneA": 1.0, "geneB": 2.0}
    threads = [
        threading.Thread(
            name=gene, target=gwas.gwas_lmm,
            kwargs=dict(phe=pd.DataFrame({gene: [value] * len(samples)}, index=samples),
                        geno_prefix=geno, output_name=gene, output_dir=str(out_dir),
                        num_threads=1, kinship_file=str(kinship)))
        for gene, value in values.items()
    ]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join(timeout=90)
        assert not thread.is_alive()

    assert set(fam_seen) == {"geneA", "geneB"}
    assert bfile_seen["geneA"] != bfile_seen["geneB"]
    for gene, value in values.items():
        other = str(values["geneB" if gene == "geneA" else "geneA"])
        assert str(value) in fam_seen[gene]
        assert other not in fam_seen[gene], f"{gene} ran on the other job's phenotype"
    assert list(out_dir.iterdir()) == [], "scratch files left in the shared output directory"


def test_gwas_lm_cleans_up_its_scratch(tmp_path: Path, monkeypatch) -> None:
    geno, samples = _fake_genotypes(tmp_path)
    out_dir = tmp_path / "results_lm"
    out_dir.mkdir()
    prefixes = []

    def fake_run(cmds, num_threads, label):
        prefixes.append(cmds[0].split("-bfile ")[1].split()[0])
        return [0] * len(cmds)

    monkeypatch.setattr(gwas, "_run_shell_commands", fake_run)
    for gene in ("geneA", "geneB"):
        gwas.gwas_lm(pd.DataFrame({gene: [1.0] * len(samples)}, index=samples), geno,
                     output_name=gene, output_dir=str(out_dir), num_threads=1)

    assert prefixes[0] != prefixes[1]
    assert list(out_dir.iterdir()) == []
