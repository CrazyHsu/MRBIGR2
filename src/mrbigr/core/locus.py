"""Locus-level summaries: LD-defined intervals and ranking of every gene in a GWAS interval."""
from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from .anno import _load_gene_annotation, _normalize_chr_value
from .gwas import PLINK_BIN


def _read_region(gwas_file, chrom, start, end, pval_col="p_wald"):
    cols = ["chr", "rs", "ps", pval_col]
    df = pd.read_csv(gwas_file, sep="\t", usecols=cols)
    df["chr"] = df["chr"].map(_normalize_chr_value)
    keep = (df["chr"] == _normalize_chr_value(chrom)) & df["ps"].between(int(start), int(end))
    return df.loc[keep].rename(columns={pval_col: "p"}).sort_values("ps").reset_index(drop=True)


def rank_genes_in_region(gwas_file, annotation_file, chrom, start, end, flank=2000, lead_snp=None,
                         pval_col="p_wald", output_file=None):
    """List every annotated gene overlapping ``chrom:start-end`` with SNP-based ranks.

    For each gene: number of SNPs within the gene body +/- ``flank`` bp, the minimum P among
    them and its SNP, and the distance from the lead SNP (0 when the lead lies inside the gene).
    Ranks: ``rank_min_p`` (ascending minimum P; genes without SNPs last) and ``rank_distance``.
    The lead SNP defaults to the smallest P in the region.
    """
    snps = _read_region(gwas_file, chrom, start, end, pval_col=pval_col)
    if snps.empty:
        raise ValueError(f"no SNPs from {gwas_file} in {chrom}:{start}-{end}")
    if lead_snp is None:
        lead = snps.loc[snps["p"].idxmin()]
    else:
        match = snps[snps["rs"].astype(str) == str(lead_snp)]
        if match.empty:
            raise ValueError(f"lead SNP {lead_snp} not in {chrom}:{start}-{end}")
        lead = match.iloc[0]
    genes = _load_gene_annotation(annotation_file)
    if genes is None:
        raise ValueError(f"could not read gene annotation: {annotation_file}")
    genes = genes[(genes["chr"] == _normalize_chr_value(chrom))
                  & (genes["start"] <= int(end)) & (genes["end"] >= int(start))].copy()

    positions, pvalues, ids = snps["ps"].to_numpy(), snps["p"].to_numpy(), snps["rs"].astype(str).to_numpy()
    rows = []
    for _, gene in genes.iterrows():
        lo, hi = int(gene["start"]) - int(flank), int(gene["end"]) + int(flank)
        inside = (positions >= lo) & (positions <= hi)
        lead_pos = int(lead["ps"])
        distance = 0 if gene["start"] <= lead_pos <= gene["end"] else int(min(abs(lead_pos - gene["start"]), abs(lead_pos - gene["end"])))
        best = int(np.argmin(np.where(inside, pvalues, np.inf))) if inside.any() else None
        rows.append({
            "gene_id": gene["gene_id"], "gene_name": gene.get("gene_name"), "chr": gene["chr"],
            "start": int(gene["start"]), "end": int(gene["end"]), "strand": gene.get("strand"),
            "n_snps": int(inside.sum()),
            "min_p": float(pvalues[best]) if best is not None else np.nan,
            "min_p_snp": ids[best] if best is not None else None,
            "distance_to_lead_bp": distance,
        })
    table = pd.DataFrame(rows)
    if not table.empty:
        table["rank_min_p"] = table["min_p"].rank(method="min", na_option="bottom").astype(int)
        table["rank_distance"] = table["distance_to_lead_bp"].rank(method="min").astype(int)
        table = table.sort_values(["rank_min_p", "rank_distance", "gene_id"]).reset_index(drop=True)
    table.attrs.update({"lead_snp": str(lead["rs"]), "lead_pos": int(lead["ps"]), "lead_p": float(lead["p"]),
                        "region": f"{chrom}:{int(start)}-{int(end)}", "flank_bp": int(flank)})
    if output_file:
        Path(output_file).parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(output_file, index=False)
    return table


def keep_file_from_phenotype(geno_prefix, phenotype_csv, trait, output_file):
    """PLINK --keep file (FID IID) for samples with a non-missing ``trait`` value."""
    from .mr_single import read_phenotype_table

    fam = pd.read_csv(str(geno_prefix) + ".fam", sep=r"\s+", header=None, dtype=str)
    phe = read_phenotype_table(phenotype_csv, [trait])
    present = set(phe.index[phe[trait].notna()])
    keep = fam[fam[1].isin(present)][[0, 1]]
    Path(output_file).parent.mkdir(parents=True, exist_ok=True)
    keep.to_csv(output_file, sep=" ", header=False, index=False)
    return str(output_file), int(len(keep))


def ld_interval(geno_prefix, lead_snp, output_prefix, window_kb=2000, r2_threshold=0.5, keep_file=None):
    """Interval spanned by SNPs in LD (r^2 >= threshold) with ``lead_snp`` within +/- ``window_kb``.

    Runs ``plink --r2 --ld-snp`` (optionally on the ``keep_file`` samples, e.g. the GWAS sample)
    and returns a dict with interval bounds, the number of SNPs passing and the .ld file path.
    """
    output_prefix = Path(output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    cmd = [PLINK_BIN, "--bfile", str(geno_prefix), "--r2", "--ld-snp", str(lead_snp),
           "--ld-window-kb", str(int(window_kb)), "--ld-window", "999999", "--ld-window-r2", "0",
           "--allow-extra-chr", "--out", str(output_prefix)]
    if keep_file:
        cmd[3:3] = ["--keep", str(keep_file)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    ld_file = Path(str(output_prefix) + ".ld")
    if proc.returncode != 0 or not ld_file.is_file():
        raise RuntimeError(f"plink --r2 failed ({proc.returncode}): {proc.stdout[-2000:]}")
    ld = pd.read_csv(ld_file, sep=r"\s+")
    in_ld = ld[ld["R2"] >= float(r2_threshold)]
    return {
        "lead_snp": str(lead_snp),
        "r2_threshold": float(r2_threshold),
        "window_kb": int(window_kb),
        "keep_file": str(keep_file) if keep_file else None,
        "chr": str(in_ld["CHR_B"].iloc[0]) if len(in_ld) else None,
        "interval_start": int(in_ld["BP_B"].min()) if len(in_ld) else None,
        "interval_end": int(in_ld["BP_B"].max()) if len(in_ld) else None,
        "interval_length_bp": int(in_ld["BP_B"].max() - in_ld["BP_B"].min()) if len(in_ld) else None,
        "n_snps_in_ld": int(len(in_ld)),
        "n_snps_tested": int(len(ld)),
        "ld_file": str(ld_file),
    }
