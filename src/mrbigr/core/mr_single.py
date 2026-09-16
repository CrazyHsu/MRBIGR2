"""Single-instrument Mendelian randomisation on GEMMA LMM effects.

Reproduces MRBIGR v1 ``MR_MLM``: each exposure QTL lead SNP is used on its own as the
instrument, SNP effects on exposure (b_zx) and outcome (b_zy) come from GEMMA LMMs that
share one genome-wide kinship matrix, the estimate is the Wald ratio b_xy = b_zy / b_zx,
its variance uses the first-order delta method, and T_MR = b_xy^2 / var ~ chi2(1).

Added diagnostics (not in v1): instrument F statistic and variance explained, Steiger
directionality, Benjamini-Hochberg and Bonferroni columns over every tested row, and
coloc.abf (Giambartolomei et al. 2014) for a pair of association scans in a region.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import logsumexp

from .gwas import GEMMA_BIN, PLINK_BIN, gwas_lmm

Z_975 = stats.norm.ppf(0.975)


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def wald_ratio(b_zx, se_zx, b_zy, se_zy):
    """Wald ratio with MRBIGR v1 delta-method variance; returns a DataFrame."""
    b_zx, se_zx, b_zy, se_zy = (np.asarray(v, dtype=float) for v in (b_zx, se_zx, b_zy, se_zy))
    b_xy = b_zy / b_zx
    var_xy = se_zx ** 2 * b_zy ** 2 / b_zx ** 4 + se_zy ** 2 / b_zx ** 2
    se_xy = np.sqrt(var_xy)
    t_mr = b_xy ** 2 / var_xy
    return pd.DataFrame({
        "b_xy": b_xy,
        "se_xy": se_xy,
        "ci95_low": b_xy - Z_975 * se_xy,
        "ci95_high": b_xy + Z_975 * se_xy,
        "t_mr": t_mr,
        "p_mr": stats.chi2.sf(t_mr, df=1),
    })


def variance_explained(beta, se, n):
    """Proportion of trait variance explained by one SNP, from its Wald t statistic."""
    t2 = (np.asarray(beta, dtype=float) / np.asarray(se, dtype=float)) ** 2
    return t2 / (t2 + np.asarray(n, dtype=float) - 2)


def steiger_test(r2_exposure, n_exposure, r2_outcome, n_outcome):
    """Steiger directionality test comparing SNP-exposure and SNP-outcome correlations.

    Returns (z, two-sided p, exposure_first) where exposure_first means the instrument explains
    more variance in the exposure than in the outcome, as the causal direction requires.
    """
    r_x = np.sqrt(np.asarray(r2_exposure, dtype=float))
    r_y = np.sqrt(np.asarray(r2_outcome, dtype=float))
    z = (np.arctanh(r_x) - np.arctanh(r_y)) / np.sqrt(1.0 / (np.asarray(n_exposure) - 3) + 1.0 / (np.asarray(n_outcome) - 3))
    return z, 2 * stats.norm.sf(np.abs(z)), r_x > r_y


def bh_adjust(pvalues):
    """Benjamini-Hochberg adjusted p-values (NaN kept as NaN)."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return out
    order = np.argsort(p[ok])
    ranked = p[ok][order] * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    values = np.empty(m)
    values[order] = np.minimum(adjusted, 1.0)
    out[ok] = values
    return out


def sdy_from_varbeta(varbeta, maf, n):
    """coloc ``sdY.est``: regress 2*N*MAF*(1-MAF) on 1/varbeta without intercept; sqrt of slope."""
    oneover = 1.0 / np.asarray(varbeta, dtype=float)
    nvx = 2.0 * np.asarray(n, dtype=float) * np.asarray(maf) * (1 - np.asarray(maf))
    slope = float(np.sum(oneover * nvx) / np.sum(oneover ** 2))
    if slope <= 0:
        raise ValueError("estimated sdY^2 is not positive; supply sdY explicitly")
    return float(np.sqrt(slope))


def _log_abf(beta, se, sdy):
    z = np.asarray(beta, dtype=float) / np.asarray(se, dtype=float)
    prior_var = (0.15 * sdy) ** 2  # coloc default for quantitative traits
    r = prior_var / (prior_var + np.asarray(se, dtype=float) ** 2)
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def coloc_abf(beta1, se1, beta2, se2, maf, n1, n2, sdy1=None, sdy2=None, p1=1e-4, p2=1e-4, p12=1e-5):
    """coloc.abf posterior probabilities for two quantitative traits on the same SNPs.

    Returns (summary dict with PP.H0..PP.H4 and sdY used, per-SNP array of SNP.PP.H4).
    """
    maf = np.asarray(maf, dtype=float)
    if sdy1 is None:
        sdy1 = sdy_from_varbeta(np.asarray(se1, dtype=float) ** 2, maf, n1)
    if sdy2 is None:
        sdy2 = sdy_from_varbeta(np.asarray(se2, dtype=float) ** 2, maf, n2)
    l1 = _log_abf(beta1, se1, sdy1)
    l2 = _log_abf(beta2, se2, sdy2)
    lsum = l1 + l2
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(lsum)
    a, b = s1 + s2, s12
    # log(exp(a) - exp(b)) for a > b (coloc logdiff)
    log_h3_core = a + np.log1p(-np.exp(b - a)) if a > b else -np.inf
    log_h = np.array([0.0, np.log(p1) + s1, np.log(p2) + s2,
                      np.log(p1) + np.log(p2) + log_h3_core, np.log(p12) + s12])
    pp = np.exp(log_h - logsumexp(log_h))
    summary = {"nsnps": int(len(l1)), "sdY1": float(sdy1), "sdY2": float(sdy2),
               **{f"PP.H{i}": float(v) for i, v in enumerate(pp)}}
    return summary, np.exp(lsum - s12)


def gemma_log_n(assoc_file):
    """Number of analysed individuals from the GEMMA log next to ``assoc_file`` (None if absent)."""
    log_file = str(assoc_file).replace(".assoc.txt", ".log.txt")
    if not os.path.isfile(log_file):
        return None
    match = _N_ANALYZED.search(Path(log_file).read_text(encoding="utf-8", errors="replace"))
    return int(match.group(1)) if match else None


def coloc_from_assoc(assoc_1, assoc_2, chrom, start, end, n1=None, n2=None, sdy1=None, sdy2=None,
                     p1=1e-4, p2=1e-4, p12=1e-5):
    """coloc.abf between two GEMMA association scans restricted to ``chrom:start-end``.

    MAF comes from scan 1; n defaults to the GEMMA logs. Returns (summary dict, per-SNP table).
    """
    columns = ["chr", "rs", "ps", "af", "beta", "se"]
    scans = []
    for path in (assoc_1, assoc_2):
        df = pd.read_csv(path, sep="\t", usecols=columns)
        keep = (df["chr"].astype(str) == str(chrom)) & df["ps"].between(int(start), int(end))
        scans.append(df.loc[keep])
    merged = scans[0].merge(scans[1][["rs", "beta", "se"]], on="rs", suffixes=("_1", "_2"))
    merged = merged[np.isfinite(merged[["beta_1", "se_1", "beta_2", "se_2"]]).all(axis=1)
                    & (merged["se_1"] > 0) & (merged["se_2"] > 0)]
    if merged.empty:
        raise ValueError(f"no shared SNPs in {chrom}:{start}-{end}")
    n1 = int(n1) if n1 is not None else gemma_log_n(assoc_1)
    n2 = int(n2) if n2 is not None else gemma_log_n(assoc_2)
    if n1 is None or n2 is None:
        raise ValueError("sample sizes not given and not found in GEMMA logs")
    maf = np.minimum(merged["af"], 1 - merged["af"]).to_numpy()
    summary, snp_pp = coloc_abf(merged["beta_1"], merged["se_1"], merged["beta_2"], merged["se_2"], maf,
                                n1, n2, sdy1=sdy1, sdy2=sdy2, p1=p1, p2=p2, p12=p12)
    per_snp = merged.rename(columns={"ps": "pos"}).assign(maf=maf, snp_pp_h4=snp_pp)
    per_snp = per_snp.sort_values("snp_pp_h4", ascending=False).reset_index(drop=True)
    summary.update({"region": f"{chrom}:{int(start)}-{int(end)}", "n1": n1, "n2": n2,
                    "priors": {"p1": p1, "p2": p2, "p12": p12},
                    "top_snp": per_snp.loc[0, "rs"], "top_snp_pp_h4": float(per_snp.loc[0, "snp_pp_h4"])})
    return summary, per_snp


def read_phenotype_table(path, traits=None):
    """Samples x traits matrix from CSV/TSV (optionally .gz); first column holds sample ids."""
    import gzip

    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        first = handle.readline()
    sep = "\t" if "\t" in first else ","
    header = pd.read_csv(path, sep=sep, nrows=0).columns
    usecols = None
    if traits is not None:
        missing = [t for t in traits if t not in header]
        if missing:
            raise ValueError(f"traits not found in {path}: {missing[:10]}")
        usecols = [0] + [header.get_loc(t) for t in traits]
    df = pd.read_csv(path, sep=sep, usecols=usecols, index_col=0)
    df.index = df.index.astype(str)
    return df if traits is None else df[list(traits)]


# ---------------------------------------------------------------------------
# GEMMA effects at instrument SNPs
# ---------------------------------------------------------------------------

def compute_kinship(geno_prefix, output_dir, name=None):
    """Genome-wide centred kinship over ALL individuals in the .fam (v1 sets every phenotype to 1)."""
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    name = name or f"{Path(geno_prefix).name}.all_samples"
    link = output_dir / f"{name}.link"
    for ext in (".bed", ".bim"):
        target = Path(str(link) + ext)
        if target.exists() or target.is_symlink():
            target.unlink()
        target.symlink_to(Path(str(geno_prefix) + ext).resolve())
    fam = pd.read_csv(str(geno_prefix) + ".fam", sep=r"\s+", header=None)
    fam[5] = 1
    fam.to_csv(str(link) + ".fam", sep=" ", header=False, index=False)
    cmd = [GEMMA_BIN, "-bfile", str(link), "-gk", "1", "-outdir", str(output_dir), "-o", name]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    kinship = output_dir / f"{name}.cXX.txt"
    for ext in (".bed", ".bim", ".fam"):
        Path(str(link) + ext).unlink(missing_ok=True)
    if proc.returncode != 0 or not kinship.is_file():
        raise RuntimeError(f"GEMMA kinship failed ({proc.returncode}): {proc.stderr[-2000:]}")
    return str(kinship)


def extract_snps(geno_prefix, snps, output_prefix):
    """PLINK --extract the instrument SNPs into a small fileset; returns its prefix."""
    output_prefix = Path(output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    snp_file = Path(str(output_prefix) + ".snps.txt")
    snp_file.write_text("\n".join(sorted(set(map(str, snps)))) + "\n", encoding="utf-8")
    cmd = [PLINK_BIN, "--bfile", str(geno_prefix), "--extract", str(snp_file), "--make-bed",
           "--allow-extra-chr", "--out", str(output_prefix)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not Path(str(output_prefix) + ".bed").is_file():
        raise RuntimeError(f"PLINK --extract failed ({proc.returncode}): {proc.stdout[-2000:]}")
    found = pd.read_csv(str(output_prefix) + ".bim", sep=r"\s+", header=None)[1].astype(str)
    missing = sorted(set(map(str, snps)) - set(found))
    if missing:
        raise ValueError(f"instrument SNPs not in genotype data: {missing[:10]}")
    return str(output_prefix)


_N_ANALYZED = re.compile(r"number of analyzed individuals\s*=\s*(\d+)")


def read_gemma_assoc(assoc_file, trait):
    df = pd.read_csv(assoc_file, sep="\t")
    n = gemma_log_n(assoc_file)
    keep = [c for c in ("chr", "rs", "ps", "allele1", "allele0", "af", "beta", "se", "p_wald") if c in df.columns]
    out = df[keep].copy()
    out.insert(0, "trait", trait)
    out["n"] = np.nan if n is None else n
    return out


def gemma_effects_at_snps(geno_prefix, phe, snps, kinship_file, output_dir, name="effects",
                          num_threads=None, scratch_root=None, keep_intermediate=False, chunk_size=500):
    """LMM effects of ``snps`` on every column of ``phe`` using a genome-wide kinship.

    Traits run in chunks of ``chunk_size`` so each GEMMA call reads a small .fam. Per-trait
    GEMMA files go to a scratch directory (local disk if ``scratch_root``) and are collapsed
    into ``<output_dir>/<name>.effects.csv`` (one row per trait x SNP, with n analysed).
    """
    output_dir = Path(output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f"{name}_", dir=scratch_root or output_dir))
    try:
        subset = extract_snps(geno_prefix, snps, work / "instruments")
        frames, failed = [], []
        columns = list(phe.columns)
        for start in range(0, len(columns), int(chunk_size)):
            chunk = columns[start:start + int(chunk_size)]
            chunk_dir = work / f"chunk{start // int(chunk_size):05d}"
            gwas_lmm(phe[chunk], subset, output_name=name, output_dir=str(chunk_dir),
                     num_threads=num_threads, kinship_file=kinship_file)
            for trait in chunk:
                safe = str(trait).replace("/", ".").replace(" ", "_")
                assoc = chunk_dir / f"{name}_{safe}.assoc.txt"
                if assoc.is_file():
                    frames.append(read_gemma_assoc(assoc, str(trait)))
                else:
                    failed.append(str(trait))
        effects = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        effects_file = output_dir / f"{name}.effects.csv"
        effects.to_csv(effects_file, index=False)
        if failed:
            (output_dir / f"{name}.failed_traits.txt").write_text("\n".join(failed) + "\n", encoding="utf-8")
        return str(effects_file), failed
    finally:
        if keep_intermediate:
            shutil.copytree(work, output_dir / work.name, dirs_exist_ok=True)
        shutil.rmtree(work, ignore_errors=True)


# ---------------------------------------------------------------------------
# End-to-end single-instrument MR
# ---------------------------------------------------------------------------

def single_instrument_mr(exposure_effects, outcome_effects, exposure_trait, instruments=None):
    """Join exposure and outcome effects at each instrument and add MR estimates and diagnostics.

    ``exposure_effects`` / ``outcome_effects`` are tables from :func:`gemma_effects_at_snps`
    (columns trait, rs, beta, se, af, n). Every outcome x instrument row is kept (no p filter).
    """
    exp = exposure_effects[exposure_effects["trait"] == exposure_trait]
    if instruments is not None:
        exp = exp[exp["rs"].astype(str).isin(set(map(str, instruments)))]
    if exp.empty:
        raise ValueError(f"no exposure effects for {exposure_trait} at the instruments")
    exp = exp.rename(columns={"beta": "b_zx", "se": "se_zx", "n": "n_exposure", "af": "af_exposure",
                              "p_wald": "p_zx"})[["rs", "b_zx", "se_zx", "p_zx", "af_exposure", "n_exposure"]]
    out = outcome_effects[outcome_effects["trait"] != exposure_trait]
    out = out.rename(columns={"trait": "outcome", "beta": "b_zy", "se": "se_zy", "n": "n_outcome",
                              "p_wald": "p_zy"})[["outcome", "rs", "b_zy", "se_zy", "p_zy", "n_outcome"]]
    table = exp.merge(out, on="rs", how="inner")
    table.insert(0, "exposure", exposure_trait)
    table = table.rename(columns={"rs": "instrument"})

    table["f_stat"] = (table["b_zx"] / table["se_zx"]) ** 2
    table["r2_zx"] = variance_explained(table["b_zx"], table["se_zx"], table["n_exposure"])
    table["r2_zy"] = variance_explained(table["b_zy"], table["se_zy"], table["n_outcome"])
    table = pd.concat([table.reset_index(drop=True),
                       wald_ratio(table["b_zx"], table["se_zx"], table["b_zy"], table["se_zy"])], axis=1)
    z, p, exposure_first = steiger_test(table["r2_zx"], table["n_exposure"], table["r2_zy"], table["n_outcome"])
    table["steiger_z"], table["steiger_p"], table["steiger_exposure_first"] = z, p, exposure_first
    table["n_tests"] = int(np.isfinite(table["p_mr"]).sum())
    table["p_mr_bh"] = bh_adjust(table["p_mr"])
    table["p_mr_bonferroni"] = np.minimum(table["p_mr"] * table["n_tests"], 1.0)
    return table.sort_values("p_mr").reset_index(drop=True)
