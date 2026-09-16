"""mr_mcp — Mendelian randomization MCP (6 tools).

``run_mr_analysis`` and ``run_qtl_target_analysis`` are wrapped via
:mod:`mrbigr.mcp.longjob` because internal MR loops (and any underlying
gemma/plink invocations) can take minutes on real datasets. Both write
the result to a CSV under ``output_dir / output_name.mr.csv`` (or
``.qtl_target.csv``) for file-based completion detection.
"""
from __future__ import annotations

import sys
from pathlib import Path


def _bootstrap_syspath() -> None:
    here = Path(__file__).resolve()
    for candidate in here.parents:
        src_dir = candidate / "src" / "mrbigr"
        if src_dir.is_dir():
            src_parent = str(src_dir.parent)
            if src_parent not in sys.path:
                sys.path.insert(0, src_parent)
            return


_bootstrap_syspath()

from mrbigr.core import mr  # noqa: E402
from mrbigr.mcp.longjob import JobSpec, register_wait_for_job, start_or_poll  # noqa: E402


def _gwas_frame(value):
    """Return an MR-ready GWAS DataFrame from a path or MCP JSON object."""
    import pandas as pd

    if isinstance(value, pd.DataFrame):
        df = value.copy()
    elif isinstance(value, (str, Path)):
        df = pd.read_csv(value, sep=None, engine="python")
    else:
        df = pd.DataFrame(value)

    rename = {}
    if "snp" in df.columns and "rs" not in df.columns:
        rename["snp"] = "rs"
    if "SNP" in df.columns and "rs" not in df.columns:
        rename["SNP"] = "rs"
    if "p_wald" in df.columns and "pvalue" not in df.columns:
        rename["p_wald"] = "pvalue"
    if "p_score" in df.columns and "pvalue" not in df.columns:
        rename["p_score"] = "pvalue"
    return df.rename(columns=rename)


def _instrument_snps(instrument_file):
    """Read SNP ids from a PLINK .clumped file or simple SNP table."""
    import pandas as pd

    if not instrument_file:
        return None
    inst = pd.read_csv(instrument_file, sep=r"\s+", engine="python")
    if not any(col in inst.columns for col in ("SNP", "rs", "snp")) and inst.shape[1] == 1:
        inst = pd.read_csv(instrument_file, sep=None, engine="python")
    for col in ("SNP", "rs", "snp"):
        if col in inst.columns:
            return inst[col].dropna().astype(str).tolist()
    if inst.shape[1] == 1:
        return inst.iloc[:, 0].dropna().astype(str).tolist()
    raise ValueError(f"instrument file missing SNP column: {instrument_file}")


def _filter_instruments(df, instrument_file):
    snps = _instrument_snps(instrument_file)
    if not snps:
        return df
    if "rs" not in df.columns:
        raise ValueError("GWAS table missing rs/SNP column for instrument filtering")
    keep = set(snps)
    out = df[df["rs"].astype(str).isin(keep)].copy()
    if out.empty:
        raise ValueError(f"no GWAS rows matched instruments from {instrument_file}")
    return out


def _persist_gwas(value, out_dir: Path, name: str, instrument_file=None) -> str:
    """Coerce ``value`` to an MR-ready DataFrame and write it as CSV."""
    df = _filter_instruments(_gwas_frame(value), instrument_file)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{name}.csv"
    df.to_csv(path, index=False)
    return str(path)


def register(mcp) -> None:  # type: ignore[no-untyped-def]
    @mcp.tool()
    def run_mr_analysis(exposure_gwas, outcome_gwas, method='ivw', output_dir=None, output_name='mr', instrument_file=None):
        """Mendelian Randomization analysis (IVW, MR-Egger).

        Long-running: first call returns status='running' instantly; re-call
        with the same arguments to poll, or use wait_for_job(job_file). Result
        DataFrame is written to ``output_dir / output_name.mr.csv``.
        """
        out_dir = Path(output_dir or Path.cwd() / "mr_output").resolve()
        exp_csv = _persist_gwas(exposure_gwas, out_dir, f"{output_name}_exposure", instrument_file=instrument_file)
        out_csv = _persist_gwas(outcome_gwas, out_dir, f"{output_name}_outcome", instrument_file=instrument_file)
        result_csv = str(out_dir / f"{output_name}.mr.csv")
        spec = JobSpec(
            kind="mr_analysis",
            runner={
                "type": "python",
                "module": "mrbigr.mcp.runners",
                "function": "mr_analysis_runner",
                "kwargs": {
                    "exposure_gwas_csv": exp_csv,
                    "outcome_gwas_csv": out_csv,
                    "output_csv": result_csv,
                    "method": method,
                },
            },
            output_dir=str(out_dir),
            output_name=output_name,
            expected_files=[result_csv],
            completion_marker={"type": "file_nonempty"},
            eta_seconds=600,
            extras={"instrument_file": str(instrument_file) if instrument_file else None},
        )
        return start_or_poll(spec)

    @mcp.tool()
    def calculate_mr_causal_estimate(exposure_gwas, outcome_gwas, snp_col='rs', beta_col='beta', se_col='se', method='ivw', instrument_file=None):
        """Calculate MR causal estimate between two traits."""
        exp_df = _filter_instruments(_gwas_frame(exposure_gwas), instrument_file)
        out_df = _filter_instruments(_gwas_frame(outcome_gwas), instrument_file)
        result = mr.mr_causal_estimate(
            exp_df, out_df, snp_col=snp_col, beta_col=beta_col, se_col=se_col, method=method
        )
        return result.to_dict() if result is not None else None

    @mcp.tool()
    def test_mr_pleiotropy(exposure_gwas, outcome_gwas, instrument_file=None):
        """Test for horizontal pleiotropy (MR-Egger intercept)."""
        exp_df = _filter_instruments(_gwas_frame(exposure_gwas), instrument_file)
        out_df = _filter_instruments(_gwas_frame(outcome_gwas), instrument_file)
        return mr.test_pleiotropy(exp_df, out_df)

    @mcp.tool()
    def test_mr_heterogeneity(exposure_gwas, outcome_gwas, instrument_file=None):
        """Test for heterogeneity using IVW method."""
        exp_df = _filter_instruments(_gwas_frame(exposure_gwas), instrument_file)
        out_df = _filter_instruments(_gwas_frame(outcome_gwas), instrument_file)
        return mr.heterogeneity_test(exp_df, out_df)

    @mcp.tool()
    def run_qtl_target_analysis(qtl_df, tf_genes, target_genes, window=500000, output_dir=None, output_name='qtl_target'):
        """QTL targeting analysis - find which TFs target which genes.

        Long-running for large gene sets: first call returns status='running';
        re-call with the same arguments to poll, or use wait_for_job. Result
        DataFrame written to ``output_dir / output_name.qtl_target.csv``.
        """
        import pandas as pd
        out_dir = Path(output_dir or Path.cwd() / "qtl_target_output").resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        qtl_data = pd.DataFrame(qtl_df) if isinstance(qtl_df, dict) else qtl_df
        if isinstance(qtl_data, (str, Path)):
            qtl_csv = str(qtl_data)
        else:
            qtl_csv = str(out_dir / f"{output_name}_qtl.csv")
            (qtl_data if hasattr(qtl_data, "to_csv") else pd.DataFrame(qtl_data)).to_csv(qtl_csv, index=False)
        result_csv = str(out_dir / f"{output_name}.qtl_target.csv")
        spec = JobSpec(
            kind="qtl_target",
            runner={
                "type": "python",
                "module": "mrbigr.mcp.runners",
                "function": "qtl_target_runner",
                "kwargs": {
                    "qtl_csv": qtl_csv,
                    "tf_genes": list(tf_genes) if not isinstance(tf_genes, str) else tf_genes,
                    "target_genes": list(target_genes) if not isinstance(target_genes, str) else target_genes,
                    "output_csv": result_csv,
                    "window": int(window),
                },
            },
            output_dir=str(out_dir),
            output_name=output_name,
            expected_files=[result_csv],
            completion_marker={"type": "file_nonempty"},
            eta_seconds=600,
        )
        return start_or_poll(spec)

    @mcp.tool()
    def format_qtl_for_mr(qtl_file, output_file=None):
        """Format QTL file for MR analysis."""
        result = mr.format_qtl_for_mr(qtl_file, output_file=output_file)
        return result.to_dict() if result is not None else None

    @mcp.tool()
    def run_single_instrument_mr(geno_prefix, exposure_phe, exposure_trait, outcome_phe, instruments,
                                 kinship_file, output_dir, output_name='single_mr', outcome_traits=None,
                                 num_threads=4, scratch_dir=None):
        """Single-instrument Mendelian randomisation (MRBIGR v1 MR_MLM method) with diagnostics.

        Each SNP in `instruments` (e.g. lead SNPs of the exposure's QTLs, chosen from the
        exposure GWAS, not from the outcomes) is used on its own. GEMMA LMM effects of the
        SNP on the exposure trait and on every outcome trait are estimated with
        `kinship_file` (genome-wide kinship over all samples, e.g. from calculate_kinship).
        Estimate: Wald ratio b_xy = b_zy / b_zx, delta-method SE, 95% CI, T_MR ~ chi2(1).
        Every outcome is kept (no p-value filter) with BH and Bonferroni columns over all
        tested rows, instrument F statistic, variance explained and a Steiger direction test.
        `exposure_phe` / `outcome_phe`: samples x traits CSV/TSV (.gz ok), first column = sample id;
        `outcome_traits` limits outcomes (default all columns except the exposure).
        Writes `<output_name>.single_mr.csv` and `.single_mr.summary.json` in `output_dir`.
        Long-running: first call returns status='running'; re-call to poll or use wait_for_job.
        """
        from mrbigr.core._argjson import maybe_json_loads

        out_dir = Path(output_dir).resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        result_csv = str(out_dir / f"{output_name}.single_mr.csv")
        instruments = maybe_json_loads(instruments)
        outcome_traits = maybe_json_loads(outcome_traits)
        spec = JobSpec(
            kind="single_mr",
            runner={
                "type": "python",
                "module": "mrbigr.mcp.runners",
                "function": "single_instrument_mr_runner",
                "kwargs": {
                    "geno_prefix": str(geno_prefix),
                    "exposure_phe": str(exposure_phe),
                    "exposure_trait": str(exposure_trait),
                    "outcome_phe": str(outcome_phe),
                    "instruments": instruments if isinstance(instruments, (list, str)) else list(instruments),
                    "kinship_file": str(kinship_file),
                    "output_dir": str(out_dir),
                    "output_name": output_name,
                    "outcome_traits": outcome_traits,
                    "num_threads": int(num_threads) if num_threads is not None else None,
                    "scratch_dir": scratch_dir,
                },
            },
            output_dir=str(out_dir),
            output_name=output_name,
            expected_files=[result_csv],
            completion_marker={"type": "file_nonempty"},
            eta_seconds=900,
        )
        return start_or_poll(spec)

    @mcp.tool()
    def run_coloc_abf(assoc_file_1, assoc_file_2, chrom, start, end, output_dir, output_name='coloc',
                      n1=None, n2=None, sdy1=None, sdy2=None, p1=1e-4, p2=1e-4, p12=1e-5):
        """Colocalisation (coloc.abf, Giambartolomei et al. 2014) of two GEMMA scans in a region.

        Both association files must be GEMMA .assoc.txt (chr, rs, ps, af, beta, se) for
        quantitative traits, e.g. an eQTL scan of the candidate gene and a GWAS of the trait.
        Sample sizes default to the GEMMA logs; sdY is estimated from MAF and varbeta when not
        given (coloc sdY.est). Returns posterior probabilities PP.H0-H4 (H4 = one shared causal
        variant) and writes `<output_name>.coloc_summary.json` and `.coloc_snps.csv`.
        Long-running: first call returns status='running'; re-call to poll or use wait_for_job.
        """
        out_dir = Path(output_dir).resolve()
        out_dir.mkdir(parents=True, exist_ok=True)
        summary_json = str(out_dir / f"{output_name}.coloc_summary.json")
        spec = JobSpec(
            kind="coloc_abf",
            runner={
                "type": "python",
                "module": "mrbigr.mcp.runners",
                "function": "coloc_abf_runner",
                "kwargs": {
                    "assoc_file_1": str(assoc_file_1), "assoc_file_2": str(assoc_file_2),
                    "chrom": str(chrom), "start": int(start), "end": int(end),
                    "output_dir": str(out_dir), "output_name": output_name,
                    "n1": int(n1) if n1 is not None else None, "n2": int(n2) if n2 is not None else None,
                    "sdy1": float(sdy1) if sdy1 is not None else None,
                    "sdy2": float(sdy2) if sdy2 is not None else None,
                    "p1": float(p1), "p2": float(p2), "p12": float(p12),
                },
            },
            output_dir=str(out_dir),
            output_name=output_name,
            expected_files=[summary_json],
            completion_marker={"type": "file_nonempty"},
            eta_seconds=120,
        )
        return start_or_poll(spec)

    register_wait_for_job(mcp)


def main() -> None:
    from fastmcp import FastMCP
    mcp = FastMCP("mr_mcp")
    register(mcp)
    mcp.run()


if __name__ == "__main__":
    main()
