"""Single-instrument MR statistics (MRBIGR v1 MR_MLM equivalent) and coloc.abf."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

REPO_SRC = Path(__file__).resolve().parent.parent / "src"
if str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from mrbigr.core import mr_single  # noqa: E402


def _v1_mr_mlm(bzx, bzx_se, bzy, bzy_se):
    """Verbatim arithmetic of MRBIGR v1 mr.MR_MLM / var_bXY."""
    bxy = bzy / bzx
    var = bzx_se ** 2 * bzy ** 2 / bzx ** 4 + bzy_se ** 2 / bzx ** 2
    tmr = bxy ** 2 / var
    return bxy, tmr, 1 - chi2.cdf(tmr, 1)


def test_wald_ratio_matches_v1_arithmetic() -> None:
    bzx, bzx_se = np.array([0.8, -1.2, 0.3]), np.array([0.1, 0.2, 0.15])
    bzy, bzy_se = np.array([2.4, 0.5, -0.05]), np.array([0.3, 0.4, 0.2])

    res = mr_single.wald_ratio(bzx, bzx_se, bzy, bzy_se)
    bxy, tmr, p = _v1_mr_mlm(bzx, bzx_se, bzy, bzy_se)

    assert np.allclose(res["b_xy"], bxy)
    assert np.allclose(res["t_mr"], tmr)
    assert np.allclose(res["p_mr"], p)
    assert np.allclose(res["ci95_high"] - res["b_xy"], 1.959964 * res["se_xy"], atol=1e-6)


def test_bh_adjust_matches_statsmodels() -> None:
    from statsmodels.stats.multitest import multipletests

    p = np.array([0.01, 0.04, 0.03, 0.2, 1e-6, np.nan, 0.5])

    ours = mr_single.bh_adjust(p)
    ok = np.isfinite(p)
    ref = multipletests(p[ok], method="fdr_bh")[1]

    assert np.allclose(ours[ok], ref)
    assert np.isnan(ours[~ok]).all()


def test_steiger_direction_and_variance_explained() -> None:
    r2_x = mr_single.variance_explained(1.0, 0.1, 351)   # t = 10
    r2_y = mr_single.variance_explained(0.5, 0.2, 319)   # t = 2.5

    z, p, exposure_first = mr_single.steiger_test(r2_x, 351, r2_y, 319)

    assert np.isclose(r2_x, 100 / (100 + 349))
    assert exposure_first and z > 0 and p < 0.05


def _simulated_scan(rng, n_snps, causal, effect, n=320):
    maf = rng.uniform(0.05, 0.5, n_snps)
    se = 1.0 / np.sqrt(2 * n * maf * (1 - maf))           # sdY = 1
    beta = rng.normal(0, se)
    if causal is not None:
        beta[causal] += effect
    return beta, se, maf


def test_sdy_estimate_recovers_unit_variance() -> None:
    rng = np.random.default_rng(3)
    beta, se, maf = _simulated_scan(rng, 500, None, 0.0)

    assert abs(mr_single.sdy_from_varbeta(se ** 2, maf, 320) - 1.0) < 1e-6


def test_coloc_abf_distinguishes_shared_distinct_and_null_signals() -> None:
    rng = np.random.default_rng(11)
    n_snps = 300
    maf = rng.uniform(0.05, 0.5, n_snps)
    se = 1.0 / np.sqrt(2 * 320 * maf * (1 - maf))

    def scan(causal):
        beta = rng.normal(0, se)
        if causal is not None:
            beta[causal] += 12 * se[causal]
        return beta

    shared, snp_pp = mr_single.coloc_abf(scan(50), se, scan(50), se, maf, 320, 320, sdy1=1, sdy2=1)
    distinct, _ = mr_single.coloc_abf(scan(50), se, scan(200), se, maf, 320, 320, sdy1=1, sdy2=1)
    null, _ = mr_single.coloc_abf(scan(None), se, scan(None), se, maf, 320, 320, sdy1=1, sdy2=1)

    assert shared["PP.H4"] > 0.95 and int(np.argmax(snp_pp)) == 50
    assert distinct["PP.H3"] > 0.95
    assert null["PP.H0"] > 0.5
    for result in (shared, distinct, null):
        assert np.isclose(sum(result[f"PP.H{i}"] for i in range(5)), 1.0)


def test_single_instrument_mr_joins_all_outcomes_and_adjusts() -> None:
    exposure = pd.DataFrame({"trait": ["P1", "P1"], "rs": ["snpA", "snpB"], "beta": [1.0, 0.4],
                             "se": [0.1, 0.1], "af": [0.3, 0.4], "p_wald": [1e-20, 1e-4], "n": [351, 351]})
    outcomes = pd.DataFrame({
        "trait": ["m1", "m2", "m3", "P1", "m1", "m2", "m3"],
        "rs": ["snpA", "snpA", "snpA", "snpA", "snpB", "snpB", "snpB"],
        "beta": [2.0, 0.05, -1.0, 1.0, 0.1, 0.0, 0.2],
        "se": [0.2, 0.2, 0.25, 0.1, 0.2, 0.2, 0.2],
        "af": [0.3] * 7, "p_wald": [1e-15, 0.8, 1e-4, 1e-20, 0.6, 1.0, 0.3], "n": [319] * 7,
    })

    table = mr_single.single_instrument_mr(exposure, outcomes, "P1", instruments=["snpA"])

    assert list(table["outcome"]) == ["m1", "m3", "m2"]           # sorted by p, P1 itself excluded
    assert set(table["instrument"]) == {"snpA"}
    assert (table["n_tests"] == 3).all()
    assert np.allclose(table["p_mr_bonferroni"], np.minimum(table["p_mr"] * 3, 1))
    assert np.isclose(table.loc[0, "f_stat"], 100.0)
    assert np.isclose(table.loc[0, "b_xy"], 2.0)


def _write_gemma_scan(path: Path, rs, pos, af, beta, se, n: int) -> None:
    lines = ["chr\trs\tps\tn_miss\tallele1\tallele0\taf\tbeta\tse\tlogl_H1\tl_remle\tp_wald"]
    for r, p, a, b, s in zip(rs, pos, af, beta, se):
        lines.append(f"1\t{r}\t{p}\t0\tA\tG\t{a}\t{b}\t{s}\t-1\t1\t0.5")
    lines.append(f"2\tother\t100\t0\tA\tG\t0.3\t0.1\t0.1\t-1\t1\t0.5")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    Path(str(path).replace(".assoc.txt", ".log.txt")).write_text(
        f"## number of analyzed individuals = {n}\n", encoding="utf-8")


def test_coloc_from_assoc_reads_region_and_sample_sizes(tmp_path: Path) -> None:
    rng = np.random.default_rng(5)
    k = 200
    af = rng.uniform(0.05, 0.95, k)
    maf = np.minimum(af, 1 - af)
    se = 1 / np.sqrt(2 * 330 * maf * (1 - maf))
    b1, b2 = rng.normal(0, se), rng.normal(0, se)
    b1[120] += 12 * se[120]
    b2[120] += 12 * se[120]
    rs = [f"chr1.s_{1000 + 10 * i}" for i in range(k)]
    pos = [1000 + 10 * i for i in range(k)]
    _write_gemma_scan(tmp_path / "expr.assoc.txt", rs, pos, af, b1, se, 351)
    _write_gemma_scan(tmp_path / "metab.assoc.txt", rs, pos, af, b2, se, 319)

    summary, per_snp = mr_single.coloc_from_assoc(tmp_path / "expr.assoc.txt", tmp_path / "metab.assoc.txt",
                                                  "1", 1000, 1000 + 10 * (k - 1))

    assert summary["n1"] == 351 and summary["n2"] == 319
    assert summary["nsnps"] == k
    assert summary["top_snp"] == rs[120]
    assert summary["PP.H4"] > 0.9
    assert per_snp.loc[0, "rs"] == rs[120]


def test_read_phenotype_table_selects_traits_from_gz(tmp_path: Path) -> None:
    import gzip

    path = tmp_path / "expr.csv.gz"
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        handle.write(",g1,g2,g3\ns1,0.1,0.2,0.3\ns2,1.1,1.2,1.3\n")

    df = mr_single.read_phenotype_table(path, ["g3", "g1"])

    assert list(df.columns) == ["g3", "g1"]
    assert list(df.index) == ["s1", "s2"]


def test_mr_mcp_tools_build_long_job_specs(monkeypatch, tmp_path: Path) -> None:
    import importlib.util

    server_py = Path(__file__).resolve().parent.parent / "tool-mcps" / "mr_mcp" / "src" / "server.py"
    spec = importlib.util.spec_from_file_location("mr_mcp_single_test", server_py)
    server = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = server
    spec.loader.exec_module(server)
    captured = {}
    monkeypatch.setattr(server, "start_or_poll", lambda job: captured.setdefault(job.kind, job) and {"status": "running"})

    class FakeMCP:
        def __init__(self):
            self.tools = {}

        def tool(self):
            def decorate(fn):
                self.tools[fn.__name__] = fn
                return fn
            return decorate

    fake = FakeMCP()
    server.register(fake)
    fake.tools["run_single_instrument_mr"]("geno", "expr.csv", "P1", "metab.csv", '["chr1.s_48424403"]',
                                           "kin.cXX.txt", str(tmp_path), outcome_traits='["n1555"]')
    fake.tools["run_coloc_abf"]("a.assoc.txt", "b.assoc.txt", 1, "47000000", 50000000, str(tmp_path))

    mr_kwargs = captured["single_mr"].runner["kwargs"]
    assert mr_kwargs["instruments"] == ["chr1.s_48424403"]
    assert mr_kwargs["outcome_traits"] == ["n1555"]
    assert captured["single_mr"].expected_files == [str(tmp_path.resolve() / "single_mr.single_mr.csv")]
    coloc_kwargs = captured["coloc_abf"].runner["kwargs"]
    assert (coloc_kwargs["chrom"], coloc_kwargs["start"], coloc_kwargs["end"]) == ("1", 47000000, 50000000)
