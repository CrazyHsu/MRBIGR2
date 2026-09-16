"""Genomic inflation and Q-Q quantile tests (shared by gwas and vis)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_SRC = Path(__file__).resolve().parent.parent / "src"
if str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from mrbigr.core import gwas, gwas_stats, vis  # noqa: E402


def test_expected_quantiles_use_half_offset_plotting_positions() -> None:
    n = 2_040_959
    expected = gwas_stats.expected_neglog10p(n)

    assert expected.size == n
    assert np.isclose(expected[0], -np.log10(0.5 / n))
    assert 6.6 < expected[0] < 6.62
    assert np.all(np.diff(expected) < 0)


def test_lambda_is_about_one_under_the_null() -> None:
    rng = np.random.default_rng(20260916)
    pvalues = rng.uniform(size=200_000)

    lam, median_chi2, n = gwas_stats.lambda_gc(pvalues)

    assert n == 200_000
    assert abs(lam - 1.0) < 0.02
    assert median_chi2 > 0


def test_lambda_ignores_invalid_values_and_keeps_tiny_pvalues_finite() -> None:
    pvalues = np.array([1e-300, 0.5, 0.5, np.nan, 0.0, 1.5, 0.5])

    lam, median_chi2, n = gwas_stats.lambda_gc(pvalues)

    assert n == 4
    assert np.isfinite(lam)
    assert np.isclose(lam, 1.0)
    assert gwas.calculate_lambda(pvalues) == lam


def test_core_qq_plot_data_uses_shared_quantiles() -> None:
    pvalues = np.array([0.2, 1e-8, 0.5, 0.01])

    data = gwas.qq_plot(pvalues)

    assert np.allclose(data["expected"], gwas_stats.expected_neglog10p(4))
    assert np.isclose(data["observed"][0], 8.0)


def test_vis_qq_plot_x_axis_stops_at_expected_maximum(monkeypatch, tmp_path: Path) -> None:
    import matplotlib.pyplot as plt

    n = 5_000
    pvalues = np.random.default_rng(1).uniform(size=n)
    pvalues[:3] = [1e-30, 1e-20, 1e-12]
    assoc = tmp_path / "trait.assoc.txt"
    assoc.write_text("rs\tp_wald\n" + "".join(f"snp{i}\t{p}\n" for i, p in enumerate(pvalues)), encoding="utf-8")
    monkeypatch.setattr(vis.plt, "close", lambda *args, **kwargs: None)

    out = vis.qq_plot(str(assoc), output_file=str(tmp_path / "qq.png"))

    ax = plt.gcf().axes[0]
    max_expected = -np.log10(0.5 / n)
    assert Path(out).is_file()
    assert ax.get_xlim()[1] <= max_expected * 1.05 + 1e-9
    assert ax.get_ylim()[1] >= 30
    plt.close("all")
