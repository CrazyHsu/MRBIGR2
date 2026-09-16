"""Shared GWAS summary statistics (genomic inflation, Q-Q quantiles).

Kept free of plotting and I/O so that ``gwas`` and ``vis`` use one definition.
"""
import numpy as np
from scipy import stats

_MEDIAN_CHI2_DF1 = stats.chi2.ppf(0.5, df=1)


def clean_pvalues(pvalues):
    """Return finite p-values in (0, 1] as a float array."""
    p = np.asarray(pvalues, dtype=float).ravel()
    return p[np.isfinite(p) & (p > 0) & (p <= 1)]


def lambda_gc(pvalues):
    """Genomic inflation factor: median observed 1-df chi-square / its null median.

    Uses the survival function so that very small p-values keep full precision.
    Returns ``(lambda_gc, median_chi2, n)``; ``lambda_gc`` is 1.0 when no valid p-values.
    """
    p = clean_pvalues(pvalues)
    if p.size == 0:
        return 1.0, float(_MEDIAN_CHI2_DF1), 0
    median_chi2 = float(np.median(stats.chi2.isf(p, df=1)))
    return median_chi2 / float(_MEDIAN_CHI2_DF1), median_chi2, int(p.size)


def expected_neglog10p(n):
    """Expected -log10(P) under the uniform null for ``n`` sorted tests.

    Uses the (i - 0.5) / n plotting positions, so the largest expected value is
    -log10(0.5 / n) (about 6.61 for 2.04 million tests), never the largest observed value.
    """
    n = int(n)
    if n <= 0:
        return np.empty(0)
    return -np.log10((np.arange(1, n + 1) - 0.5) / n)


def qq_points(pvalues):
    """Return (expected, observed) -log10(P) arrays, both sorted descending."""
    p = np.sort(clean_pvalues(pvalues))
    return expected_neglog10p(p.size), -np.log10(p)
