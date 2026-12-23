"""The calibration plot must not take a finished run down with it.

`_call_internal.main` draws `v10_calibration.png` last, after every result
file is written. It histogrammed the p-values with `bins=50` and no range, so
numpy derived the bin edges from the data. When the p-values all sit within a
few ulp of each other, 50 distinct edges cannot exist and numpy raises:

    ValueError: Too many bins for data range. Cannot create 50 finite-sized bins.

The caller then exited 1 on a run whose calls were already complete and
correct. Seen in CI on one of two identical 3.11 jobs
(`test_stats_dispersion_cohort`, 4 errors), so it depends on floating-point
noise in the p-values and will reappear at random.

P-values live on [0, 1]. Binning over that fixed range cannot fail, and it is
also what the plot's own reference line (n / 50, the uniform expectation)
already assumes.
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from rebveal._call_internal import PVALUE_HIST_BINS, pvalue_histogram


def _counts(pvals) -> np.ndarray:
    fig, ax = plt.subplots()
    try:
        return np.asarray(pvalue_histogram(ax, pvals, color="steelblue"))
    finally:
        plt.close(fig)


def test_pvalues_within_a_few_ulp_do_not_raise():
    counts = _counts(np.array([0.5, 0.5 + 1.2e-16, 0.5 + 2.3e-16]))
    assert counts.sum() == 3


def test_identical_pvalues_do_not_raise():
    assert _counts(np.full(40, 1.0)).sum() == 40


def test_bins_span_zero_to_one_whatever_the_data():
    """Otherwise the n / 50 uniform reference line means nothing."""
    counts = _counts(np.array([0.01, 0.99]))
    assert len(counts) == PVALUE_HIST_BINS == 50
    assert counts[0] == 1 and counts[-1] == 1


def test_an_ordinary_spread_is_binned_as_before():
    rng = np.random.default_rng(0)
    assert _counts(rng.uniform(size=1000)).sum() == 1000
