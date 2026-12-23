"""An ambient expectation cannot exceed what the cells actually carry.

WHY THIS EXISTS -- a fix that looked right and was not
------------------------------------------------------
Ambient EBV really does scale about linearly with depth WITHIN empty droplets,
because an empty droplet's depth IS its soup. Filtering LCL2's 29,799 empties to
>=10 host UMI drops 2,551 near-empty barcodes and moves the fitted slope from
0.099 to 1.010, which looks like recovering the physically correct relationship.

It is a category error. A CELL's depth is mostly its own transcriptome; the soup
it captured is the same absolute volume any droplet captures. So ambient in a
cell is roughly CONSTANT, not scaled by that cell's depth, and the within-empties
slope must not be extrapolated across a 25x depth gap.

Measured on the spike-in ladder:

    slope 0.099 (as shipped)  ambient 1.12 at cell depth   recall 55%   FPR 0.140%
    slope 1.010 (filtered)    ambient 16.81                recall 1.4%  FPR 0.010%

and 16.81 is impossible on its face: LCL2 is ~100% infected and its cells carry
5.13 latency molecules in TOTAL. Ambient is a component of that number, so it
cannot be three times larger than it.

The guard turns that impossibility into something the code checks, so the next
plausible-looking recalibration cannot quietly zero the caller.
"""

from __future__ import annotations

import numpy as np

from rebveal._call_internal import ambient_fit_is_possible, fit_ambient_glm


def test_a_prediction_above_the_observed_load_is_rejected():
    """The LCL2 case, with its real numbers."""
    ld_cells = np.log(np.full(5000, 4127.0) + 1)
    observed = np.full(5000, 5.13)          # ~100% infected cells, total load
    impossible = (np.log(16.81), 0.0)       # ambient predicted at 16.81
    assert not ambient_fit_is_possible(impossible, ld_cells, observed)


def test_a_plausible_prediction_is_accepted():
    ld_cells = np.log(np.full(5000, 4127.0) + 1)
    observed = np.full(5000, 5.13)
    plausible = (np.log(1.12), 0.0)
    assert ambient_fit_is_possible(plausible, ld_cells, observed)


def test_guard_does_not_fire_on_a_genuinely_low_prevalence_sample():
    """Most cells sitting at ambient is normal, not a broken fit.

    At 1 EBV+ per 10,000 the observed distribution is almost entirely ambient,
    and the guard must not read that as impossible.
    """
    rng = np.random.default_rng(0)
    observed = rng.poisson(0.8, size=20_000).astype(float)
    ld_cells = np.log(rng.uniform(3000, 6000, size=20_000) + 1)
    at_ambient = (np.log(0.8), 0.0)
    assert ambient_fit_is_possible(at_ambient, ld_cells, observed)


def test_guard_is_skipped_when_there_is_nothing_to_compare_against():
    assert ambient_fit_is_possible((0.0, 0.0), None, None)
    assert ambient_fit_is_possible((0.0, 0.0), np.array([]), np.array([]))


def test_an_impossible_empty_droplet_fit_falls_back_rather_than_shipping():
    """End to end: the caller must not adopt a fit the guard rejects."""
    rng = np.random.default_rng(1)
    # Empties at low depth whose slope extrapolates absurdly upward.
    d_empty = rng.uniform(50, 400, size=20_000)
    y_empty = rng.poisson(0.005 * d_empty).astype(float)
    # Cells 20x deeper, carrying a modest real load.
    d_cell = rng.uniform(4000, 8000, size=5_000)
    y_cell = rng.poisson(5.0, size=5_000).astype(float)

    _coef, source, _n = fit_ambient_glm(
        None, None, y_cell, np.log(d_cell + 1),
        y_empty=y_empty, ld_empty=np.log(d_empty + 1),
        observed_test=y_cell,
    )
    assert source == "b_cells_trimmed", (
        "an ambient fit predicting more than the cells carry must be refused, "
        f"got source={source}"
    )
