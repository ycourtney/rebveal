"""Regression tests for defect C1: the ambient null must be fit on negatives.

The latency GLM predicts how much ambient EBV a cell of a given library size
should carry. That prediction IS the null the T3 test is measured against. It
used to be fit on all B cells with no trimming -- the very cells under test --
so any real infection pulled the expectation up towards itself. The test then
asks "is this cell unusual compared to a population that includes this cell",
and the answer trends to no exactly as prevalence rises.

Non-B cells cannot harbour EBV. Whatever latency UMIs they carry are ambient by
construction, which makes them the correct fitting population. `calibrate_threshold`
had always used them; the main pipeline had not.
"""
from __future__ import annotations

import numpy as np
import pytest

from rebveal._call_internal import MIN_NONB_FOR_GLM, fit_ambient_glm, fit_poisson_glm


def _cohort(n_neg, n_pos_bcells, prevalence, ambient_a=-9.0, ambient_b=0.9,
            infected_load=30.0, seed=0):
    """Non-B cells (pure ambient) + B cells (ambient plus a positive fraction)."""
    rng = np.random.default_rng(seed)
    depth_neg = rng.lognormal(8.3, 0.45, size=n_neg)
    ld_neg = np.log(depth_neg + 1)
    y_neg = rng.poisson(np.exp(ambient_a + ambient_b * ld_neg))

    depth_b = rng.lognormal(8.3, 0.45, size=n_pos_bcells)
    ld_b = np.log(depth_b + 1)
    y_b = rng.poisson(np.exp(ambient_a + ambient_b * ld_b)).astype(float)
    n_infected = int(round(prevalence * n_pos_bcells))
    if n_infected:
        idx = rng.choice(n_pos_bcells, size=n_infected, replace=False)
        y_b[idx] += rng.poisson(infected_load, size=n_infected)
    return y_neg.astype(float), ld_neg, y_b, ld_b


def _predict(coef, ld):
    return np.exp(coef[0] + coef[1] * ld)


@pytest.mark.parametrize("prevalence", [0.05, 0.25, 1.0])
def test_nonb_fit_is_immune_to_prevalence_among_the_cells_under_test(prevalence):
    """The fitted ambient rate must not move when B cells become infected.

    Simulated inflation of the OLD behaviour (untrimmed fit on all B cells),
    same generator: 5.6x at 5% prevalence, 96.8x at 100%.
    """
    y_neg, ld_neg, y_b, ld_b = _cohort(4000, 4000, prevalence, seed=42)

    coef_fixed, source, n_fit = fit_ambient_glm(y_neg, ld_neg, y_b, ld_b)
    assert source == 'non_b_cells' and n_fit == 4000

    coef_old = fit_poisson_glm(y_b, ld_b, quantile=1.0)     # the C1 behaviour

    grid = np.log(np.array([2000.0, 5000.0, 12000.0]) + 1)
    truth = np.exp(-9.0 + 0.9 * grid)
    fixed = _predict(coef_fixed, grid)
    old = _predict(coef_old, grid)

    assert np.all(fixed / truth < 1.5), (
        f"non-B fit drifted: {fixed / truth}")
    if prevalence >= 0.25:
        assert np.all(old / truth > 2.0), (
            f"the old B-cell fit should be visibly inflated at "
            f"prevalence={prevalence}; got {old / truth}")
        assert np.all(fixed < old), "the fix must lower the ambient prediction"


def test_inflation_of_the_old_fit_grows_with_prevalence():
    """The failure mode is monotone in prevalence -- which is why it is nasty.

    It is invisible on a clean cohort and worst on an obligate-positive line
    like LCL2, i.e. exactly where the tool most needs to work.
    """
    grid = np.log(np.array([5000.0]) + 1)
    truth = float(np.exp(-9.0 + 0.9 * grid[0]))
    ratios = []
    for prev in (0.0, 0.05, 0.25, 1.0):
        _, _, y_b, ld_b = _cohort(200, 4000, prev, seed=7)
        ratios.append(float(_predict(fit_poisson_glm(y_b, ld_b, quantile=1.0), grid)[0])
                      / truth)
    assert ratios[0] < 1.5, "no-prevalence sanity check"
    assert ratios == sorted(ratios), f"not monotone in prevalence: {ratios}"
    assert ratios[-1] > 10.0, f"100% prevalence only inflated {ratios[-1]:.1f}x"


def test_falls_back_to_a_trimmed_b_cell_fit_when_no_non_b_cells_exist():
    """Sorted-B-cell cohorts have no negatives. Say so, and trim.

    The fallback is worse than a real negative population and the run records
    which one it used (`glm_latency_source` in summary.json). Trimming at least
    keeps a modest positive fraction from setting its own expectation.
    """
    y_neg, ld_neg, y_b, ld_b = _cohort(4000, 4000, 0.25, seed=3)

    coef, source, n_fit = fit_ambient_glm(np.array([]), np.array([]), y_b, ld_b)
    assert source == 'b_cells_trimmed' and n_fit == len(y_b)

    grid = np.log(np.array([5000.0]) + 1)
    truth = float(np.exp(-9.0 + 0.9 * grid[0]))
    trimmed = float(_predict(coef, grid)[0])
    untrimmed = float(_predict(fit_poisson_glm(y_b, ld_b, quantile=1.0), grid)[0])
    assert trimmed < untrimmed, "trimming must help, even if it cannot fix it"
    assert trimmed / truth < untrimmed / truth


def test_fallback_triggers_below_the_documented_threshold():
    y_neg, ld_neg, y_b, ld_b = _cohort(MIN_NONB_FOR_GLM - 1, 500, 0.1, seed=5)
    _, source, _ = fit_ambient_glm(y_neg, ld_neg, y_b, ld_b)
    assert source == 'b_cells_trimmed'

    y_neg, ld_neg, y_b, ld_b = _cohort(MIN_NONB_FOR_GLM, 500, 0.1, seed=5)
    _, source, _ = fit_ambient_glm(y_neg, ld_neg, y_b, ld_b)
    assert source == 'non_b_cells'


def test_fit_recovers_the_generating_coefficients_from_negatives():
    """Plain sanity: given clean ambient, the GLM finds the truth."""
    y_neg, ld_neg, y_b, ld_b = _cohort(20_000, 100, 0.0, seed=11)
    (a, b), source, _ = fit_ambient_glm(y_neg, ld_neg, y_b, ld_b)
    assert source == 'non_b_cells'
    assert a == pytest.approx(-9.0, abs=0.8)
    assert b == pytest.approx(0.9, abs=0.1)
