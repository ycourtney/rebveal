"""The ambient null must never be fit on the cells under test.

WHY, WITH THE NUMBER
--------------------
`fit_ambient_glm` already prefers non-B cells and falls back to a trimmed fit on
the B cells themselves. That fallback is circular: the positives set their own
expectation, so the test asks "is this cell unusual compared to a population
containing this cell", and the answer trends to no exactly when prevalence is
high.

Measured end-to-end on LCL2 -- a lymphoblastoid line, so ~100% of its 23,922
cells carry EBV:

    cells with >=2 well-supported EBV molecules   8,065
    T3 calls                                        221   (2.7% of that)
    summary.json: glm_latency_source = b_cells_trimmed
                  n_nonb_cells       = 0
                  threshold          = fallback_uncalibrated_no_nonb_signal

A pure cell line has no non-B cells, so the fallback fires and the null is built
from infected cells.

EMPTY DROPLETS ARE THE MISSING NEGATIVE. They contain only ambient RNA by
definition, they are not under test, and they exist in every droplet run
including pure cell lines. LCL2 has 29,799 of them carrying EBV reads, against
15,682 EBV-bearing cells, and they separate cleanly: mean 0.79 molecules per
empty versus 5.13 per cell, a 6.45x contrast.

PREFERENCE ORDER, and why:
  1. non_b_cells     true negatives at MATCHED host depth. Best available.
  2. empty_droplets  pure ambient, but a lower depth range, so the GLM
                     extrapolates up to cell depth. Weaker than (1), far
                     better than fitting on the positives.
  3. b_cells_trimmed circular. Last resort, and must say so.
"""

from __future__ import annotations

import numpy as np
import pytest

from rebveal._call_internal import fit_ambient_glm


def _ambient(n, rng, rate=0.8, depth=(200, 2000)):
    """Ambient-only barcodes: counts scale with depth, no infection."""
    d = rng.uniform(*depth, size=n)
    y = rng.poisson(rate * d / d.mean(), size=n).astype(float)
    return y, np.log(d + 1)


def _infected(n, rng, depth=(2000, 20000)):
    """Cells that are genuinely positive -- what must NOT define the null."""
    d = rng.uniform(*depth, size=n)
    y = rng.poisson(25.0, size=n).astype(float)
    return y, np.log(d + 1)


def test_non_b_cells_are_preferred_when_present():
    rng = np.random.default_rng(0)
    y_nb, ld_nb = _ambient(5000, rng)
    y_b, ld_b = _infected(5000, rng)
    _coef, source, n = fit_ambient_glm(y_nb, ld_nb, y_b, ld_b)
    assert source == "non_b_cells"
    assert n == 5000


def test_empty_droplets_are_used_when_there_are_no_non_b_cells():
    """The LCL2 case: 0 non-B cells, tens of thousands of empties."""
    rng = np.random.default_rng(1)
    y_empty, ld_empty = _ambient(29_799, rng)
    y_b, ld_b = _infected(15_682, rng)
    _coef, source, n = fit_ambient_glm(
        None, None, y_b, ld_b, y_empty=y_empty, ld_empty=ld_empty
    )
    assert source == "empty_droplets", (
        f"with no non-B cells and 29,799 empties available, the null must come "
        f"from the empties, not the cells under test; got {source}"
    )
    assert n == 29_799


def test_falls_back_to_trimmed_b_only_when_nothing_else_exists():
    rng = np.random.default_rng(2)
    y_b, ld_b = _infected(5000, rng)
    _coef, source, _n = fit_ambient_glm(None, None, y_b, ld_b)
    assert source == "b_cells_trimmed"


def test_too_few_empties_is_not_used():
    """A handful of empties is noise, not a null."""
    rng = np.random.default_rng(3)
    y_empty, ld_empty = _ambient(5, rng)
    y_b, ld_b = _infected(5000, rng)
    _coef, source, _n = fit_ambient_glm(
        None, None, y_b, ld_b, y_empty=y_empty, ld_empty=ld_empty
    )
    assert source == "b_cells_trimmed"


def test_empty_droplet_null_is_lower_than_a_self_fit_null():
    """The whole point: a self-fit null predicts far more ambient.

    If the null built from the positives is not measurably higher than the one
    built from ambient, this change buys nothing and the test should say so.
    """
    rng = np.random.default_rng(4)
    y_empty, ld_empty = _ambient(20_000, rng)
    y_b, ld_b = _infected(10_000, rng)

    (a_e, b_e), src_e, _ = fit_ambient_glm(
        None, None, y_b, ld_b, y_empty=y_empty, ld_empty=ld_empty
    )
    (a_s, b_s), src_s, _ = fit_ambient_glm(None, None, y_b, ld_b)
    assert src_e == "empty_droplets" and src_s == "b_cells_trimmed"

    # Predicted ambient at a typical cell depth.
    ld_cell = float(np.median(ld_b))
    pred_empty = np.exp(a_e + b_e * ld_cell)
    pred_self = np.exp(a_s + b_s * ld_cell)
    assert pred_self > pred_empty, (
        f"self-fit null ({pred_self:.2f}) should exceed the ambient null "
        f"({pred_empty:.2f}); if not, the positives are not inflating it"
    )
