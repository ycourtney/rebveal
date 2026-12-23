"""Regression tests for defect C3: phi has to be a dispersion estimate.

The estimator this replaces selected its fitting cells as
``bcell_vec[k][TEST_IDX].sum() == MIN_LATENCY_UMI`` -- the response variable,
pinned to exactly 2. With ``obs`` a constant vector of 2s the Pearson residual

    sum((obs - pred)**2 / max(pred, 0.01)) / max(len(obs) - 2, 1)

collapses to ``mean_i (2 - pred_i)^2 / pred_i``, a deterministic function of
``pred``. The data's dispersion never entered. Measured on the generator in
this file (`test_the_old_estimator_is_blind_to_dispersion` re-runs it):

    ambient pred_lat   phi_hat   after clip
        0.05            76.8       10.0  (MAX_PHI)
        0.30             9.6        9.6
        1.00             1.00       1.00
        2.00             0.00       1.0  (MIN_PHI)

Backwards: clean samples got the heaviest-tailed null and were the LEAST
sensitive, dirty samples got plain Poisson and were the most permissive. On a
clean cohort (ambient 0.09) phi saturated at 10 and a cell carrying 21 latency
UMIs got p_enrich = 0.029 -- uncallable. At phi = 1 the same cell gets 6e-40.

The replacement is an NB1 (Var = phi*mu) fit over the FULL range of non-B
cells: true negatives, unconditioned on the response.
"""
from __future__ import annotations

import numpy as np
import pytest

from rebveal._call_internal import (
    MAX_PHI,
    MIN_EXPECTED_FOR_DISPERSION,
    MIN_LATENCY_UMI,
    MIN_NONB_FOR_DISPERSION,
    MIN_PHI,
    estimate_dispersion,
    nb1_dispersion_mle,
    nb1_dispersion_mom,
    nb_conditional_sf,
)

N_GENES = 8


# --------------------------------------------------------------------------
# generators
# --------------------------------------------------------------------------
def _nb1_counts(mu, phi, rng):
    """Draw NB1: Var = phi * mu. phi == 1 is exactly Poisson."""
    mu = np.asarray(mu, dtype=float)
    if phi <= 1.0 + 1e-9:
        return rng.poisson(mu).astype(float)
    return rng.poisson(rng.gamma(mu / (phi - 1.0), phi - 1.0)).astype(float)


def _negatives(pred_lat, phi_true, n_cells, seed=0):
    """Non-B cells: latency UMI totals and their GLM-predicted ambient rates.

    Depth varies lognormally the way real libraries do, so mu is a vector and
    the estimator has to cope with heteroscedasticity rather than a constant.
    """
    rng = np.random.default_rng(seed)
    depth = rng.lognormal(8.3, 0.45, size=n_cells)
    mu = pred_lat * (depth / np.exp(8.3))
    return _nb1_counts(mu, phi_true, rng), mu


def _old_phi(obs, pred):
    """The pre-fix estimator, verbatim from _call_internal.py:1909."""
    return float(np.sum((obs - pred) ** 2 / np.maximum(pred, 0.01))
                 / max(len(obs) - 2, 1))


def _old_phi_on_cohort(pred_lat, phi_true, n_cells=400_000, seed=1):
    """Run the OLD selection rule and formula end to end on a simulated sample."""
    rng = np.random.default_rng(seed)
    lam = np.full(N_GENES, pred_lat / N_GENES)
    Y = _nb1_counts(np.broadcast_to(lam, (n_cells, N_GENES)), phi_true, rng)
    tot = Y.sum(axis=1)
    sel = tot[tot == MIN_LATENCY_UMI]          # the defect: obs pinned to 2
    if len(sel) < 50:                          # the caller's own widening step
        sel = tot[(tot >= MIN_LATENCY_UMI) & (tot <= 3)]
    if len(sel) < 20:
        return 1.0                             # the caller's silent default
    return float(np.clip(_old_phi(sel, np.full(len(sel), pred_lat)),
                         MIN_PHI, MAX_PHI))


# --------------------------------------------------------------------------
# the defect, pinned so it cannot come back unnoticed
# --------------------------------------------------------------------------
@pytest.mark.parametrize("pred_lat", [0.05, 0.30, 1.00, 2.00])
def test_the_old_estimator_is_blind_to_dispersion(pred_lat):
    """Same ambient, phi_true 1 vs 5: the old estimator returns the same number.

    This is the whole defect in one assertion. If a future estimator ever
    reproduces it, this test says so.
    """
    at_1 = _old_phi_on_cohort(pred_lat, 1.0)
    at_5 = _old_phi_on_cohort(pred_lat, 5.0)
    assert at_1 == pytest.approx(at_5, rel=0.02), (
        "fixture broken: the old estimator is supposed to be deterministic in "
        "pred alone")

    y1, mu1 = _negatives(pred_lat, 1.0, 60_000, seed=3)
    y5, mu5 = _negatives(pred_lat, 5.0, 60_000, seed=3)
    got_1 = estimate_dispersion(y1, mu1).phi
    got_5 = estimate_dispersion(y5, mu5).phi
    assert got_5 > got_1 + 1.0, (
        f"the new estimator must SEE the dispersion: phi_true 1 -> {got_1:.2f}, "
        f"phi_true 5 -> {got_5:.2f}")


def test_the_old_estimator_runs_backwards_in_ambient():
    """Cleaner sample -> heavier-tailed null. Exactly the wrong direction.

    Pinned because it is the reason a clean cohort was the hardest place to
    call anything, and because a reader deserves the measured numbers.
    """
    ladder = [(0.05, 10.0), (0.30, 9.6), (1.00, 1.0), (2.00, 1.0)]
    got = []
    for pred_lat, expected in ladder:
        phi = _old_phi_on_cohort(pred_lat, 1.0)
        assert phi == pytest.approx(expected, rel=0.05), (
            f"old estimator at pred_lat={pred_lat} gave {phi:.2f}, "
            f"documented {expected}")
        got.append(phi)
    assert got == sorted(got, reverse=True), (
        f"the documented failure is monotone-decreasing in ambient; got {got}")


def test_new_estimator_is_not_monotone_decreasing_in_ambient():
    """phi_hat must track the DATA's dispersion, not the sample's cleanliness.

    Hold phi_true fixed and sweep the ambient level over 40x. The old
    estimator swept 10 -> 1 across this range. The new one must stay put.
    """
    for phi_true in (1.0, 3.0):
        got = [estimate_dispersion(*_negatives(pred, phi_true, 40_000, seed=9)).phi
               for pred in (0.05, 0.30, 1.00, 2.00)]
        assert all(abs(g - phi_true) < 0.25 * phi_true + 0.15 for g in got), (
            f"phi_true={phi_true} recovered as {[round(g, 2) for g in got]} "
            f"across ambient 0.05..2.0")
        # and specifically: not the old monotone-decreasing ladder
        assert not (got == sorted(got, reverse=True) and got[0] > 2 * got[-1]), (
            f"phi_hat still falls with ambient: {got}")


# --------------------------------------------------------------------------
# does it recover a known phi?
# --------------------------------------------------------------------------
@pytest.mark.parametrize("phi_true", [1.0, 2.0, 5.0])
@pytest.mark.parametrize("pred_lat", [0.09, 0.5, 2.0])
def test_phi_recovery_within_20_percent(phi_true, pred_lat):
    """Simulate at a known NB1 phi, get it back to ~20%.

    Averaged over 6 replicate cohorts: a single 20,000-cell draw at ambient
    0.09 carries only ~2,000 expected ambient UMIs, so one replicate is noisy
    by construction. The estimator has to be unbiased, not clairvoyant.
    """
    ests = [estimate_dispersion(*_negatives(pred_lat, phi_true, 20_000, seed=s)).phi
            for s in range(6)]
    mean = float(np.mean(ests))
    assert mean == pytest.approx(phi_true, rel=0.20), (
        f"phi_true={phi_true} at ambient {pred_lat}: recovered {mean:.2f} "
        f"from {[round(e, 2) for e in ests]}")


@pytest.mark.parametrize("phi_true", [1.0, 2.0, 5.0])
def test_mom_and_mle_agree_when_there_is_information(phi_true):
    """Two independent estimators of the same quantity. Both must land."""
    y, mu = _negatives(0.5, phi_true, 60_000, seed=21)
    mom = nb1_dispersion_mom(y, mu)
    mle = nb1_dispersion_mle(y, mu)
    assert mom == pytest.approx(phi_true, rel=0.20), f"MoM {mom:.2f}"
    assert mle == pytest.approx(phi_true, rel=0.20), f"MLE {mle:.2f}"
    assert abs(mom - mle) < 0.25 * phi_true


def test_estimator_never_returns_below_poisson():
    """phi < 1 is not a thing in NB1. The old formula returned 0.00 at pred=2."""
    for pred_lat in (0.05, 0.3, 1.0, 2.0, 6.0):
        est = estimate_dispersion(*_negatives(pred_lat, 1.0, 30_000, seed=4))
        assert est.phi >= MIN_PHI
        assert est.phi <= MAX_PHI


def test_estimator_is_not_a_function_of_pred_alone():
    """Freeze mu, vary only the counts. The answer must move."""
    mu = np.full(50_000, 0.3)
    rng = np.random.default_rng(77)
    a = estimate_dispersion(_nb1_counts(mu, 1.0, rng), mu).phi
    b = estimate_dispersion(_nb1_counts(mu, 4.0, rng), mu).phi
    assert b > 2.0 * a, f"identical mu, different data, phi {a:.2f} vs {b:.2f}"


# --------------------------------------------------------------------------
# small samples: say so, do not default silently
# --------------------------------------------------------------------------
def test_too_few_cells_is_reported_not_defaulted():
    """Below MIN_NONB_FOR_DISPERSION the answer is 'I do not know'."""
    y, mu = _negatives(0.3, 3.0, MIN_NONB_FOR_DISPERSION - 1, seed=6)
    est = estimate_dispersion(y, mu)
    assert est.source == "insufficient_data"
    assert est.method == "none"
    assert est.n_cells == MIN_NONB_FOR_DISPERSION - 1
    assert est.phi == MIN_PHI, "the fallback value is still Poisson..."
    assert not est.ok, "...but it is flagged, not silent"


def test_too_little_expected_signal_is_reported_not_defaulted():
    """Enough cells, no counts. 10,000 cells at ambient 1e-6 know nothing."""
    y, mu = _negatives(1e-6, 5.0, 10_000, seed=8)
    est = estimate_dispersion(y, mu)
    assert est.source == "insufficient_data"
    assert est.expected_total < MIN_EXPECTED_FOR_DISPERSION
    assert not est.ok


def test_sufficient_information_is_reported_as_such():
    y, mu = _negatives(0.3, 2.0, 20_000, seed=10)
    est = estimate_dispersion(y, mu, source="non_b_cells")
    assert est.ok and est.source == "non_b_cells"
    assert est.method == "nb1_mle"
    assert est.n_cells == 20_000
    assert est.expected_total >= MIN_EXPECTED_FOR_DISPERSION


def test_clipping_is_recorded_rather_than_hidden():
    """A saturated estimate is a different statement from a fitted one."""
    y, mu = _negatives(0.5, 40.0, 40_000, seed=12)
    est = estimate_dispersion(y, mu)
    assert est.phi == MAX_PHI
    assert est.clipped and est.raw_phi > MAX_PHI


def test_estimate_is_serialisable_for_summary_json():
    """Provenance has to be able to write it out."""
    import json

    y, mu = _negatives(0.3, 2.0, 5_000, seed=13)
    d = estimate_dispersion(y, mu, source="non_b_cells").as_dict()
    json.dumps(d)
    for k in ("phi", "raw_phi", "source", "method", "n_cells",
              "expected_total", "clipped", "ok"):
        assert k in d, k


# --------------------------------------------------------------------------
# the consequence the whole thing exists for
# --------------------------------------------------------------------------
def test_a_clean_sample_can_call_an_obvious_positive():
    """21 latency UMIs against ambient 0.09 must not come back at p = 0.03.

    Measured with the old estimator, which saturated at MAX_PHI on this
    cohort: p_enrich = 0.0285. With a real estimate of a genuinely Poisson
    ambient it is 5e-40.
    """
    y, mu = _negatives(0.09, 1.0, 20_000, seed=14)
    est = estimate_dispersion(y, mu)
    p_new = nb_conditional_sf(21, 0.09, est.phi, MIN_LATENCY_UMI)
    p_old = nb_conditional_sf(21, 0.09, MAX_PHI, MIN_LATENCY_UMI)
    assert p_old > 0.01, f"fixture check: old phi gave p={p_old:.4f}"
    assert p_new < 1e-20, (
        f"p_enrich = {p_new:.3g} at phi_hat = {est.phi:.2f}; a 230x-over-ambient "
        f"cell is still uncallable")


def test_a_genuinely_overdispersed_sample_still_gets_a_heavy_null():
    """The fix must not simply hand everyone Poisson.

    Where the ambient really is overdispersed, phi has to rise and the same
    observation has to become weaker evidence. Otherwise this trades one
    direction of miscalibration for the other.
    """
    y, mu = _negatives(0.09, 5.0, 60_000, seed=15)
    est = estimate_dispersion(y, mu)
    assert est.phi > 3.0, f"overdispersion not detected: phi={est.phi:.2f}"
    p_disp = nb_conditional_sf(21, 0.09, est.phi, MIN_LATENCY_UMI)
    y2, mu2 = _negatives(0.09, 1.0, 60_000, seed=15)
    p_clean = nb_conditional_sf(21, 0.09, estimate_dispersion(y2, mu2).phi,
                                MIN_LATENCY_UMI)
    assert p_disp > 1e3 * p_clean
