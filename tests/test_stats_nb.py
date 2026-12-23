"""One negative-binomial parameterisation, pinned.

`_call_internal` used to carry two incompatible ones:

  * `_draw_counts` drew NB1 (gamma-Poisson, Var = phi * mu), matching every
    other phi in the file -- MIN_PHI = 1.0, MAX_PHI = 10.0, the Pearson
    estimator, the `dev / phi ~ chi2(1)` scaling, the phi_mult multipliers;
  * `nb_sf` and `calibrate_phi_nb` used NB2 (Var = mu + mu^2/phi), where phi is
    a SIZE parameter and larger phi means a LIGHTER tail -- the opposite
    meaning of the same symbol.

Nothing called the NB2 pair, so the contradiction stayed latent. Wiring the
analytic survival function into the enrichment test (defect C5) would have
fired it immediately and in the wrong direction: the same phi that meant
"heavier tail, be more careful" to the sampler would have meant "lighter tail,
be less careful" to the p-value.

Everything is NB1 now. These tests are what stops it drifting back.
"""
from __future__ import annotations

import numpy as np
import pytest
from scipy import stats as sp_stats

from rebveal._call_internal import (
    _draw_counts,
    calibrate_phi_nb,
    draw_conditional_totals,
    nb_conditional_sf,
    nb_sf,
)


@pytest.mark.parametrize("mu", [0.3, 1.0, 5.0, 40.0])
@pytest.mark.parametrize("phi", [1.0, 1.5, 3.0, 8.0])
def test_sampler_moments_are_nb1(mu, phi):
    """Var / mean == phi, which is what NB1 means."""
    np.random.seed(123)
    n_genes = 4
    lam = np.full(n_genes, mu / n_genes)
    Y = _draw_counts(lam, 150_000, n_genes, phi)
    tot = Y.sum(axis=1).astype(float)
    assert float(tot.mean()) == pytest.approx(mu, rel=0.05)
    assert float(tot.var()) / float(tot.mean()) == pytest.approx(phi, rel=0.08)


@pytest.mark.parametrize("mu", [0.5, 2.0, 12.0])
@pytest.mark.parametrize("phi", [1.0, 2.0, 6.0])
def test_nb_sf_is_the_survival_function_of_what_the_sampler_draws(mu, phi):
    """Analytic and simulated tails agree -- one distribution, two routes."""
    np.random.seed(77)
    n_genes = 5
    lam = np.full(n_genes, mu / n_genes)
    tot = _draw_counts(lam, 150_000, n_genes, phi).sum(axis=1)
    for k in range(1, 25):
        emp = float((tot >= k).mean())
        if emp < 2e-3:
            break
        assert nb_sf(k, mu, phi) == pytest.approx(emp, abs=0.004, rel=0.05), (
            f"P(X >= {k}) mu={mu} phi={phi}")


def test_nb_sf_reduces_to_poisson_at_phi_one():
    for mu in (0.1, 1.0, 7.0):
        for k in (1, 2, 5, 12):
            assert nb_sf(k, mu, 1.0) == pytest.approx(
                float(sp_stats.poisson.sf(k - 1, mu)), rel=1e-12)


def test_larger_phi_means_a_heavier_tail():
    """The direction of phi. Getting this backwards is the whole NB1/NB2 trap.

    Under NB1, phi is a variance-inflation factor: more phi, more dispersion,
    fatter upper tail, LARGER p-values for a fixed observation. Under NB2 the
    same symbol runs the other way, so a caller that mixed them would grow
    strictly more confident exactly as its data grew noisier.
    """
    for mu in (0.3, 2.0, 10.0):
        obs = int(np.ceil(mu * 4)) + 3
        tails = [nb_sf(obs, mu, phi) for phi in (1.0, 2.0, 4.0, 8.0)]
        assert tails == sorted(tails), f"tail not increasing in phi at mu={mu}"


def test_conditional_totals_are_nb1_conditioned():
    """The conditional sampler and the conditional survival function agree."""
    for mu, phi, k in [(0.3, 1.0, 2), (2.0, 3.0, 2), (6.0, 1.0, 2), (1.0, 5.0, 3)]:
        np.random.seed(31)
        tot = draw_conditional_totals(mu, 200_000, phi, k)
        assert tot.min() >= k
        for s in range(k, k + 15):
            emp = float((tot >= s).mean())
            if emp < 2e-3:
                break
            assert nb_conditional_sf(s, mu, phi, k) == pytest.approx(
                emp, abs=0.004, rel=0.05), f"mu={mu} phi={phi} k={k} s={s}"


def test_calibrate_phi_nb_searches_in_the_nb1_direction():
    """Recovers a phi that hits the requested false-positive rate.

    The old NB2 version searched the opposite way: too many false positives
    made it pick a phi with a LIGHTER tail, which produces more false positives
    still. It was dead code, so it never bit; it is live-adjacent now and has
    to be right.
    """
    rng = np.random.default_rng(2026)
    mu, true_phi, n = 3.0, 4.0, 40_000
    expected = np.full(n, mu)
    g = rng.gamma(mu / (true_phi - 1.0), true_phi - 1.0, size=n)
    observed = rng.poisson(g).astype(float)

    phi_hat = calibrate_phi_nb(expected, observed, target_rate=0.01,
                               target_pval=0.01, lo=1.0, hi=60.0)
    achieved = float(np.mean(np.array([nb_sf(o, mu, phi_hat) for o in observed[:5000]]) < 0.01))
    assert 0.003 < achieved < 0.03, (
        f"phi={phi_hat:.2f} gave FP rate {achieved:.4f}, wanted ~0.01")
    # and it landed near the phi that generated the data
    assert 1.5 < phi_hat < 12.0, f"phi_hat={phi_hat:.2f} is not plausible"


def test_nb_sf_edge_cases():
    assert nb_sf(0, 1.0, 1.0) == 1.0
    assert nb_sf(-3, 1.0, 2.0) == 1.0
    assert nb_sf(1, 0.0, 1.0) == 0.0
    assert nb_sf(0, 0.0, 1.0) == 1.0
    assert 0.0 <= nb_conditional_sf(5, 0.001, 1.0, 2) <= 1.0
