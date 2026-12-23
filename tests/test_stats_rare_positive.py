"""Regression tests for defect C5: one infected cell in 20,000 must be callable.

A rank-based Monte-Carlo p-value on N simulations cannot go below 0.5/N. With
N_SIM = 100,000 that floor is 5e-6, and Benjamini-Hochberg across 20,000
candidates multiplies the smallest p by 20,000/1:

    5e-6 * 20000 = 0.10

So the single most extreme cell in a 20,000-cell sample got adjusted p = 0.10
no matter how extreme its evidence was, and could never clear FDR 0.01. That is
not a property of the data -- it is a property of the simulation grid. It also
undoes the claim the tool is built to support: a cohort "zero" is only a
measurement if a genuine single positive would have been seen.

Two fixes, both tested here:
  - the enrichment p-value is analytic (NB survival function), so it has no
    floor at all;
  - composition / D_total p-values below the grid are extrapolated with a
    generalized-Pareto fit to the simulated null's upper tail.
"""
from __future__ import annotations

import numpy as np
import pytest

from rebveal._call_internal import (
    MIN_LATENCY_UMI,
    N_SIM,
    bh_fdr,
    compute_composition_deviance,
    gpd_tail_pvalue,
    mc_pvalue,
    nb_conditional_sf,
    simulate_composition_null,
    simulate_null_batch,
)

N_CANDIDATES = 20_000
FDR_TARGET = 0.01


def test_monte_carlo_floor_alone_makes_one_in_20000_uncallable():
    """Pin the arithmetic that motivates everything else in this file.

    Not a test of rebveal -- a test of the claim. If the floor were survivable,
    the rest of this file would be pointless.
    """
    floor = 0.5 / N_SIM
    pvals = np.full(N_CANDIDATES, 0.5)
    pvals[0] = floor
    adjusted = bh_fdr(pvals)
    assert adjusted[0] == pytest.approx(floor * N_CANDIDATES)
    assert adjusted[0] > FDR_TARGET, (
        "the premise of C5 no longer holds; re-derive the constants")


def test_planted_positive_is_recoverable_via_enrichment():
    """One obviously-infected cell among 20,000 nulls survives BH at FDR 0.01.

    Enrichment arm. The planted cell carries 25 latency UMIs where ambient
    predicts 0.3; every other cell is drawn from that same ambient null and
    filtered exactly the way the caller filters (obs_lat >= MIN_LATENCY_UMI).
    """
    rng = np.random.default_rng(20260804)
    pred_lat, phi, n_genes = 0.3, 1.0, 8
    p = np.ones(n_genes) / n_genes

    # 20,000 candidates drawn from the null, conditioned like the caller does
    bg = []
    while len(bg) < N_CANDIDATES - 1:
        draw = rng.poisson(pred_lat * p, size=(200_000, n_genes)).sum(axis=1)
        bg.extend(draw[draw >= MIN_LATENCY_UMI].tolist())
    totals = np.array(bg[:N_CANDIDATES - 1] + [25], dtype=float)

    pvals = np.array([nb_conditional_sf(t, pred_lat, phi, MIN_LATENCY_UMI)
                      for t in totals])
    adjusted = bh_fdr(pvals)

    planted = adjusted[-1]
    assert planted < FDR_TARGET, (
        f"planted single positive got adjusted p={planted:.3g}; C5 is back")
    # and the null cells are not swept up with it
    n_false = int((adjusted[:-1] < FDR_TARGET).sum())
    assert n_false <= 5, f"{n_false} of 19,999 true nulls also called"


def test_planted_positive_is_recoverable_via_composition():
    """Same, for the composition arm, which needs the GPD tail fit.

    The planted cell puts all 12 of its UMIs on one of 8 equiprobable ambient
    genes. Its composition deviance sits far past the top of a 100,000-draw
    simulated null, so a rank-based p-value bottoms out at the grid and BH
    turns it into 0.1. The GPD extrapolation reads the tail off the fitted
    model instead.
    """
    n_genes = 8
    p = np.ones(n_genes) / n_genes
    obs_lat = 12

    np.random.seed(3)
    null = simulate_composition_null(obs_lat, N_SIM, p)

    y = np.zeros(n_genes)
    y[0] = obs_lat
    d_planted = compute_composition_deviance(y, float(obs_lat), p, n_genes)
    assert d_planted > null.max(), "fixture is not past the simulation grid"

    p_planted = mc_pvalue(null, d_planted)
    assert p_planted < 0.5 / N_SIM, (
        "GPD extrapolation did not go past the Monte-Carlo floor")
    assert p_planted * N_CANDIDATES < FDR_TARGET, (
        f"BH-adjusted {p_planted * N_CANDIDATES:.3g} still fails FDR "
        f"{FDR_TARGET}")


def test_planted_positive_is_recoverable_via_combined_deviance():
    """Same, for the combined D_total arm."""
    n_genes = 8
    pred_lat = 0.3
    p = np.ones(n_genes) / n_genes
    lam = pred_lat * p

    np.random.seed(11)
    null = simulate_null_batch(lam, N_SIM, n_genes, phi=1.0,
                               min_total=MIN_LATENCY_UMI)

    y = np.zeros(n_genes)
    y[0] = 15.0
    lam_s = np.maximum(lam, 1e-10)
    d_planted = float(np.maximum(
        np.where(y > 0, 2 * (y * np.log(np.maximum(y, 1e-300) / lam_s) - (y - lam_s)),
                 2 * lam_s), 0.0).sum())
    assert d_planted > null.max(), "fixture is not past the simulation grid"

    p_planted = mc_pvalue(null, d_planted)
    assert p_planted * N_CANDIDATES < FDR_TARGET


# --------------------------------------------------------------------------
# the extrapolator itself
# --------------------------------------------------------------------------
def test_mc_pvalue_matches_empirical_where_the_grid_is_adequate():
    """No extrapolation when there is nothing to extrapolate.

    With >= GPD_EMPIRICAL_MIN_HITS exceedances the empirical rank estimate is
    fine and must be used unchanged -- the GPD is a tail device, not a
    replacement for counting.
    """
    rng = np.random.default_rng(5)
    null = np.sort(rng.chisquare(4, size=100_000))
    for q in (0.5, 0.9, 0.99, 0.999):
        stat = float(np.quantile(null, q))
        assert mc_pvalue(null, stat) == pytest.approx(1.0 - q, abs=2e-3)


def test_gpd_extrapolation_recovers_a_known_tail():
    """Against a distribution whose tail we can compute exactly.

    chi2(4) has a closed-form survival function. Simulate 100,000 draws, then
    ask for a p-value at a quantile far past the largest of them and check the
    extrapolation lands within a factor of ~4 of truth. A factor of 4 sounds
    loose; the alternative is a factor of 20,000 (the BH multiplier against a
    hard floor), which is what this replaces.
    """
    from scipy import stats as sp_stats

    rng = np.random.default_rng(17)
    null = np.sort(rng.chisquare(4, size=100_000))
    for true_p in (1e-6, 1e-7, 1e-8):
        stat = float(sp_stats.chi2.isf(true_p, 4))
        est = gpd_tail_pvalue(null, stat)
        assert est is not None, f"refused to extrapolate at p={true_p}"
        assert 0.25 * true_p < est < 4.0 * true_p, (
            f"true {true_p:.2e}, estimated {est:.2e}")


def test_gpd_extrapolation_against_an_exactly_computable_discrete_tail():
    """The one case where the true answer is available in closed form.

    Composition deviance of N UMIs over k equiprobable ambient genes is
    maximised exactly when all N land on one gene, and that happens with
    probability k * (1/k)^N. For N = 12, k = 8 that is 8^-11 = 1.164e-10,
    roughly four orders of magnitude past a 100,000-draw grid. Requires the
    extrapolation to be within two orders of magnitude and, preferably,
    conservative.
    """
    n_genes, obs_lat = 8, 12
    p = np.ones(n_genes) / n_genes
    np.random.seed(3)
    null = simulate_composition_null(obs_lat, N_SIM, p)

    y = np.zeros(n_genes)
    y[0] = obs_lat
    d_max = compute_composition_deviance(y, float(obs_lat), p, n_genes)
    truth = n_genes * (1.0 / n_genes) ** obs_lat

    est = mc_pvalue(null, d_max)
    assert 0.01 * truth < est < 100.0 * truth, (
        f"exact tail {truth:.3e}, extrapolated {est:.3e}")
    assert est >= truth, "extrapolation should not understate a known tail here"


def test_gpd_declines_rather_than_guessing():
    """Returns None instead of inventing a number when it cannot fit."""
    assert gpd_tail_pvalue(np.sort(np.random.default_rng(1).random(50)), 5.0) is None
    null = np.sort(np.random.default_rng(1).chisquare(3, size=100_000))
    # a statistic inside the body of the distribution is not a tail question
    assert gpd_tail_pvalue(null, float(np.quantile(null, 0.5))) is None


def test_mc_pvalue_is_monotone_and_never_zero():
    rng = np.random.default_rng(2)
    null = np.sort(rng.chisquare(5, size=100_000))
    prev = 1.1
    for stat in np.linspace(0.0, float(null.max()) * 4.0, 60):
        p = mc_pvalue(null, float(stat))
        assert 0.0 < p <= 1.0
        assert p <= prev + 1e-12
        prev = p


def test_mc_pvalue_never_claims_more_than_the_grid_supports_at_the_boundary():
    """The extrapolated p cannot exceed the empirical bound it replaces."""
    rng = np.random.default_rng(9)
    null = np.sort(rng.chisquare(4, size=100_000))
    stat = float(np.quantile(null, 0.99995))
    assert mc_pvalue(null, stat) <= 10.0 / len(null) + 1e-12
