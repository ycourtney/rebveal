"""Regression tests for defect C2: the null must be conditioned like the data.

`_call_internal` only ever tests a cell once it already carries
`obs_lat >= MIN_LATENCY_UMI` (= 2). The simulated null therefore has to be
conditioned on that same event. It used to be conditioned on `sum >= 1`, which
loads the null with draws no candidate cell could have produced -- the observed
deviance then looks extreme by comparison and the test over-calls.

`test_type_i_error_at_nominal_rate` is the test that would have caught it:
it draws cells from a KNOWN null, filters them exactly the way the caller does,
and checks that a nominal 0.01 test rejects about 1% of them. Before the fix it
rejected 16% at pred_lat = 0.1.
"""
from __future__ import annotations

import numpy as np
import pytest

from rebveal._call_internal import (
    MIN_LATENCY_UMI,
    _draw_counts,
    _draw_counts_conditional,
    draw_conditional_totals,
    nb_conditional_sf,
    simulate_enrichment_null,
    simulate_null_batch,
)

ALPHA = 0.01
N_SIM = 50_000
N_CELLS = 200_000
N_GENES = 8


# --------------------------------------------------------------------------
# the sampler itself
# --------------------------------------------------------------------------
@pytest.mark.parametrize("lam_total,phi", [(0.3, 1.0), (2.0, 1.0), (2.0, 2.5), (7.0, 3.0)])
def test_conditional_total_sampler_matches_brute_force_rejection(lam_total, phi):
    """The exact tail-inverse-CDF draw agrees with accept/reject.

    Rejection sampling is obviously correct and hopelessly slow in the regime
    that matters, so it is the reference, not the implementation. This is also
    the test that pins the off-by-one: `isf(V) + 1` instead of `isf(V)` shifts
    every draw up by one and passes every "looks conservative" eyeball check.
    """
    k = MIN_LATENCY_UMI
    n_genes = 6
    lam = np.full(n_genes, lam_total / n_genes)

    np.random.seed(4242)
    ref = []
    while len(ref) < 60_000:
        Y = _draw_counts(lam, 400_000, n_genes, phi)
        tot = Y.sum(axis=1)
        ref.extend(tot[tot >= k].tolist())
    ref = np.array(ref[:60_000])

    np.random.seed(4242)
    got = draw_conditional_totals(lam_total, 60_000, phi, k)

    assert got.min() >= k
    assert abs(float(got.mean()) - float(ref.mean())) < 0.06 * float(ref.mean()) + 0.02
    for q in (0.25, 0.5, 0.75, 0.9, 0.99):
        assert abs(float(np.quantile(got, q)) - float(np.quantile(ref, q))) <= 1.0, (
            f"quantile {q} disagrees with rejection sampling")
    # exact pmf on the low counts, where nearly all the mass sits
    for s in range(k, k + 4):
        p_ref = float((ref == s).mean())
        p_got = float((got == s).mean())
        assert abs(p_ref - p_got) < 0.01, f"P(S={s}): {p_got:.4f} vs {p_ref:.4f}"


@pytest.mark.parametrize("phi", [1.0, 2.0])
def test_conditional_count_matrix_respects_the_conditioning(phi):
    """Every simulated row clears the conditioning level; none is wasted."""
    lam = np.full(5, 0.4 / 5)
    np.random.seed(1)
    Y = _draw_counts_conditional(lam, 20_000, 5, phi, MIN_LATENCY_UMI)
    assert Y.shape == (20_000, 5)
    assert (Y.sum(axis=1) >= MIN_LATENCY_UMI).all()
    assert (Y >= 0).all()


def test_conditioning_shifts_the_null_upward():
    """Conditioning on >= 2 must produce a strictly heavier null than >= 1.

    Which is the whole point: the >= 1 null contains single-UMI draws that no
    tested cell could ever be, and those draws make the null look small.
    """
    lam = np.full(N_GENES, 0.3 / N_GENES)
    np.random.seed(7)
    null1 = simulate_null_batch(lam, 40_000, N_GENES, phi=1.0, min_total=1)
    np.random.seed(7)
    null2 = simulate_null_batch(lam, 40_000, N_GENES, phi=1.0, min_total=2)
    assert float(np.median(null2)) > float(np.median(null1))
    assert float(np.quantile(null2, 0.99)) > float(np.quantile(null1, 0.99))


# --------------------------------------------------------------------------
# the property that actually matters
# --------------------------------------------------------------------------
def _type_i_rate(pred_lat, phi, seed, min_total, alpha=ALPHA):
    """Fraction of TRUE-NULL cells a nominal-`alpha` test rejects, / alpha.

    Cells are drawn from the null the caller assumes, then filtered exactly as
    the caller filters them (obs_lat >= MIN_LATENCY_UMI). A correct test returns
    ~1.0; anything meaningfully above 1.0 is over-calling.
    """
    rng = np.random.default_rng(seed)
    p = np.ones(N_GENES) / N_GENES
    lam = pred_lat * p
    if phi <= 1.0 + 1e-6:
        Y = rng.poisson(lam, size=(N_CELLS, N_GENES))
    else:
        G = rng.gamma(lam / (phi - 1.0), phi - 1.0, size=(N_CELLS, N_GENES))
        Y = rng.poisson(G)
    Y = Y[Y.sum(axis=1) >= MIN_LATENCY_UMI].astype(float)
    assert len(Y) > 500, "fixture must select enough cells to estimate a rate"

    np.random.seed(seed)
    null = simulate_null_batch(lam, N_SIM, N_GENES, phi=phi, min_total=min_total)

    lam_s = np.maximum(lam, 1e-10)
    dev = np.maximum(
        np.where(Y > 0,
                 2 * (Y * np.log(np.maximum(Y, 1e-300) / lam_s) - (Y - lam_s)),
                 2 * lam_s), 0.0).sum(axis=1)
    rank = np.searchsorted(null, dev, side='left')
    pvals = np.maximum(1.0 - rank / len(null), 0.5 / len(null))
    return float(np.mean(pvals < alpha)) / alpha


@pytest.mark.parametrize("pred_lat,phi", [
    (0.1, 1.0), (0.3, 1.0), (1.0, 1.0),
    (0.1, 2.0), (0.3, 2.0), (1.0, 2.0),
])
def test_type_i_error_at_nominal_rate(pred_lat, phi):
    """A nominal 0.01 test rejects at most ~0.01 of true nulls.

    THE regression test for C2. Measured before the fix, same harness:
        pred_lat 0.1, phi 1.0 -> 16.1x nominal
        pred_lat 0.3, phi 1.0 ->  3.6x
        pred_lat 1.0, phi 1.0 ->  2.0x
    After: 0.11x, 0.76x, 0.84x. Values below 1.0 are the expected conservatism
    of a discrete statistic at a 1% quantile, not a second bug.
    """
    ratio = _type_i_rate(pred_lat, phi, seed=11, min_total=MIN_LATENCY_UMI)
    assert ratio <= 1.3, (
        f"type-I error {ratio:.2f}x nominal at pred_lat={pred_lat}, phi={phi}")


@pytest.mark.parametrize("pred_lat,phi", [(0.1, 1.0), (0.3, 1.0), (1.0, 1.0), (0.3, 2.0)])
def test_the_old_conditioning_would_still_fail_this_test(pred_lat, phi):
    """A test that cannot fail proves nothing -- show this one can.

    Re-run the identical harness with the pre-fix conditioning (`sum >= 1`) and
    require it to be visibly inflated. If this ever stops failing, the type-I
    test above has gone blind and should be looked at.
    """
    ratio = _type_i_rate(pred_lat, phi, seed=11, min_total=1)
    assert ratio >= 1.6, (
        f"pre-fix conditioning only reached {ratio:.2f}x nominal -- the "
        f"regression test above may no longer discriminate")


@pytest.mark.parametrize("pred_lat,phi", [(0.3, 1.0), (1.0, 2.0), (3.0, 1.5), (8.0, 4.0)])
def test_analytic_enrichment_matches_the_simulated_enrichment_null(pred_lat, phi):
    """The NB1 survival function and the NB1 conditional sampler agree.

    Two independent implementations of the same conditional distribution: one
    analytic (`nb_conditional_sf`, what the caller uses now -- defect C5), one
    by simulation. If they disagree, the file has NOT actually settled on one NB
    parameterisation, which is the specific failure mode that used to be latent
    here (NB1 in `_draw_counts`, NB2 in `nb_sf`, and nothing calling `nb_sf` to
    expose the contradiction).

    Compared on the totals, not on the deviance. The deviance-rank p-value is
    effectively TWO-sided -- D_enrich is large for a total far BELOW pred as
    well as far above -- while the analytic form is one-sided upper. That is a
    deliberate change: having less EBV than ambient is not evidence of
    infection.
    """
    np.random.seed(99)
    totals = draw_conditional_totals(pred_lat, 300_000, phi, MIN_LATENCY_UMI)
    for obs in range(MIN_LATENCY_UMI, MIN_LATENCY_UMI + 15):
        p_sim = float((totals >= obs).mean())
        if p_sim < 1e-3:          # below this the MC estimate is just noise
            break
        p_analytic = nb_conditional_sf(obs, pred_lat, phi, MIN_LATENCY_UMI)
        assert abs(p_sim - p_analytic) < 0.005 + 0.05 * p_analytic, (
            f"obs={obs} pred={pred_lat} phi={phi}: sim={p_sim:.5f} "
            f"analytic={p_analytic:.5f}")


def test_enrichment_null_simulation_is_one_distribution_with_the_analytic_form():
    """Same check, routed through the public `simulate_enrichment_null`.

    Guards the plumbing (gene-splitting, lambda assembly) as well as the
    sampler, by inverting the deviance back to a total in the region where the
    deviance is unambiguously upper-tail.
    """
    pred_lat, phi = 0.4, 1.0
    p = np.ones(N_GENES) / N_GENES
    np.random.seed(5)
    null = simulate_enrichment_null(pred_lat, 200_000, N_GENES, phi, p,
                                    min_total=MIN_LATENCY_UMI)
    # D_enrich at the conditioning floor -- above this, only upper-tail draws
    # can contribute, so the deviance rank IS the one-sided tail.
    d_floor = 2.0 * (MIN_LATENCY_UMI * np.log(MIN_LATENCY_UMI / pred_lat)
                     - (MIN_LATENCY_UMI - pred_lat))
    compared = 0
    for obs in range(MIN_LATENCY_UMI + 1, MIN_LATENCY_UMI + 10):
        dev = 2.0 * (obs * np.log(obs / pred_lat) - (obs - pred_lat))
        if dev <= d_floor:
            continue
        p_sim = float((null >= dev).mean())
        if p_sim < 1e-3:
            break
        compared += 1
        p_analytic = nb_conditional_sf(obs, pred_lat, phi, MIN_LATENCY_UMI)
        assert abs(p_sim - p_analytic) < 0.005 + 0.05 * p_analytic
    assert compared >= 2, "comparison window collapsed; the test proved nothing"


def test_cell_at_the_selection_threshold_has_no_enrichment_evidence():
    """obs_lat == MIN_LATENCY_UMI gives p_enrich exactly 1.

    Not a rounding artifact -- it is what conditioning means. The cell was
    selected because it hit 2 UMIs; showing 2 UMIs is showing nothing further.
    Its evidence, if it has any, is in the composition test.
    """
    for pred in (1e-6, 0.01, 0.5, 4.0):
        for phi in (1.0, 2.0, 5.0):
            assert nb_conditional_sf(MIN_LATENCY_UMI, pred, phi,
                                     MIN_LATENCY_UMI) == pytest.approx(1.0)


def test_enrichment_pvalue_is_monotone_in_observed_count():
    """More latency UMIs is never weaker evidence."""
    prev = 1.1
    for obs in range(MIN_LATENCY_UMI, 40):
        p = nb_conditional_sf(obs, 0.5, 2.0, MIN_LATENCY_UMI)
        assert p <= prev + 1e-12, f"p rose at obs={obs}"
        prev = p
