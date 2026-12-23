"""Deviance algebra: D_total = D_enrich + D_comp, exactly.

The T3 test's whole design rests on this identity. `D_total` asks "is this
cell's latency vector unusual at all", and the identity says that question
splits cleanly into "is there more EBV here than ambient predicts" (D_enrich,
a function of the total alone) plus "is it the wrong MIX of genes" (D_comp, a
function of the proportions alone, conditional on the total). If the identity
ever stops holding, the decomposed and combined branches of the caller are
answering different questions and the FDR numbers mean nothing.

Algebraically, with lam_g = pred * p_g and sum_g p_g = 1:

    D_total = 2 sum_g [ y_g log(y_g / lam_g) - (y_g - lam_g) ]
            = 2 [ N log(N/pred) - (N - pred) ]  +  2 sum_g y_g log((y_g/N)/p_g)
            = D_enrich + D_comp                    where N = sum_g y_g
"""
from __future__ import annotations

import numpy as np
import pytest

from rebveal._call_internal import (
    compute_composition_deviance,
    compute_deviance_vec,
    compute_enrichment_deviance,
)

TOL = 1e-9


def _decompose(y, pred, p):
    n_genes = len(y)
    lam = pred * p
    d_total, _ = compute_deviance_vec(y, lam, n_genes)
    n = float(np.sum(y))
    d_enrich = compute_enrichment_deviance(n, pred)
    d_comp = compute_composition_deviance(y, n, p, n_genes)
    return d_total, d_enrich, d_comp


@pytest.mark.parametrize("pred", [1e-4, 0.01, 0.25, 1.0, 3.7, 40.0])
@pytest.mark.parametrize("n_genes", [2, 5, 10])
def test_deviance_decomposition_is_exact_on_random_vectors(pred, n_genes):
    """D_enrich + D_comp == D_total across the whole operating range."""
    rng = np.random.default_rng(20260804)
    p = rng.dirichlet(np.ones(n_genes) * 2.0)
    for _ in range(40):
        y = rng.poisson(rng.uniform(0.1, 25.0), size=n_genes).astype(float)
        if y.sum() == 0:
            continue
        d_total, d_enrich, d_comp = _decompose(y, pred, p)
        assert d_total == pytest.approx(d_enrich + d_comp, rel=1e-10, abs=TOL), (
            f"decomposition broke: y={y} pred={pred} p={p}")


def test_deviance_decomposition_exact_on_hand_cases():
    """Pinned cases including the two degenerate ones the caller actually hits."""
    p = np.array([0.25, 0.25, 0.25, 0.25])

    # a cell sitting exactly at the selection threshold, split evenly:
    # all the deviance is enrichment, none of it composition
    y = np.array([1.0, 1.0, 0.0, 0.0])
    d_total, d_enrich, d_comp = _decompose(y, 0.5, p)
    assert d_total == pytest.approx(d_enrich + d_comp, abs=TOL)

    # a cell whose every UMI lands on one gene: composition carries it
    y = np.array([9.0, 0.0, 0.0, 0.0])
    d_total, d_enrich, d_comp = _decompose(y, 9.0, p)
    assert d_enrich == pytest.approx(0.0, abs=1e-12), "obs == pred -> no enrichment"
    assert d_comp > 20.0, "all mass on one of four equiprobable genes"
    assert d_total == pytest.approx(d_enrich + d_comp, abs=TOL)


def test_composition_deviance_is_zero_at_ambient_proportions():
    """A cell whose proportions ARE ambient has no composition evidence."""
    p = np.array([0.5, 0.5])
    y = np.array([9.0, 9.0])
    assert compute_composition_deviance(y, 18.0, p, 2) == pytest.approx(0.0, abs=1e-12)


def test_enrichment_deviance_is_zero_when_observed_equals_predicted():
    assert compute_enrichment_deviance(7.0, 7.0) == pytest.approx(0.0, abs=1e-12)


def test_deviances_are_non_negative():
    """Both components are non-negative, so neither can mask the other."""
    rng = np.random.default_rng(7)
    p = rng.dirichlet(np.ones(6))
    for _ in range(200):
        pred = float(np.exp(rng.uniform(-8, 3)))
        y = rng.poisson(rng.uniform(0.0, 12.0), size=6).astype(float)
        d_total, d_enrich, d_comp = _decompose(y, pred, p)
        assert d_enrich >= 0.0 and d_comp >= 0.0 and d_total >= 0.0
