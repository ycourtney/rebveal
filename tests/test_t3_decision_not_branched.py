"""T3 must judge every cell by the same test.

Until 1.16.0 the caller ran two different tests and picked between them on
`obs_latency >= 2 * N_LAT_GENES`, where `N_LAT_GENES` counted the latency genes
OBSERVED in the library. High-count cells additionally had to clear `fdr_comp`.

That made an EBER-dominated library uncallable at any FDR: its ambient IS EBER,
so `fdr_comp` is 1.000 by construction. On one EBER-enriched cohort the decomposed
branch called 0 of 19 candidates while the combined branch called 10 of 17, and
a cell with `fdr_enrich = 3.9e-118` was rejected on `fdr_comp` alone.

These tests pin the property that fixed it: the decision does not read
`fdr_comp`, and does not depend on which side of any count cutoff a cell sits.
"""
import inspect

import pytest

from rebveal._call_internal import t3_decision


def _cell(**kw):
    r = {"fdr_combined": 1.0, "fdr_enrich": 1.0, "fdr_comp": 1.0,
         "obs_latency": 0.0, "pred_lat": 0.0}
    r.update(kw)
    return r


def test_fdr_comp_of_1_does_not_block_a_call():
    """The exact EBER-library shape: overwhelming evidence, degenerate comp."""
    cell = _cell(fdr_combined=3.9e-118, fdr_enrich=3.9e-118,
                 fdr_comp=1.0, obs_latency=17.0, pred_lat=0.01)
    assert t3_decision(cell, 0.01, 1.0) is True


def test_fdr_comp_is_never_read():
    """Sweeping fdr_comp across its whole range cannot change the answer."""
    base = dict(fdr_combined=1e-9, obs_latency=12.0, pred_lat=0.5)
    answers = {t3_decision(_cell(fdr_comp=c, **base), 0.01, 1.0)
               for c in (0.0, 1e-9, 0.005, 0.5, 0.999, 1.0)}
    assert answers == {True}
    assert "fdr_comp" not in inspect.getsource(t3_decision).split('"""')[-1]


@pytest.mark.parametrize("obs", [1.0, 2.0, 3.0, 7.0, 8.0, 9.0, 50.0])
def test_decision_is_continuous_across_every_comp_min_count(obs):
    """No count cutoff may switch which test a cell gets.

    `COMP_MIN_COUNT` was `2 * N_LAT_GENES`, so it landed at 2 for a
    one-gene library and 8 for a four-gene one. A cell's verdict must be the
    same function of the evidence on either side of both.
    """
    cell = _cell(fdr_combined=1e-30, fdr_comp=1.0, obs_latency=obs,
                 pred_lat=obs / 4.0)
    assert t3_decision(cell, 0.01, 1.0) is True


def test_weak_combined_deviance_is_not_called():
    cell = _cell(fdr_combined=0.5, fdr_comp=0.0, obs_latency=40.0, pred_lat=0.1)
    assert t3_decision(cell, 0.01, 1.0) is False


def test_fold_enrichment_floor_is_enforced():
    """Significant but not actually enriched over ambient: not a call."""
    cell = _cell(fdr_combined=1e-12, obs_latency=5.0, pred_lat=10.0)
    assert t3_decision(cell, 0.01, 1.0) is False
    # at the boundary obs == pred it passes, since the floor is >=
    assert t3_decision(_cell(fdr_combined=1e-12, obs_latency=10.0,
                             pred_lat=10.0), 0.01, 1.0) is True


def test_fdr_cutoff_is_strict_less_than():
    cell = _cell(fdr_combined=0.01, obs_latency=10.0, pred_lat=1.0)
    assert t3_decision(cell, 0.01, 1.0) is False
    assert t3_decision(cell, 0.05, 1.0) is True


def test_defaults_come_from_the_module_globals():
    """`main` reassigns FDR_CUTOFF_T3 from --fdr-t3; the default must follow."""
    import rebveal._call_internal as ci
    cell = _cell(fdr_combined=0.02, obs_latency=10.0, pred_lat=1.0)
    old = ci.FDR_CUTOFF_T3
    try:
        ci.FDR_CUTOFF_T3 = 0.01
        assert t3_decision(cell) is False
        ci.FDR_CUTOFF_T3 = 0.05
        assert t3_decision(cell) is True
    finally:
        ci.FDR_CUTOFF_T3 = old


def test_the_and_gate_is_gone_from_the_caller():
    """Guard against the old branch being reintroduced in the call loop."""
    import rebveal._call_internal as ci
    src = inspect.getsource(ci)
    assert "fdr_enrich'] < FDR_CUTOFF_T3 and r['fdr_comp'] < FDR_CUTOFF_T3" not in src
