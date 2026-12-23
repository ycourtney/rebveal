"""`calibrate_threshold` must count non-B cells that carry NO viral molecule.

The pickle loader (`_pickle_compat.load_pickle`) drops every barcode with no
surviving viral molecule, so iterating the per-threshold barcode map only ever
sees non-B cells that carry at least one viral read. On a patient sample almost
no non-B cell does, so `n_nonb` stayed below MIN_NONB_FOR_CALIBRATION at every
threshold -- with tens of thousands of non-B cells available -- and the caller
fell back to an uncalibrated default.

A non-B cell with zero viral reads is a true negative. It belongs in the
calibration denominator and in the GLM fit, exactly as the main pipeline's
zero-padded `nonbcell_vec` already includes it.
"""
from __future__ import annotations

import numpy as np
import pytest

from rebveal._call_internal import (
    CALIBRATION_FDR_TARGET,
    MIN_NONB_FOR_CALIBRATION,
    THRESHOLD_OPTIONS,
    calibrate_threshold,
)

SAMPLE = "S1"
GENES = ["EBNA1", "LMP1", "LMP2A"]
TEST_IDX = [0, 1, 2]


def _bc(prefix, i):
    return f"{prefix}{i:06d}-1"


def _depths(n, seed):
    rng = np.random.default_rng(seed)
    return [int(x) for x in rng.lognormal(8.0, 0.4, size=n).round() + 1]


def _run(per_threshold, bcells, nonbcells, ncount, thresholds=None, **kw):
    thresholds = list(THRESHOLD_OPTIONS if thresholds is None else thresholds)
    pkl = {t: per_threshold(t) for t in thresholds}
    cells = set(bcells) | set(nonbcells)
    return calibrate_threshold(
        pkl, thresholds, set(bcells), set(nonbcells), cells,
        GENES, TEST_IDX, ncount, SAMPLE,
        CALIBRATION_FDR_TARGET, MIN_NONB_FOR_CALIBRATION, **kw)


# --------------------------------------------------------------------------
# (a) many non-B cells, almost none carrying signal -> must calibrate
# --------------------------------------------------------------------------
def test_sparse_patient_sample_calibrates_instead_of_too_few_nonb():
    nonb = [_bc("N", i) for i in range(3000)]
    bcells = [_bc("B", i) for i in range(200)]
    ncount = {(SAMPLE, bc): d for bc, d in zip(nonb + bcells, _depths(3200, 1))}

    def data(_t):
        d = {bc: {"EBNA1": 1} for bc in nonb[:3]}          # 3 of 3,000 carry signal
        d.update({bc: {"LMP2A": 4} for bc in bcells[:20]})
        return d

    selected, report = _run(data, bcells, nonb, ncount)
    sel = report["_selection"]
    assert sel["how"] == "calibrated", sel
    for t in THRESHOLD_OPTIONS:
        assert report[t]["status"] == "calibrated"
        assert report[t]["n_nonb"] == 3000          # not 3
    assert selected == min(THRESHOLD_OPTIONS)
    assert report[selected]["n_fp"] == 0


def test_zero_nonb_with_signal_reports_zero_rate_without_error():
    """No non-B cell carries any signal: rate is a measured 0, nothing divides by 0."""
    nonb = [_bc("N", i) for i in range(500)]
    bcells = [_bc("B", i) for i in range(50)]
    ncount = {(SAMPLE, bc): d for bc, d in zip(nonb + bcells, _depths(550, 2))}

    def data(_t):
        return {bc: {"LMP2A": 3} for bc in bcells[:10]}

    selected, report = _run(data, bcells, nonb, ncount)
    r = report[selected]
    assert report["_selection"]["how"] == "calibrated"
    assert r["n_nonb"] == 500
    assert r["n_nonb_tested"] == 0
    assert r["n_fp"] == 0
    assert r["fp_rate"] == 0.0
    assert np.isfinite(r["glm_a"]) and np.isfinite(r["glm_b"])


# --------------------------------------------------------------------------
# (b) FP rate = false positives / ALL non-B cells with depth > 0
# --------------------------------------------------------------------------
def test_fp_rate_denominator_is_all_nonb_with_depth():
    nonb = [_bc("N", i) for i in range(1000)]
    nonb_zero_depth = [_bc("Z", i) for i in range(10)]
    nonb_no_depth = [_bc("X", i) for i in range(20)]
    bcells = [_bc("B", i) for i in range(50)]
    ncount = {(SAMPLE, bc): d for bc, d in zip(nonb + bcells, _depths(1050, 3))}
    ncount.update({(SAMPLE, bc): 0 for bc in nonb_zero_depth})

    planted = nonb[:5]                      # unmistakable false positives

    def data(_t):
        d = {bc: {"LMP1": 50} for bc in planted}
        d.update({bc: {"EBNA1": 1} for bc in nonb[5:25]})   # ambient, untestable
        d.update({bc: {"LMP2A": 3} for bc in bcells[:10]})
        return d

    all_nonb = nonb + nonb_zero_depth + nonb_no_depth
    selected, report = _run(data, bcells, all_nonb, ncount, thresholds=[0.1])
    r = report[0.1]
    assert r["status"] == "calibrated"
    assert r["n_nonb"] == 1000              # depth>0 only, zero-signal included
    assert r["n_nonb_tested"] == 5
    assert r["n_fp"] == 5
    assert r["fp_rate"] == pytest.approx(5 / 1000)
    assert r["passes"] is True              # 0.005 <= 0.01
    assert selected == 0.1


# --------------------------------------------------------------------------
# (c) every non-B cell already carries signal -> identical result
# --------------------------------------------------------------------------
def _all_signal_fixture():
    rng = np.random.default_rng(7)
    nonb = [_bc("N", i) for i in range(400)]
    bcells = [_bc("B", i) for i in range(60)]
    ncount = {(SAMPLE, bc): d for bc, d in zip(nonb + bcells, _depths(460, 4))}
    base = {bc: int(x) + 1 for bc, x in zip(nonb, rng.poisson(0.5, size=400))}

    def data(t):
        d = {bc: {"EBNA1": n} for bc, n in base.items()}
        # the permissive threshold admits extra signal in 12 non-B cells,
        # enough to fail the 1% target there and pass at 0.2+
        if t == 0.1:
            for bc in nonb[:12]:
                d[bc] = {"EBNA1": 40}
        d.update({bc: {"LMP2A": 5} for bc in bcells[:15]})
        return d

    return data, bcells, nonb, ncount


# Pinned from rebveal 1.17.1 on this fixture (before the fix).
PINNED_1171 = {
    "selected": 0.2,
    "how": "calibrated",
    "n_fp": {0.1: 12, 0.2: 0, 0.3: 0, 0.4: 0},
    "n_nonb": {0.1: 400, 0.2: 400, 0.3: 400, 0.4: 400},
}


def test_all_nonb_carry_signal_threshold_is_unchanged():
    data, bcells, nonb, ncount = _all_signal_fixture()
    selected, report = _run(data, bcells, nonb, ncount)
    assert selected == PINNED_1171["selected"]
    assert report["_selection"]["how"] == PINNED_1171["how"]
    for t in THRESHOLD_OPTIONS:
        assert report[t]["n_fp"] == PINNED_1171["n_fp"][t], t
        assert report[t]["n_nonb"] == PINNED_1171["n_nonb"][t], t


# --------------------------------------------------------------------------
# (d) depth 0 / absent from the depth map -> NOT added
# --------------------------------------------------------------------------
def test_zero_signal_nonb_without_depth_are_not_added():
    with_signal = [_bc("N", i) for i in range(30)]
    zero_depth = [_bc("Z", i) for i in range(100)]
    no_depth = [_bc("X", i) for i in range(100)]
    bcells = [_bc("B", i) for i in range(20)]
    ncount = {(SAMPLE, bc): d for bc, d in zip(with_signal + bcells, _depths(50, 5))}
    ncount.update({(SAMPLE, bc): 0 for bc in zero_depth})

    def data(_t):
        d = {bc: {"EBNA1": 1} for bc in with_signal}
        d.update({bc: {"LMP2A": 3} for bc in bcells[:5]})
        return d

    nonb = with_signal + zero_depth + no_depth
    _, report = _run(data, bcells, nonb, ncount, thresholds=[0.1])
    assert report[0.1]["status"] == "too_few_nonb"
    assert report[0.1]["n_nonb"] == 30      # 200 depth-less cells NOT added

    # the same sample with 30 zero-signal non-B cells that DO have depth: added
    extra = [_bc("Y", i) for i in range(30)]
    ncount.update({(SAMPLE, bc): d for bc, d in zip(extra, _depths(30, 6))})
    _, report = _run(data, bcells, nonb + extra, ncount, thresholds=[0.1])
    assert report[0.1]["status"] == "calibrated"
    assert report[0.1]["n_nonb"] == 60


def test_bcell_listed_as_nonb_is_not_added_twice():
    """A barcode in both sets is a B cell, as the existing loop already rules."""
    nonb = [_bc("N", i) for i in range(100)]
    bcells = [_bc("B", i) for i in range(40)]
    ncount = {(SAMPLE, bc): d for bc, d in zip(nonb + bcells, _depths(140, 8))}

    def data(_t):
        return {bc: {"LMP2A": 3} for bc in bcells[:5]}

    _, report = _run(data, bcells, nonb + bcells, ncount, thresholds=[0.1])
    assert report[0.1]["n_nonb"] == 100

