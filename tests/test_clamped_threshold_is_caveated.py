"""A clamped threshold is the one calibration state that IS a problem.

`calibrate_threshold` has three outcomes. Two of them were caveated and the
worst one was not:

  how = "calibrated"                          a threshold met the FP target
  how = "fallback_uncalibrated_no_nonb_signal"  nothing could be measured
  how = "fallback_strictest_calibrated"       every threshold WAS measured and
                                              every one BLEW the FP target, so
                                              the selection clamped to the
                                              strictest one it had measured

The third is the only outcome that is positive evidence of a false-positive
problem, and it was the only one with no caveat at all. On one LCL spike-in
library that produced two readings of one run that cannot both stand unqualified:

    summary.json              threshold_calibrated: false
    ebv_positive_cells.csv    false positives measured IN THIS RUN: 21 of 335
                              = 6.27% -> ~1460 expected among 23,297 B cells

beside 4,269 calls, and nothing anywhere said the 1% target had been missed at
every threshold or that the threshold had therefore been clamped. A reader of
the first file concludes nothing was measured. A reader of the second sees a
measured 6.27%. A second LCL library is in the same state at 23 of 708 = 3.25%.

NOT a regression from the 1.17.2 calibration fix: `cmp/v1171` has both LCLs in
this state already. What that fix changed is WHICH libraries can reach it,
because counting zero-signal non-B cells raises `n_nonb` past
`MIN_NONB_FOR_CALIBRATION` and so makes `status: calibrated` reachable for
patient libraries that previously reported `too_few_nonb`.

The other two states' wording is pinned here byte for byte, because this
commit must add a caveat and change nothing else.
"""
from __future__ import annotations

import csv
import json
import pickle
import subprocess
import sys
from pathlib import Path

import pytest

import rebveal
from rebveal._primary_output import (caveats_from_threshold_reports,
                                     write_primary_output)
from tests._read_support_fixture import mark_fragment_counted

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"

# The two wordings this commit may not touch, exactly as 1.17.2 shipped them.
_UNCAL = ("threshold NOT calibrated for sampleA1 (too few non-B cells carry EBV "
          "signal): per-cell calls stand, the RATE is not quotable")
_UNTESTED = ("no non-B cell carries a viral molecule in sampleC2, so the "
             "false-positive test never fired on a negative: the reported 0 "
             "BOUNDS that rate, it is not a measured zero")


def _report(sample="LCL1", how="fallback_strictest_calibrated", t=0.4,
            n_fp=21, n_nonb=335, tested=98, considered=(0.1, 0.2, 0.3, 0.4),
            status="calibrated", omit_counts=False):
    chosen = {"status": status, "n_nonb_tested": tested}
    if not omit_counts:
        chosen.update({"n_fp": n_fp, "n_nonb": n_nonb})
    return {sample: {"_selection": {"selected": t, "how": how,
                                    "calibrated": how == "calibrated",
                                    "thresholds_considered": list(considered)},
                     t: chosen}}


# --------------------------------------------------------------------------
# the clamp gets a caveat, and it says what the clamp means
# --------------------------------------------------------------------------
def test_a_clamped_selection_is_caveated():
    got = caveats_from_threshold_reports(_report(), fdr_target=0.01)
    assert len(got) == 1
    c = got[0]
    assert "LCL1" in c
    assert "CLAMPED" in c
    assert "1.00%" in c                      # the target it missed
    assert "6.27%" in c                      # the rate it measured
    assert "21 of 335" in c                  # and that rate's counts
    assert "0.4" in c                        # the threshold it clamped to
    assert "strictest" in c
    assert "LOWEST" in c                     # what the rate therefore means


def test_the_clamp_caveat_omits_the_target_it_was_not_given():
    """The target is a caller constant, not part of the report. Without it the
    caveat still has to state the clamp; it just cannot quote a number it was
    never told."""
    c = caveats_from_threshold_reports(_report())[0]
    assert "CLAMPED" in c and "LCL1" in c and "6.27%" in c
    assert "configured false-positive target" in c
    assert "1.00%" not in c


def test_the_clamp_caveat_carries_each_samples_own_numbers():
    """One line per clamped sample, unlike the other two caveats, which pool
    their samples into one line. These numbers differ per sample, so pooling
    them would either drop them or mis-attribute them."""
    reports = _report(sample="LCL2", n_fp=23, n_nonb=708, tested=107, t=0.3)
    reports.update(_report(sample="LCL1", n_fp=21, n_nonb=335, tested=98, t=0.4))
    got = caveats_from_threshold_reports(reports, fdr_target=0.01)
    assert len(got) == 2
    assert got == sorted(got)                # stable order
    lcl1 = [c for c in got if "LCL1" in c]
    lcl2 = [c for c in got if "LCL2" in c]
    assert len(lcl1) == 1 and len(lcl2) == 1
    assert "21 of 335" in lcl1[0] and "6.27%" in lcl1[0]
    assert "23 of 708" in lcl2[0] and "3.25%" in lcl2[0]
    assert "23 of 708" not in lcl1[0]        # no cross-contamination
    assert "21 of 335" not in lcl2[0]


def test_a_clamped_report_without_counts_still_says_it_was_clamped():
    """Defensive: `fallback_strictest_calibrated` is only reachable with a
    `calibrated` chosen report, which always carries both counts. If one ever
    arrives without them, the clamp is still the fact worth stating, and no
    rate may be invented for it."""
    c = caveats_from_threshold_reports(
        _report(omit_counts=True), fdr_target=0.01)
    assert len(c) == 1
    assert "CLAMPED" in c[0] and "LCL1" in c[0] and "strictest" in c[0]
    assert "measured rate is not in this report" in c[0]
    # the target is the ONLY percentage allowed to appear; no rate is invented
    assert [x for x in c[0].split() if x.endswith("%")] == ["1.00%"]
    assert "known negatives" not in c[0]


# --------------------------------------------------------------------------
# and nothing else moves
# --------------------------------------------------------------------------
def test_the_uncalibrated_wording_is_byte_identical():
    got = caveats_from_threshold_reports(
        _report(sample="sampleA1", how="fallback_uncalibrated_no_nonb_signal",
                status="no_data", omit_counts=True), fdr_target=0.01)
    assert got == [_UNCAL]


def test_the_untested_zero_wording_is_byte_identical():
    got = caveats_from_threshold_reports(
        _report(sample="sampleC2", how="calibrated", n_fp=0, n_nonb=1252,
                tested=0, t=0.1), fdr_target=0.01)
    assert got == [_UNTESTED]


def test_a_calibrated_run_that_tested_negatives_has_no_caveat():
    assert caveats_from_threshold_reports(
        _report(sample="LCL3", how="calibrated", n_fp=2, n_nonb=708,
                tested=107), fdr_target=0.01) == []


def test_all_three_caveats_coexist_each_naming_its_own_samples():
    reports = _report(sample="LCL1")
    reports.update(_report(sample="sampleA1",
                           how="fallback_uncalibrated_no_nonb_signal",
                           status="no_data", omit_counts=True))
    reports.update(_report(sample="sampleC2", how="calibrated", n_fp=0,
                           n_nonb=1252, tested=0, t=0.1))
    got = caveats_from_threshold_reports(reports, fdr_target=0.01)
    assert len(got) == 3
    assert _UNCAL in got
    assert _UNTESTED in got
    assert any("CLAMPED" in c and "LCL1" in c for c in got)
    # a clamped sample must not also be called uncalibrated or untested
    assert sum("LCL1" in c for c in got) == 1


def test_the_clamp_caveat_does_not_fire_on_any_other_status():
    for how, kw in (("calibrated", {"n_fp": 2, "tested": 107}),
                    ("calibrated", {"n_fp": 0, "n_nonb": 1252, "tested": 0}),
                    ("fallback_uncalibrated_no_nonb_signal",
                     {"status": "too_few_nonb", "omit_counts": True}),
                    ("forced", {"n_fp": 2, "tested": 5})):
        got = caveats_from_threshold_reports(
            _report(how=how, **kw), fdr_target=0.01)
        assert not any("CLAMPED" in c for c in got), (how, kw, got)


def test_malformed_input_does_not_raise():
    for bad in (None, {}, [], {"s1": None}, {"s1": {}}, "nonsense",
                {"s1": {"_selection": {"how": "fallback_strictest_calibrated"}}}):
        got = caveats_from_threshold_reports(bad, fdr_target=0.01)
        assert isinstance(got, list)


def test_the_signature_stays_callable_with_one_argument():
    """Every existing caller and test passes the reports alone."""
    assert caveats_from_threshold_reports(_report())[0].startswith(
        "threshold CLAMPED")


# --------------------------------------------------------------------------
# end to end: the caveat reaches the answer file
# --------------------------------------------------------------------------
def test_the_clamp_caveat_reaches_the_header(tmp_path):
    p = Path(tmp_path) / "ebv_positive_cells.csv"
    write_primary_output(
        p, [], n_bcells=23297,
        caveats=caveats_from_threshold_reports(_report(), fdr_target=0.01))
    lines = [ln for ln in p.read_text().splitlines() if ln.startswith("#")]
    assert any(ln.startswith("# CAVEAT:") and "CLAMPED" in ln for ln in lines)


_LATENCY = ["EBNA1", "LMP1", "LMP2A"]


def _umis(n, tag):
    return {f"U{tag}{i:05d}": 2 for i in range(n)}


def _fixture(out_dir, nonb_loaded, load_umi):
    """60 B cells (6 positive) + 60 non-B, of which `nonb_loaded` carry
    `load_umi` latency molecules each. Loaded heavily enough, those non-B cells
    are flagged, the FP rate blows the target at every threshold and the
    selection clamps."""
    out_dir.mkdir(parents=True, exist_ok=True)
    b = [f"B{i:04d}" for i in range(60)]
    nb = [f"N{i:04d}" for i in range(60)]
    inner = {}
    for i, bc in enumerate(b):
        inner[bc] = {"LMP2A": _umis(14, f"b{i}")} if i < 6 else {}
    for i, bc in enumerate(nb):
        inner[bc] = {"EBNA1": _umis(load_umi, f"n{i}")} if i < nonb_loaded else {}
    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {t: inner for t in (0.1, 0.2, 0.3, 0.4)}}, f)
    mark_fragment_counted(out_dir / "rebveal_cell_genes.pkl")
    with open(out_dir / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sample", "barcode", "nCount_RNA"])
        for bc in b + nb:
            w.writerow(["S1", bc, 5000])
    with open(out_dir / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sample", "barcode", "is_b_cell"])
        for bc in b + nb:
            w.writerow(["S1", bc, "TRUE" if bc.startswith("B") else "FALSE"])
    (out_dir / "config.yaml").write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out_dir}"\n'
        'eber_policy: include\n'
        'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false, min_latency_umi: 2}\n'
        f'latency_genes: [{", ".join(_LATENCY)}]\nlytic_genes: [BZLF1]\n')
    return out_dir / "config.yaml"


def _run(cfg):
    r = subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-3000:]
    return (json.loads((cfg.parent / "summary.json").read_text()),
            (cfg.parent / "ebv_positive_cells.csv").read_text())


def test_a_real_clamped_run_carries_the_caveat(tmp_path):
    s, answer = _run(_fixture(tmp_path / "clamped", nonb_loaded=20,
                              load_umi=400))
    prov = s["threshold_provenance"]["S1"]
    assert prov["how"] == "fallback_strictest_calibrated", (
        "premise: these inputs must blow the FP target at every threshold")
    assert s["threshold_calibrated"] == {"S1": False}
    caveat = [ln for ln in answer.splitlines()
              if ln.startswith("# CAVEAT:") and "CLAMPED" in ln]
    assert len(caveat) == 1, answer[:3000]
    assert "S1" in caveat[0]
    # the state that used to be silent now names the target it missed
    assert "target" in caveat[0]
    assert "strictest" in caveat[0]


def test_a_real_unclamped_run_carries_no_clamp_caveat(tmp_path):
    s, answer = _run(_fixture(tmp_path / "clean", nonb_loaded=0, load_umi=0))
    assert s["threshold_provenance"]["S1"]["how"] != (
        "fallback_strictest_calibrated")
    assert not any("CLAMPED" in ln for ln in answer.splitlines())
