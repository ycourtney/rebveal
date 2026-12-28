"""An untested zero and a measured zero are different claims.

1.17.2 made `calibrate_threshold` count non-B cells that carry no viral
molecule, so a patient library now reaches `how == "calibrated"` where 1.17.1
fell back. That is right for the threshold and for the denominator, and it
created a reporting trap:

    1.17.1, one hybrid-capture library:
      #   false positives could NOT be measured in this run: too few non-B
      #   cells carry EBV signal ... That is 'not measured', NOT 'measured zero'.
    1.17.2, same library, same inputs:
      #   false positives measured IN THIS RUN (non-B cells, known negatives):
      #   0 of 1,252 = 0.00% -> ~0 expected among 33,081 B cells

Not one of those 1,252 non-B cells carried a single viral molecule, so
`n_nonb_tested` was 0: the per-cell test never fired on a negative. The zero is
real as an upper bound and empty as a measurement, and the second wording shows
only the flattering reading. `n_nonb_tested` was computed and printed to stdout
but reached neither `summary.json` nor that line, and the caveat helper fires
only on `how.startswith("fallback_uncalibrated")`, so the caveat vanished too.

A reader of `ebv_positive_cells.csv` or `summary.json` ALONE must be able to
tell the two apart. A run that did test negatives keeps its current wording
exactly.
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
                                     decoy_from_threshold_reports,
                                     nonb_tested_from_threshold_reports,
                                     untested_zero_upper_bound,
                                     write_primary_output)
from tests._read_support_fixture import mark_fragment_counted

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"


def _reports(status="calibrated", n_fp=0, n_nonb=1252, tested=0, how="calibrated",
             sample="sampleC2", t=0.1, omit_tested=False):
    chosen = {"status": status, "n_fp": n_fp, "n_nonb": n_nonb}
    if not omit_tested:
        chosen["n_nonb_tested"] = tested
    return {sample: {"_selection": {"selected": t, "how": how, "calibrated": how == "calibrated"},
                     t: chosen}}


def _header(tmp_path, **kw):
    p = Path(tmp_path) / "ebv_positive_cells.csv"
    write_primary_output(p, kw.pop("rows", []), **kw)
    return [ln for ln in p.read_text().splitlines() if ln.startswith("#")]


# --------------------------------------------------------------------------
# the decoy dict carries the tested count
# --------------------------------------------------------------------------
def test_decoy_carries_the_tested_count():
    d = decoy_from_threshold_reports(_reports(n_fp=0, n_nonb=1252, tested=0))
    assert d["calibrated"] is True
    assert d["n_nonb"] == 1252 and d["n_fp"] == 0
    assert d["n_nonb_tested"] == 0
    assert d["tested_known"] is True


def test_decoy_sums_tested_over_samples():
    reports = _reports(n_fp=2, n_nonb=1000, tested=98, sample="S1")
    reports.update(_reports(n_fp=1, n_nonb=500, tested=9, sample="S2"))
    d = decoy_from_threshold_reports(reports)
    assert (d["n_fp"], d["n_nonb"], d["n_nonb_tested"]) == (3, 1500, 107)
    assert d["tested_known"] is True


def test_a_report_without_the_key_is_not_claimed_as_tested_or_untested():
    """An old-shape report must not be turned into either claim."""
    d = decoy_from_threshold_reports(_reports(omit_tested=True))
    assert d["calibrated"] is True
    assert d["tested_known"] is False
    assert d["n_nonb_tested"] == 0


def test_the_tested_count_survives_a_clamped_selection():
    """`fallback_strictest_calibrated` reports `calibrated: False` on the
    SELECTION while the threshold it clamped to has `status: "calibrated"` and
    really did test negatives. The count belongs in `summary.json` there, so
    this field keys off the chosen threshold's status, not the flag. Verified
    reachable by driving `calibrate_threshold` with 20 of 60 non-B cells
    flagged (fp_rate 33% > the 1% target at every threshold)."""
    rep = _reports(n_fp=20, n_nonb=60, tested=20, sample="S1",
                   how="fallback_strictest_calibrated")
    rep["S1"]["_selection"]["calibrated"] = False
    assert nonb_tested_from_threshold_reports(rep) == {"S1": 20}
    assert decoy_from_threshold_reports(rep)["n_nonb_tested"] == 20


def test_per_sample_tested_map():
    reports = _reports(tested=0, sample="sampleC2")
    reports.update(_reports(tested=107, n_nonb=708, sample="LCL2"))
    reports.update(_reports(status="too_few_nonb", how="fallback_uncalibrated_no_nonb_signal",
                            sample="sampleA1", omit_tested=True))
    assert nonb_tested_from_threshold_reports(reports) == {
        "sampleC2": 0, "LCL2": 107, "sampleA1": None}


# --------------------------------------------------------------------------
# the header: tested > 0 is unchanged, tested == 0 says so
# --------------------------------------------------------------------------
def test_a_run_that_tested_negatives_keeps_its_current_wording(tmp_path):
    """The pinned 1.17.1/1.17.2 wording for a real measurement, byte for byte.

    Checked against `git show HEAD:src/rebveal/_primary_output.py` while this
    commit was written: with a `tested > 0` decoy the entire `#` header comes
    out byte-identical to the pre-commit build. A run that tested negatives
    made a real measurement and this wording is quoted in METHODS, so this
    commit may not annotate, re-order or pad it; the tested count reaches
    `summary.json` for every sample instead.
    """
    lines = _header(tmp_path, n_bcells=20000,
                    decoy=decoy_from_threshold_reports(
                        _reports(n_fp=2, n_nonb=1000, tested=98)))
    measured = [ln for ln in lines if "measured IN THIS RUN" in ln]
    assert len(measured) == 1
    assert measured[0] == (
        "#   false positives measured IN THIS RUN (non-B cells, known "
        "negatives): 2 of 1,000 = 0.20% -> ~40 expected among 20,000 B cells")
    assert not any("never fired" in ln for ln in lines)
    # Shape as well as wording: nothing may be inserted after the measured
    # line. The imported-constant line followed it before this commit and has
    # to still. Its percentages are `_detection_floor` constants, so the
    # prefix is pinned here and the numbers are not.
    assert lines[lines.index(measured[0]) + 1].startswith(
        "#   for reference only: a per-cell false-positive rate of")


def test_an_untested_zero_does_not_claim_a_measurement(tmp_path):
    lines = _header(tmp_path, n_bcells=33081,
                    decoy=decoy_from_threshold_reports(
                        _reports(n_fp=0, n_nonb=1252, tested=0)))
    joined = "\n".join(lines)
    assert "measured IN THIS RUN" not in joined
    assert "= 0.00%" not in joined
    assert "0 of 1,252" in joined                 # the counts are still shown
    assert "none of them carried" in joined
    assert "never fired" in joined
    assert "NOT a measured" in joined
    # Upper limit of the exact two-sided 95% Clopper-Pearson interval for 0 of
    # 1,252 = 1 - 0.025**(1/1252) = 0.2942%. Checked against
    # scipy.stats.beta.ppf(0.975, 1, 1252) to 1e-15. NOT the one-sided 95%
    # bound, which is 1 - 0.05**(1/1252) = 0.2390% -- see
    # `untested_zero_upper_bound` for why the looser number is the right one.
    assert "0.29%" in joined
    assert "Clopper-Pearson" in joined


def test_the_untested_bound_scales_with_the_denominator(tmp_path):
    big = "\n".join(_header(tmp_path, n_bcells=5973,
                            decoy=decoy_from_threshold_reports(
                                _reports(n_fp=0, n_nonb=23214, tested=0))))
    assert "0 of 23,214" in big
    assert "0.02%" in big          # 1 - 0.025**(1/23214) = 0.01589%
    small = "\n".join(_header(tmp_path, n_bcells=12143,
                              decoy=decoy_from_threshold_reports(
                                  _reports(n_fp=0, n_nonb=61, tested=0))))
    assert "0 of 61" in small
    assert "5.87%" in small        # 1 - 0.025**(1/61) = 5.868%


def test_the_bound_is_the_closed_form_clopper_pearson_limit():
    """No scipy in the shipped path, so the closed form is pinned here."""
    # scipy.stats.beta.ppf(0.975, 1, n) agrees with both to 1e-15.
    assert untested_zero_upper_bound(1252) == pytest.approx(
        0.002942052995173, abs=1e-12)
    assert untested_zero_upper_bound(61) == pytest.approx(
        0.058681223932293, abs=1e-12)
    # Monotone: a bigger denominator excludes more.
    assert untested_zero_upper_bound(23214) < untested_zero_upper_bound(1252)
    # No denominator excludes nothing, and must not divide by zero.
    assert untested_zero_upper_bound(0) == 1.0
    assert untested_zero_upper_bound(-5) == 1.0


def test_a_report_claiming_a_flagged_negative_it_never_tested_is_not_narrated(
        tmp_path):
    """`n_fp > 0` with `tested == 0` is self-contradictory and unreachable from
    `calibrate_threshold` (`n_fp` is BH hits among the testable cells, so an
    empty testable set gives 0). If one ever arrives, the header must print the
    counts the report states rather than narrate a zero it does not have."""
    lines = _header(tmp_path, n_bcells=20000,
                    decoy=decoy_from_threshold_reports(
                        _reports(n_fp=3, n_nonb=1000, tested=0)))
    assert any("measured IN THIS RUN" in ln and "3 of 1,000" in ln
               for ln in lines)
    assert not any("never fired" in ln for ln in lines)


def test_an_old_shape_report_keeps_the_measured_wording(tmp_path):
    """Without the key we cannot assert 'untested', so nothing new is claimed."""
    lines = _header(tmp_path, n_bcells=20000,
                    decoy=decoy_from_threshold_reports(
                        _reports(n_fp=2, n_nonb=1000, omit_tested=True)))
    assert any("measured IN THIS RUN" in ln for ln in lines)
    assert not any("never fired" in ln for ln in lines)


def test_the_uncalibrated_wording_is_untouched(tmp_path):
    lines = _header(tmp_path, n_bcells=23054, decoy={"calibrated": False})
    assert any("could NOT be measured" in ln for ln in lines)
    assert not any("never fired" in ln for ln in lines)


# --------------------------------------------------------------------------
# the caveat
# --------------------------------------------------------------------------
def test_a_calibrated_sample_that_tested_nothing_is_caveated():
    c = caveats_from_threshold_reports(_reports(tested=0, sample="sampleC2"))
    assert len(c) == 1
    assert "sampleC2" in c[0]
    assert "no non-B cell" in c[0] and "not a measured" in c[0].lower()


def test_a_calibrated_sample_that_tested_negatives_is_not_caveated():
    assert caveats_from_threshold_reports(
        _reports(n_fp=2, n_nonb=708, tested=107, sample="LCL2")) == []


def test_the_caveat_does_not_fire_on_a_self_contradictory_report():
    """Its text asserts no non-B cell carried a molecule. A report that flagged
    one must not get that sentence written about it, however it arose."""
    assert caveats_from_threshold_reports(
        _reports(n_fp=3, n_nonb=1000, tested=0, sample="sampleC2")) == []


def test_the_uncalibrated_caveat_still_fires_and_is_not_duplicated():
    c = caveats_from_threshold_reports(
        _reports(status="too_few_nonb", how="fallback_uncalibrated_no_nonb_signal",
                 sample="sampleA1", omit_tested=True))
    assert len(c) == 1
    assert "threshold NOT calibrated for sampleA1" in c[0]


def test_both_caveats_can_coexist_naming_their_own_samples():
    reports = _reports(tested=0, sample="sampleC2")
    reports.update(_reports(status="too_few_nonb",
                            how="fallback_uncalibrated_no_nonb_signal",
                            sample="sampleA1", omit_tested=True))
    c = caveats_from_threshold_reports(reports)
    assert len(c) == 2
    assert any("sampleA1" in x and "NOT calibrated" in x for x in c)
    assert any("sampleC2" in x and "no non-B cell" in x for x in c)


# --------------------------------------------------------------------------
# summary.json, end to end through the real caller
# --------------------------------------------------------------------------
_LATENCY = ["EBNA1", "LMP1", "LMP2A"]


def _umis(n, tag):
    return {f"U{tag}{i:05d}": 2 for i in range(n)}


def _fixture(out_dir, nonb_with_signal):
    """60 B cells (6 positive) + 120 non-B, of which `nonb_with_signal` carry
    2 latency molecules each, so `n_nonb_tested` is exactly that number."""
    out_dir.mkdir(parents=True, exist_ok=True)
    b = [f"B{i:04d}" for i in range(60)]
    nb = [f"N{i:04d}" for i in range(120)]
    inner = {}
    for i, bc in enumerate(b):
        inner[bc] = {"LMP2A": _umis(14, f"b{i}")} if i < 6 else {}
    for i, bc in enumerate(nb):
        inner[bc] = {"EBNA1": _umis(2, f"n{i}")} if i < nonb_with_signal else {}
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
    s = json.loads((cfg.parent / "summary.json").read_text())
    answer = (cfg.parent / "ebv_positive_cells.csv").read_text()
    return s, answer


def test_summary_json_alone_distinguishes_untested_from_measured(tmp_path):
    s, answer = _run(_fixture(tmp_path / "untested", nonb_with_signal=0))
    assert s["threshold_calibrated"] == {"S1": True}, "premise: it calibrates now"
    assert s["calibration_nonb_tested"] == {"S1": 0}
    assert "never fired" in answer and "measured IN THIS RUN" not in answer

    s2, answer2 = _run(_fixture(tmp_path / "tested", nonb_with_signal=10))
    assert s2["threshold_calibrated"] == {"S1": True}
    assert s2["calibration_nonb_tested"] == {"S1": 10}
    assert "measured IN THIS RUN" in answer2 and "never fired" not in answer2


def test_the_caveat_reaches_the_answer_file(tmp_path):
    _s, answer = _run(_fixture(tmp_path / "caveat", nonb_with_signal=0))
    assert any(ln.startswith("# CAVEAT:") and "no non-B cell" in ln
               for ln in answer.splitlines())
