"""The answer file must say where every false-positive number came from.

`ebv_positive_cells.csv` used to print one FP line -- the cohort constant in
`_detection_floor` -- with nothing marking it as imported. On one library that put

    #   expected false positives at the measured per-cell FPR (0.13%-0.16%): 30-37 cells

eleven lines under `HIGH-CONFIDENCE EBV+ CELLS: 11`, inviting the reader to
conclude the 11 corroborated cells were noise. The constant was measured on a
different substrate at a different operating point; that run's own decoy found
no false positives at all. The two numbers were never comparable.
"""
from pathlib import Path

from rebveal._primary_output import (decoy_from_threshold_reports,
                                     write_primary_output)


def _header(tmp_path, **kw):
    p = Path(tmp_path) / "ebv_positive_cells.csv"
    write_primary_output(p, kw.pop("rows", []), **kw)
    return [ln for ln in p.read_text().splitlines() if ln.startswith("#")]


# --------------------------------------------------------------------------- #
# decoy_from_threshold_reports
# --------------------------------------------------------------------------- #

def test_decoy_sums_the_calibrated_samples():
    """1.17.2 added `n_nonb_tested` / `tested_known` to this dict, because a
    sample can now calibrate on a denominator in which nothing was testable
    (see tests/test_untested_zero_is_not_a_measured_zero.py). These reports
    carry no `n_nonb_tested`, so `tested_known` is False and no claim is made
    either way; the sums this test exists for are unchanged."""
    reports = {
        "S1": {"_selection": {"selected": 0.5},
               0.5: {"status": "calibrated", "n_fp": 2, "n_nonb": 1000}},
        "S2": {"_selection": {"selected": 0.5},
               0.5: {"status": "calibrated", "n_fp": 1, "n_nonb": 500}},
    }
    d = decoy_from_threshold_reports(reports)
    assert d == {"calibrated": True, "n_fp": 3, "n_nonb": 1500,
                 "n_nonb_tested": 0, "tested_known": False,
                 "samples": ["S1", "S2"]}


def test_uncalibrated_is_not_reported_as_zero():
    """'could not measure' and 'measured zero' are opposite claims."""
    reports = {"sampleG6": {"_selection": {"selected": 0.1},
                        0.1: {"status": "too_few_nonb", "n_nonb": 3}}}
    d = decoy_from_threshold_reports(reports)
    assert d["calibrated"] is False
    assert d["n_fp"] == 0 and d["n_nonb"] == 0


def test_decoy_survives_junk_input():
    for junk in (None, [], "nope", {}):
        assert decoy_from_threshold_reports(junk)["calibrated"] is False


# --------------------------------------------------------------------------- #
# the header itself
# --------------------------------------------------------------------------- #

def test_measured_rate_leads_when_the_run_measured_one(tmp_path):
    reports = {"S1": {"_selection": {"selected": 0.5},
                      0.5: {"status": "calibrated", "n_fp": 2, "n_nonb": 1000}}}
    lines = _header(tmp_path, n_bcells=20000,
                    decoy=decoy_from_threshold_reports(reports))
    measured = [ln for ln in lines if "measured IN THIS RUN" in ln]
    assert len(measured) == 1
    assert "2 of 1,000" in measured[0]
    assert "0.20%" in measured[0]
    assert "~40 expected" in measured[0]     # 0.002 * 20000


def test_imported_constant_is_labelled_imported(tmp_path):
    lines = _header(tmp_path, n_bcells=23054, decoy={"calibrated": False})
    imported = [ln for ln in lines if "for reference only" in ln]
    assert len(imported) == 1
    assert "measured on other libraries and not on this run" in imported[0]
    assert "prepared and thresholded differently" in imported[0]
    assert "NOT this run" in imported[0]


def test_the_old_unattributed_wording_is_gone(tmp_path):
    """The exact string that misled on a real library must not reappear."""
    lines = _header(tmp_path, n_bcells=23054, decoy={"calibrated": False})
    joined = "\n".join(lines)
    assert "expected false positives at the measured per-cell FPR" not in joined


def test_unmeasured_says_so_rather_than_borrowing(tmp_path):
    lines = _header(tmp_path, n_bcells=23054, decoy={"calibrated": False})
    could_not = [ln for ln in lines if "could NOT be measured" in ln]
    assert len(could_not) == 1
    assert "NOT 'measured zero'" in could_not[0]


def test_no_denominator_means_no_fp_block_at_all(tmp_path):
    """Without a B-cell denominator neither number can be turned into cells."""
    lines = _header(tmp_path, n_bcells=None, decoy={"calibrated": False})
    joined = "\n".join(lines)
    assert "for reference only" not in joined
    assert "could NOT be measured" not in joined


def test_default_call_still_works_without_a_decoy(tmp_path):
    """Callers that pass no decoy must not crash, and must not claim a rate."""
    lines = _header(tmp_path, n_bcells=1000)
    assert any("could NOT be measured" in ln for ln in lines)


def test_the_uncalibrated_library_shape_end_to_end(tmp_path):
    """11 calls, 23,054 B cells, calibration failed: the shape that misled."""
    rows = [{"cell_id": f"sampleG6_bc{i}", "sample": "sampleG6", "barcode": f"bc{i}",
             "call": "high", "n_ebv_umi": 12, "n_latency_umi": 12}
            for i in range(11)]
    reports = {"sampleG6": {"_selection": {"selected": 0.1,
                                       "how": "fallback_uncalibrated_no_nonb_signal"},
                        0.1: {"status": "too_few_nonb", "n_nonb": 3}}}
    lines = _header(tmp_path, rows=rows, n_bcells=23054,
                    decoy=decoy_from_threshold_reports(reports))
    joined = "\n".join(lines)
    assert "EBV+ CELLS (call == high): 11 of 23,054 B cells" in joined
    # the old file asserted 30-37 false positives here with no provenance
    # the number may still be shown, but only as one measured elsewhere
    assert "30-37 false-positive cells" in joined
    assert "measured on other libraries and not on this run" in joined
    assert "could NOT be measured" in joined
