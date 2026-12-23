"""The adaptive threshold decides which cells are called. When calibration
cannot run, the fallback must not silently pick the STRICTEST setting.

Regression test for the 2026-08-03 Younis SLE4 finding: only 5 of 2,577 non-B
cells carried any EBV, so every threshold reported `too_few_nonb`, the last
resort clamped to `max(thresholds)` = 0.4, and 52 of the 56 EBV-bearing B cells
were dropped (4 calls instead of ~22-56).

The perverse part is that this fires hardest on the CLEANEST samples: better
specificity means fewer non-B cells with signal, which means calibration
fails, which means a stricter threshold and more lost signal.
"""
import subprocess
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src" / "rebveal" / "_call_internal.py"


def _source():
    return SRC.read_text()


def test_uncalibratable_sample_falls_back_to_permissive_not_strict():
    """No threshold calibratable => no evidence of a false-positive problem =>
    the documented intent ('most permissive') applies, not its opposite."""
    s = _source()
    assert "selected = min(thresholds)" in s, (
        "the uncalibratable fallback must be the MOST PERMISSIVE threshold; "
        "falling back to max(thresholds) inverts the function's own docstring "
        "and silently discards real signal on clean samples"
    )
    # the strict fallback must survive ONLY for the case where thresholds were
    # actually measured and all of them failed the FP target
    assert "fallback_strictest_calibrated" in s
    assert "fallback_uncalibrated_no_nonb_signal" in s


def test_selection_provenance_is_recorded():
    """`threshold_forced: false` reads as 'calibrated', which is not the same
    as 'calibration succeeded'. How the threshold was chosen must reach the
    output, not just stdout."""
    s = _source()
    assert "'_selection'" in s or '"_selection"' in s
    assert "threshold_provenance" in s
    assert "threshold_calibrated" in s


def test_calibration_failure_warns_loudly():
    s = _source()
    assert "WARNING" in s and "was NOT calibrated" in s


def test_call_internal_still_compiles():
    r = subprocess.run([sys.executable, "-m", "py_compile", str(SRC)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
