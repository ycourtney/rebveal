"""Every run must report what the read-support threshold cost it.

DECISION (2026-08-10): keep `min_reads=1` for now, but LOG the rest.

Rationale for logging rather than silently defaulting: the threshold is a
scientific choice, not a tuning knob, and it is the single parameter most likely
to be questioned. Project standing orders call for >=2 ("at 99.4% saturation a
single-read molecule is UMI error; that is what eliminated one library's calls, 100%
singleton"), while rebveal has always counted every UMI. Reporting the
sensitivity in every result makes the gap visible to whoever reads the number,
including future-us, instead of leaving it to be rediscovered.

Measured on the Raji ground-truth fixture (27.4% of its molecules are singletons):

    >=1 read  : 1,149 molecules, 212 EBV+ cells   <- current default
    >=2 reads :   834 molecules, 197 EBV+ cells
    >=3 reads :   282 molecules, 115 EBV+ cells
"""

from __future__ import annotations

import pickle

import pytest

from rebveal._pickle_compat import load_pickle, read_support_sensitivity


def _v2(tmp_path, umi_counts):
    raw = {"S1": {0.1: {"BC1": {"EBNA1": dict(umi_counts)}}}}
    p = tmp_path / "c.pkl"
    with p.open("wb") as fh:
        pickle.dump(raw, fh)
    return p


class TestSensitivityReport:
    def test_reports_molecule_and_cell_counts_at_each_threshold(self, tmp_path):
        p = _v2(tmp_path, {"A": 1, "B": 2, "C": 5})
        s = read_support_sensitivity(p, thresholds=(1, 2, 3))
        assert s[1]["molecules"] == 3
        assert s[2]["molecules"] == 2
        assert s[3]["molecules"] == 1

    def test_reports_the_singleton_fraction(self, tmp_path):
        p = _v2(tmp_path, {"A": 1, "B": 1, "C": 4})
        s = read_support_sensitivity(p, thresholds=(1, 2))
        assert s[1]["singleton_fraction"] == pytest.approx(2 / 3)

    def test_counts_cells_not_just_molecules(self, tmp_path):
        """A cell survives only while it retains at least one molecule, so the
        cell count is what a rate actually rests on."""
        raw = {"S1": {0.1: {
            "BC1": {"EBNA1": {"A": 1}},          # singleton-only cell
            "BC2": {"EBNA1": {"B": 3}},          # survives any threshold
        }}}
        p = tmp_path / "c.pkl"
        with p.open("wb") as fh:
            pickle.dump(raw, fh)
        s = read_support_sensitivity(p, thresholds=(1, 2))
        assert s[1]["cells"] == 2
        assert s[2]["cells"] == 1

    def test_default_threshold_is_flagged_in_the_report(self, tmp_path):
        p = _v2(tmp_path, {"A": 1, "B": 2})
        s = read_support_sensitivity(p, thresholds=(1, 2), current=1)
        assert s[1]["is_current"] is True
        assert s[2]["is_current"] is False

    def test_empty_pickle_does_not_crash_the_report(self, tmp_path):
        p = tmp_path / "c.pkl"
        with p.open("wb") as fh:
            pickle.dump({}, fh)
        s = read_support_sensitivity(p, thresholds=(1, 2))
        assert s[1]["molecules"] == 0
