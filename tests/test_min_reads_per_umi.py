"""`pipeline.min_reads_per_umi` -- the molecule floor becomes settable and recorded.

`load_pickle` has accepted `min_reads` for a while, but nothing could SET it:
no config key, no CLI flag. So `_call_internal` always ran at 1 while the cluster
adapter (`rescue_to_rebveal.py`) applied >=2. Two paths, two different floors,
and `_run.py` hardcoded `"current_min_reads": 1` into the run's own provenance.

`docs/read_support.md:54` specified this key and it was never built. The default
stays 1 deliberately (`docs/read_support.md:66`, and the recorded decision of
2026-08-10) so no historical number moves.
"""
import json
import pickle

import pytest

from rebveal._run import write_run_diagnostics
from rebveal._pickle_compat import load_pickle


def _v2_pickle(path, counts=(1, 1, 1, 5, 5)):
    """A v2 pickle whose UMIs carry the given read support.

    Two barcodes on purpose. The singleton warning compares CELLS, not
    molecules, so a single barcode would never lose a cell at >=2 no matter how
    many of its molecules are singletons. BC_SINGLETON is all single-read and
    disappears at >=2; BC_DEEP survives, so the cell count actually moves.
    """
    raw = {"S1": {0.1: {
        "BC_SINGLETON": {"EBER1": {f"U{i}": 1 for i in range(4)}},
        "BC_DEEP": {"EBER1": {f"D{i}": c for i, c in enumerate(counts)}},
    }}}
    p = path / "rebveal_cell_genes.pkl"
    with open(p, "wb") as fh:
        pickle.dump(raw, fh, protocol=4)
    return p


class TestFloorIsRecorded:
    def test_default_floor_is_one_and_is_recorded_as_one(self, tmp_path):
        _v2_pickle(tmp_path)
        out = write_run_diagnostics(str(tmp_path), {"samples": []}, {})
        rs = json.loads(open(out).read())["read_support"]
        assert rs["current_min_reads"] == 1

    def test_configured_floor_is_reported_not_a_hardcoded_one(self, tmp_path):
        """The bug: this field was literally `1`, so a run at >=2 would have
        recorded a floor it did not use."""
        _v2_pickle(tmp_path)
        cfg = {"samples": [], "pipeline": {"min_reads_per_umi": 2}}
        out = write_run_diagnostics(str(tmp_path), cfg, {})
        rs = json.loads(open(out).read())["read_support"]
        assert rs["current_min_reads"] == 2
        assert "min_reads_per_umi=2" in rs["note"]

    def test_is_current_marks_the_configured_row(self, tmp_path):
        _v2_pickle(tmp_path)
        cfg = {"samples": [], "pipeline": {"min_reads_per_umi": 2}}
        out = write_run_diagnostics(str(tmp_path), cfg, {})
        rs = json.loads(open(out).read())["read_support"]
        assert rs["by_threshold"]["2"]["is_current"] is True
        assert rs["by_threshold"]["1"]["is_current"] is False


class TestSingletonWarning:
    def test_warns_while_the_floor_is_below_the_standing_order(self, tmp_path):
        _v2_pickle(tmp_path)
        out = write_run_diagnostics(str(tmp_path), {"samples": []}, {})
        warns = json.loads(open(out).read())["warnings"]
        assert any("read-support" in w for w in warns)

    def test_stops_warning_once_the_floor_is_two(self, tmp_path):
        """At >=2 the gap the warning describes is closed; repeating it would
        just train people to ignore the warning list."""
        _v2_pickle(tmp_path)
        cfg = {"samples": [], "pipeline": {"min_reads_per_umi": 2}}
        out = write_run_diagnostics(str(tmp_path), cfg, {})
        warns = json.loads(open(out).read())["warnings"]
        assert not any("read-support" in w for w in warns)


class TestLoaderStillHonoursTheFloor:
    def test_floor_of_two_drops_the_singletons(self, tmp_path):
        p = _v2_pickle(tmp_path, counts=(1, 1, 1, 5, 5))
        assert load_pickle(p)["S1"][0.1]["BC_DEEP"]["EBER1"] == 5
        assert load_pickle(p, min_reads=2)["S1"][0.1]["BC_DEEP"]["EBER1"] == 2
        assert "BC_SINGLETON" not in load_pickle(p, min_reads=2)["S1"][0.1]

    def test_floor_below_one_is_rejected(self, tmp_path):
        p = _v2_pickle(tmp_path)
        with pytest.raises(ValueError):
            load_pickle(p, min_reads=0)
