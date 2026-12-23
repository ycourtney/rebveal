"""Every run must emit the evidence needed to judge its own numbers.

Before this, ``run_pipeline`` ended at ``_call()`` and wrote no summary. A user
received EBV+ counts with no way to answer any of:

  * how many cells is that out of, and where did that denominator come from?
  * was this library even capable of detecting a positive?
  * if it found nothing, WHY -- no virus, unbarcoded material, or ambient?

All three answers existed as modules nothing imported. These tests pin the
contract that a run writes them to ``rebveal_diagnostics.json``, because a
number a reader cannot audit is a number that gets over-read. Every retraction
in this project's history came from a figure quoted without its caveat.
"""

from __future__ import annotations

import json

import pytest

from rebveal._run import write_run_diagnostics


def _cells(tmp_path, name, n):
    d = tmp_path / name / "filtered_feature_bc_matrix"
    d.mkdir(parents=True)
    (d / "barcodes.tsv").write_text("".join(f"BC{i}\n" for i in range(n)))
    return str(tmp_path / name)


class TestDiagnosticsFile:
    def test_writes_a_json_file_keyed_by_sample(self, tmp_path):
        out = tmp_path / "out"; out.mkdir()
        cfg = {"samples": [{"name": "s1", "cellranger_dir": _cells(tmp_path, "s1", 10_000)}]}
        p = write_run_diagnostics(str(out), cfg, {"s1": {"ebv_cells": 5, "b_cells": 1200}})
        data = json.loads(open(p).read())
        assert "s1" in data["samples"]

    def test_records_denominator_provenance(self, tmp_path):
        out = tmp_path / "out"; out.mkdir()
        cfg = {"samples": [{"name": "s1", "cellranger_dir": _cells(tmp_path, "s1", 8_000)}]}
        p = write_run_diagnostics(str(out), cfg, {"s1": {"ebv_cells": 2, "b_cells": 900}})
        rec = json.loads(open(p).read())["samples"]["s1"]
        assert rec["denominator"]["n_cells"] == 8_000
        assert rec["denominator"]["reliable"] is True
        assert rec["denominator"]["provenance"]

    def test_flags_an_enriched_sample_with_no_pair(self, tmp_path):
        out = tmp_path / "out"; out.mkdir()
        cfg = {"samples": [{"name": "tw", "enriched": True,
                            "cellranger_dir": _cells(tmp_path, "tw", 11_949)}]}
        p = write_run_diagnostics(str(out), cfg, {"tw": {"ebv_cells": 95, "b_cells": 1400}})
        rec = json.loads(open(p).read())["samples"]["tw"]
        assert rec["denominator"]["reliable"] is False
        assert "inflated" in rec["denominator"]["provenance"].lower()

    def test_records_the_detection_floor_verdict(self, tmp_path):
        """A zero from a tiny library must be labelled UNDERPOWERED, not
        reported as absence. The library this models had ~253 B cells and 10% power."""
        out = tmp_path / "out"; out.mkdir()
        cfg = {"samples": [{"name": "tiny", "cellranger_dir": _cells(tmp_path, "tiny", 2_112)}]}
        p = write_run_diagnostics(str(out), cfg, {"tiny": {"ebv_cells": 0, "b_cells": 253}})
        rec = json.loads(open(p).read())["samples"]["tiny"]
        assert rec["detection_floor"]["verdict"] == "underpowered"
        assert rec["detection_floor"]["interpretable_negative"] is False

    def test_records_the_funnel_when_counts_are_supplied(self, tmp_path):
        """Molecules survive but land in empty droplets."""
        out = tmp_path / "out"; out.mkdir()
        cfg = {"samples": [{"name": "n3", "cellranger_dir": _cells(tmp_path, "n3", 6_819)}]}
        p = write_run_diagnostics(str(out), cfg, {"n3": {
            "ebv_cells": 0, "b_cells": 818,
            "funnel": {"reads": 27_935, "non_eber": 4_654, "valid_cb": 4_624,
                       "molecules": 8, "mol_2plus": 2, "cells": 0}}})
        rec = json.loads(open(p).read())["samples"]["n3"]
        assert rec["funnel"]["stage"] == "ambient_not_cells"
        assert "ambient" in rec["funnel"]["report"].lower()

    def test_absent_optional_inputs_do_not_crash_the_run(self, tmp_path):
        """Diagnostics are best-effort: a missing B-cell count must not abort a
        pipeline that otherwise succeeded."""
        out = tmp_path / "out"; out.mkdir()
        cfg = {"samples": [{"name": "s1", "cellranger_dir": _cells(tmp_path, "s1", 5_000)}]}
        p = write_run_diagnostics(str(out), cfg, {"s1": {"ebv_cells": 1}})
        rec = json.loads(open(p).read())["samples"]["s1"]
        assert rec["denominator"]["n_cells"] == 5_000
        assert rec["detection_floor"] is None      # cannot compute without B cells

    def test_unreadable_sample_is_recorded_not_silently_dropped(self, tmp_path):
        out = tmp_path / "out"; out.mkdir()
        cfg = {"samples": [{"name": "gone", "cellranger_dir": str(tmp_path / "nope")}]}
        p = write_run_diagnostics(str(out), cfg, {"gone": {"ebv_cells": 0}})
        rec = json.loads(open(p).read())["samples"]["gone"]
        assert rec["error"]


class TestTopLevelWarnings:
    def test_run_level_warnings_collect_the_unquotable_samples(self, tmp_path):
        """A reader scanning one field must see which numbers need a caveat."""
        out = tmp_path / "out"; out.mkdir()
        # 'ok' must be genuinely powered at BOTH ends of the prior. On poly-dT
        # that needs ~225,000 B cells (30,000 x the measured 7.5x capture gap),
        # which is exactly why GEX-only cohorts cannot support a negative --
        # even 40,000 B cells gives only 41% power at the healthy rate.
        # 'ok' needs BOTH: adequate power AND a reliable denominator. Being
        # capture-enriched buys the power; without a paired poly-dT library it
        # would still (correctly) warn about an inflated denominator. The two
        # checks are independent and both must pass for a quotable number.
        cfg = {"samples": [
            {"name": "ok", "enriched": True,
             "cellranger_dir": _cells(tmp_path, "ok", 50_000),
             "paired_cellranger_dir": _cells(tmp_path, "ok_gex", 50_000)},
            {"name": "tiny", "cellranger_dir": _cells(tmp_path, "tiny", 2_000)},
        ]}
        p = write_run_diagnostics(str(out), cfg, {
            "ok": {"ebv_cells": 0, "b_cells": 40_000},
            "tiny": {"ebv_cells": 0, "b_cells": 200}})
        data = json.loads(open(p).read())
        assert any("tiny" in w for w in data["warnings"])
        assert not any("'ok'" in w for w in data["warnings"])
