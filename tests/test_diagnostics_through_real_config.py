"""Exercise diagnostics through the REAL config path, not a hand-built dict.

WHY THIS FILE EXISTS
--------------------
Three critical bugs shipped past a 922-test suite because every diagnostics test
constructed its own config dict and called the helpers directly. The worst of
them:

``enriched`` is a TOP-LEVEL key that ``load_run_config`` derives from
``library_prep``. It is cohort-wide and is not part of the per-sample schema.
Every new call site read ``sample.get("enriched")``, which is ``None`` for every
real config -- so the entire capture-library protection was inert, and it
stamped ``reliable: true`` on precisely the denominators it existed to flag.
A capture library would have been written to ``rebveal_diagnostics.json`` at
more than 2.5x its paired-denominator rate, marked reliable.

The tests passed because they all set ``{"enriched": True}`` per sample, a shape
no user config ever has.

So: these tests start from a YAML file and go through ``load_run_config``. If a
key moves or is renamed, they fail. A test that builds its own input can only
prove the helper works on input the helper already understands.
"""

from __future__ import annotations

import json

import pytest
import yaml

from rebveal._run import (
    _collect_sample_diagnostics,
    _is_host_depleted,
    load_run_config,
    resolve_sample_denominator,
    write_run_diagnostics,
)


def _cellranger(tmp_path, name, n, suffix=""):
    d = tmp_path / name / "filtered_feature_bc_matrix"
    d.mkdir(parents=True)
    (d / "barcodes.tsv").write_text("".join(f"BC{i}{suffix}\n" for i in range(n)))
    return str(tmp_path / name)


def _config(tmp_path, library_prep, samples, **extra):
    # load_run_config fails fast without a real index/whitelist, so point them
    # at existing files: this test exercises key RESOLUTION, not alignment.
    idx = tmp_path / "idx"; idx.mkdir(exist_ok=True)
    wl = tmp_path / "whitelist.txt"; wl.write_text("AAACCTGAGAAACCAT\n")
    cfg = {"library_prep": library_prep, "output_dir": str(tmp_path / "out"),
           "star_index": str(idx), "whitelist": str(wl),
           "samples": samples, **extra}
    p = tmp_path / "study.yaml"
    p.write_text(yaml.safe_dump(cfg))
    return str(p)


class TestEnrichedIsCohortLevel:
    """The C1 regression. `enriched` is derived top-level, never per-sample.

    These cases pass `gex_absent_ack=True` because 1.17.1 made a GEX library
    entry mandatory for an enrichment cohort (`assert_gex_present`). A
    `paired_cellranger_dir` is a matrix path, not a library entry, so it does
    not satisfy that guard. The subject here is `enriched` derivation and
    denominator resolution, so the absence is acknowledged rather than padded
    around with a second sample the assertions would have to skip.
    """

    def test_twist_prep_is_recognised_as_host_depleted(self, tmp_path):
        """`library_prep: twist` derives enriched=False with capture_mode=hyb.
        Checking `enriched` alone misses TWIST -- the exact library class this
        protection exists for."""
        tw = _cellranger(tmp_path, "tw", 11_949)
        path = _config(tmp_path, "twist", [
            {"name": "sampleC2_hyb", "r1": __file__, "r2": __file__,
             "cellranger_dir": tw}], gex_absent_ack=True)
        cfg = load_run_config(path)
        assert cfg.get("capture_mode") == "hyb"
        assert cfg.get("enriched") is False, (
            "in this codebase `enriched` means matrix-substrate, NOT "
            "EBV-enriched; TWIST derives False and that is why checking it "
            "alone was the bug")
        assert _is_host_depleted(cfg["samples"][0], cfg) is True

    def test_enriched_sample_without_a_pair_is_flagged_via_real_config(self, tmp_path):
        tw = _cellranger(tmp_path, "tw", 11_949)
        path = _config(tmp_path, "twist", [
            {"name": "sampleC2_hyb", "r1": __file__, "r2": __file__,
             "cellranger_dir": tw}], gex_absent_ack=True)
        cfg = load_run_config(path)
        den = resolve_sample_denominator(cfg["samples"][0], cfg)
        assert den.is_reliable is False, (
            "a capture library using its own cells reports a rate more than "
            "2.5x what the paired denominator gives")

    def test_enriched_sample_with_a_pair_borrows_via_real_config(self, tmp_path):
        tw = _cellranger(tmp_path, "tw", 11_949)
        gx = _cellranger(tmp_path, "gx", 32_527)
        path = _config(tmp_path, "twist", [
            {"name": "sampleC2_hyb", "r1": __file__, "r2": __file__,
             "cellranger_dir": tw, "paired_cellranger_dir": gx}],
            gex_absent_ack=True)
        cfg = load_run_config(path)
        den = resolve_sample_denominator(cfg["samples"][0], cfg)
        assert den.n_cells == 32_527
        assert den.is_reliable is True

    def test_plain_10x_prep_is_not_host_depleted(self, tmp_path):
        gx = _cellranger(tmp_path, "gx", 30_000)
        path = _config(tmp_path, "none", [
            {"name": "LC_GEX", "r1": __file__, "r2": __file__,
             "cellranger_dir": gx}])
        cfg = load_run_config(path)
        den = resolve_sample_denominator(cfg["samples"][0], cfg)
        assert den.is_reliable is True


class TestObservedCountsAreNotAssumedZero:
    """The C2 regression: absent EBV+ counts must not become 0."""

    def test_absent_ebv_count_yields_no_floor_and_a_warning(self, tmp_path):
        out = tmp_path / "out"; out.mkdir()
        gx = _cellranger(tmp_path, "gx", 30_000)
        cfg = {"samples": [{"name": "s1", "cellranger_dir": gx}]}
        p = write_run_diagnostics(str(out), cfg, {"s1": {"b_cells": 5_000}})
        d = json.loads(open(p).read())
        assert d["samples"]["s1"]["detection_floor"] is None
        assert any("do NOT read the absent value as zero" in w.lower() or
                   "absent value as zero" in w for w in d["warnings"])

    def test_counts_are_read_from_the_call_summary(self, tmp_path):
        """`_call_internal` writes per_sample_calls / per_sample_b_cells."""
        out = tmp_path / "out"; out.mkdir()
        (out / "summary.json").write_text(json.dumps({
            "per_sample_calls": {"sampleC2_hyb": 127},
            "per_sample_b_cells": {"sampleC2_hyb": 3903}}))
        cfg = {"samples": [{"name": "sampleC2_hyb"}]}
        got = _collect_sample_diagnostics(cfg, str(out))
        assert got["sampleC2_hyb"]["ebv_cells"] == 127
        assert got["sampleC2_hyb"]["b_cells"] == 3903

    def test_a_real_positive_is_not_written_as_an_informative_negative(self, tmp_path):
        """The retraction-shaped output: 127 EBV+ cells reported as a zero that
        may be quoted as absence."""
        out = tmp_path / "out"; out.mkdir()
        (out / "summary.json").write_text(json.dumps({
            "per_sample_calls": {"sampleC2_hyb": 127},
            "per_sample_b_cells": {"sampleC2_hyb": 3903}}))
        tw = _cellranger(tmp_path, "tw", 11_949)
        gx = _cellranger(tmp_path, "gx", 32_527)
        cfg = {"capture_mode": "hyb", "samples": [
            {"name": "sampleC2_hyb", "cellranger_dir": tw,
             "paired_cellranger_dir": gx}]}
        per = _collect_sample_diagnostics(cfg, str(out))
        p = write_run_diagnostics(str(out), cfg, per)
        rec = json.loads(open(p).read())["samples"]["sampleC2_hyb"]
        assert rec["ebv_cells"] == 127
        # renamed from "positive": at 0.13-0.16% FPR over this many cells the
        # expected false positives are non-trivial, so the verdict names the
        # OBSERVATION and leaves the biological claim to the reader.
        assert rec["detection_floor"]["verdict"] == "observed_nonzero"
        assert rec["denominator"]["n_cells"] == 32_527
        assert rec["denominator"]["reliable"] is True


class TestBarcodeSuffixInteroperability:
    """The C3 regression: CellRanger `-1` vs STARsolo bare."""

    def test_cellranger_gex_pairs_with_starsolo_twist(self, tmp_path):
        tw = _cellranger(tmp_path, "tw", 5_000, suffix="")
        gx = _cellranger(tmp_path, "gx", 20_000, suffix="-1")
        cfg = {"capture_mode": "hyb", "samples": [
            {"name": "T", "cellranger_dir": tw, "paired_cellranger_dir": gx}]}
        den = resolve_sample_denominator(cfg["samples"][0], cfg)
        assert den.n_cells == 20_000
        assert den.is_reliable is True


class TestBothPipelinesEmitDiagnostics:
    """Found by the first real end-to-end run, not by any unit test.

    `run_pipeline` EARLY-RETURNS into `_run_capture_pipeline` when
    `capture_mode == "hyb"`. The diagnostics call sat at the end of the standard
    path only, so the hyb branch never reached it -- and hyb IS the TWIST/capture
    path, i.e. exactly the libraries whose denominator and power most need
    reporting. `rebveal_diagnostics.json` was simply absent from that run.

    Same class of mistake as reading `enriched` off the sample dict: wiring the
    path in front of me rather than the path that matters.
    """

    def test_both_pipeline_entry_points_write_diagnostics(self):
        """Every terminal path in run_pipeline must emit diagnostics."""
        import inspect

        from rebveal import _run

        std = inspect.getsource(_run.run_pipeline)
        hyb = inspect.getsource(_run._run_capture_pipeline)
        assert "write_run_diagnostics" in std, (
            "standard pipeline does not emit diagnostics")
        assert "write_run_diagnostics" in hyb, (
            "hyb/capture pipeline does not emit diagnostics -- this is the "
            "TWIST path, whose denominators are the ones that most need it")
