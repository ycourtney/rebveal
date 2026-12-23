"""Diagnostics must be READ from the run's outputs, never invented.

``_collect_sample_diagnostics`` feeds the detection floor. The floor's whole
purpose is to say whether a zero is interpretable, and it takes ``n_b_cells``.
So a fabricated or guessed B-cell count would manufacture statistical power out
of nothing -- the exact failure the module exists to prevent.

The run already produces what is needed. ``rebveal_metadata.csv`` is written by
the annotate stage as ``cell,is_b_cell`` where ``cell`` is ``{sample}_{barcode}``,
so the per-sample B-cell count is a groupby, not a guess.

The metric is EBV+ **B cells**, so the B-cell denominator is not optional
colour: it is the denominator of the number this tool exists to report.
"""

from __future__ import annotations

import pytest

from rebveal._run import _collect_sample_diagnostics


def _metadata(tmp_path, rows):
    p = tmp_path / "rebveal_metadata.csv"
    p.write_text("cell,is_b_cell\n" + "".join(f"{c},{b}\n" for c, b in rows))
    return p


class TestBCellCounts:
    def test_counts_b_cells_per_sample(self, tmp_path):
        _metadata(tmp_path, [
            ("s1_AAA", "TRUE"), ("s1_BBB", "TRUE"), ("s1_CCC", "FALSE"),
            ("s2_DDD", "TRUE"), ("s2_EEE", "FALSE"), ("s2_FFF", "FALSE"),
        ])
        cfg = {"samples": [{"name": "s1"}, {"name": "s2"}]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert got["s1"]["b_cells"] == 2
        assert got["s2"]["b_cells"] == 1

    def test_barcode_containing_underscores_still_attributes_correctly(self, tmp_path):
        """`cell` is `{sample}_{barcode}` and sample names contain underscores
        (`sampleC2_hyb`). Splitting on the FIRST underscore would shred them."""
        _metadata(tmp_path, [
            ("sampleC2_hyb_AAACCC", "TRUE"),
            ("sampleC2_hyb_GGGTTT", "TRUE"),
            ("sampleC2_gex_AAACCC", "FALSE"),
        ])
        cfg = {"samples": [{"name": "sampleC2_hyb"}, {"name": "sampleC2_gex"}]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert got["sampleC2_hyb"]["b_cells"] == 2
        assert got["sampleC2_gex"]["b_cells"] == 0

    def test_absent_metadata_leaves_b_cells_absent(self, tmp_path):
        """No annotation means no B-cell count. It must NOT default to the
        total cell count, which would silently overstate power ~8x."""
        cfg = {"samples": [{"name": "s1"}]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert got["s1"].get("b_cells") is None

    def test_a_sample_with_no_b_cells_records_zero_not_missing(self, tmp_path):
        """Zero B cells is a real, reportable finding (the assay found none);
        it is different from 'we never annotated'."""
        _metadata(tmp_path, [("s1_AAA", "FALSE"), ("s1_BBB", "FALSE")])
        cfg = {"samples": [{"name": "s1"}]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert got["s1"]["b_cells"] == 0

    def test_malformed_metadata_does_not_abort_the_run(self, tmp_path):
        (tmp_path / "rebveal_metadata.csv").write_text("this is not a csv we know\n")
        cfg = {"samples": [{"name": "s1"}]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert "s1" in got            # sample still present, just without counts

    def test_every_configured_sample_appears(self, tmp_path):
        """A sample missing from the output reads as a sample with nothing to
        report, which is not the same as a sample that was never processed."""
        _metadata(tmp_path, [("s1_AAA", "TRUE")])
        cfg = {"samples": [{"name": "s1"}, {"name": "s2"}]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert set(got) == {"s1", "s2"}


class TestBCellSourceForCaptureLibraries:
    """W5: a capture library's own matrix is the ONE place B cells cannot be
    counted.

    `_annotate` classifies from the sample's own `cellranger_dir`. For a TWIST
    library that matrix is host-stripped (median 89 UMI/cell vs its paired GEX's
    5,147), so the marker classifier scores every panel at zero and assigns
    `Unknown` -> `is_b_cell FALSE` for nearly every cell. The detection floor
    then runs on a near-zero B-cell denominator, on exactly the libraries the
    tool exists to serve -- and contradicts the paired denominator recorded two
    fields above it in the same JSON.
    """

    def test_capture_sample_prefers_its_paired_library_b_cells(self, tmp_path):
        _metadata(tmp_path, [
            # host-stripped TWIST matrix: almost nothing classifies as a B cell
            ("sampleC2_hyb_AAA", "FALSE"), ("sampleC2_hyb_BBB", "FALSE"),
            # the paired GEX has real B cells
            ("sampleC2_gex_AAA", "TRUE"), ("sampleC2_gex_BBB", "TRUE"),
            ("sampleC2_gex_CCC", "TRUE"), ("sampleC2_gex_DDD", "FALSE"),
        ])
        cfg = {"capture_mode": "hyb", "samples": [
            {"name": "sampleC2_hyb", "paired_sample": "sampleC2_gex"},
            {"name": "sampleC2_gex"},
        ]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert got["sampleC2_hyb"]["b_cells"] == 3, (
            "a capture library must take its B-cell count from the paired "
            "poly-dT library, not from its own host-stripped matrix")
        assert got["sampleC2_gex"]["b_cells"] == 3

    def test_non_capture_sample_uses_its_own_b_cells(self, tmp_path):
        _metadata(tmp_path, [("LC1_AAA", "TRUE"), ("LC1_BBB", "FALSE")])
        cfg = {"samples": [{"name": "LC1"}]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert got["LC1"]["b_cells"] == 1

    def test_capture_sample_without_a_pair_keeps_its_own_count_but_is_suspect(self, tmp_path):
        """No pair configured: fall back rather than drop the field, but the
        denominator warning already flags the sample as unreliable."""
        _metadata(tmp_path, [("T_AAA", "FALSE"), ("T_BBB", "FALSE")])
        cfg = {"capture_mode": "hyb", "samples": [{"name": "T"}]}
        got = _collect_sample_diagnostics(cfg, str(tmp_path))
        assert got["T"]["b_cells"] == 0
