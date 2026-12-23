"""The hyb path must report what the detection floor needs.

`write_run_diagnostics` computes a floor only when it has BOTH a numerator
(`ebv_cells`) and a B-cell denominator (`b_cells`). `_collect_sample_diagnostics`
reads them from `summary.json` as `per_sample_calls` / `per_sample_b_cells`.

The hyb path wrote neither, so every capture run -- the most sensitive assay
rebveal supports, and the one whose results are most often zero -- returned
`detection_floor: null`. Measured on 19 TWIST libraries 2026-10-14: all 19.

That silence is the exact failure the floor exists to prevent, and the hyb
path's own zero-call warning tells the reader to go consult the floor it
cannot produce.

Both keys have to arrive together. `_collect_sample_diagnostics` returns as
soon as either is present, so writing only the numerator would leave the
denominator unread AND skip the W5 paired-library borrowing for any standard
sample sharing the config.
"""

from __future__ import annotations

import gzip
import json

import pytest

from rebveal._capture_mode import build_hyb_summary, count_b_cells
from rebveal._run import _collect_sample_diagnostics


def _rows(*cells):
    return [{"cell": c, "confidence": "count_only"} for c in cells]


class TestPerSampleCalls:
    def test_counts_calls_per_sample(self):
        got = build_hyb_summary(_rows("s1_AAA", "s1_BBB", "s2_CCC"), ["s1", "s2"])
        assert got["per_sample_calls"] == {"s1": 2, "s2": 1}

    def test_sample_name_containing_underscores_attributes_correctly(self):
        """`cell` is `{sample}_{barcode}` and sample names contain underscores
        (`sampleC2_hyb`). Shortest-first matching would credit capture cells to
        `sampleC2_gex`."""
        got = build_hyb_summary(
            _rows("sampleC2_hyb_AAA", "sampleC2_hyb_GGG", "sampleC2_gex_AAA"),
            ["sampleC2_gex", "sampleC2_hyb"])
        assert got["per_sample_calls"] == {"sampleC2_gex": 1, "sampleC2_hyb": 2}

    def test_a_sample_with_no_calls_is_zero_not_missing(self):
        """An omitted sample reads as 'nothing to report'. A hyb zero is the
        whole point of the floor, so it must be an explicit 0."""
        got = build_hyb_summary(_rows("s1_AAA"), ["s1", "s2"])
        assert got["per_sample_calls"]["s2"] == 0

    def test_existing_summary_fields_are_preserved(self):
        rows = [{"cell": "s1_AAA", "confidence": "splice_certain"},
                {"cell": "s1_BBB", "confidence": "count_only"}]
        got = build_hyb_summary(rows, ["s1"])
        assert got["capture_mode"] == "hyb"
        assert got["reference"] == "NC_007605"
        assert got["n_positive"] == 2
        assert got["n_splice_certain"] == 1
        assert got["n_count_only"] == 1


class TestPerSampleBCells:
    def test_carries_the_supplied_counts(self):
        got = build_hyb_summary(_rows("s1_AAA"), ["s1"], b_cells={"s1": 4096})
        assert got["per_sample_b_cells"] == {"s1": 4096}

    def test_an_uncountable_sample_is_omitted_not_zeroed(self):
        """Zero B cells makes any per-B-cell rate UNDEFINED, which is a
        different statement from 'we could not count'. Writing 0 would assert
        the first while meaning the second."""
        got = build_hyb_summary(_rows("s1_AAA"), ["s1", "s2"],
                                b_cells={"s1": 10, "s2": None})
        assert got["per_sample_b_cells"] == {"s1": 10}
        assert "s2" not in got["per_sample_b_cells"]

    def test_no_b_cells_at_all_omits_the_key_entirely(self):
        got = build_hyb_summary(_rows("s1_AAA"), ["s1"])
        assert "per_sample_b_cells" not in got


def _matrix(d):
    """Minimal CellRanger matrix: 1 B cell (MS4A1), 1 T cell (CD3E)."""
    d.mkdir(parents=True, exist_ok=True)
    feats = "ENSG1\tMS4A1\tGene Expression\nENSG2\tCD3E\tGene Expression\n"
    bcs = "AAACCCAAGAAACACT-1\nAAACCCAAGAAACCCA-1\n"
    mtx = ("%%MatrixMarket matrix coordinate integer general\n"
           "%\n2 2 2\n1 1 50\n2 2 70\n")
    for name, text in (("features.tsv", feats), ("barcodes.tsv", bcs),
                       ("matrix.mtx", mtx)):
        with gzip.open(d / f"{name}.gz", "wt") as fh:
            fh.write(text)
    return d


class TestCountBCells:
    def test_counts_b_lineage_cells_from_a_cellranger_matrix(self, tmp_path):
        d = _matrix(tmp_path / "filtered_feature_bc_matrix")
        assert count_b_cells("s1", str(d), str(tmp_path)) == 1

    def test_a_missing_matrix_returns_none_rather_than_zero(self, tmp_path):
        """A directory that is not there is not a library with no B cells."""
        assert count_b_cells("s1", str(tmp_path / "nope"), str(tmp_path)) is None


class TestTheFloorActuallyComputes:
    def test_a_hyb_summary_gives_the_collector_both_halves(self, tmp_path):
        """The end the whole change exists for: summary.json written by the
        hyb path feeds `_collect_sample_diagnostics` a numerator AND a
        denominator, so a floor can be computed."""
        summary = build_hyb_summary(_rows("s1_AAA", "s1_BBB"), ["s1"],
                                    b_cells={"s1": 19392})
        (tmp_path / "summary.json").write_text(json.dumps(summary))
        got = _collect_sample_diagnostics({"samples": [{"name": "s1"}]}, str(tmp_path))
        assert got["s1"]["ebv_cells"] == 2
        assert got["s1"]["b_cells"] == 19392


class TestResolvingBCellsFromConfig:
    def test_prefers_the_paired_library_matrix(self, tmp_path):
        """A hyb library's own matrix is host-stripped, so its B-cell count is
        near-zero by construction. The pair is the only honest source."""
        from rebveal._capture_mode import hyb_b_cell_counts

        paired = _matrix(tmp_path / "pair" / "filtered_feature_bc_matrix")
        own = tmp_path / "own" / "filtered_feature_bc_matrix"
        own.mkdir(parents=True)
        cfg = {"samples": [{"name": "s1",
                            "cellranger_dir": str(own.parent),
                            "paired_cellranger_dir": str(paired.parent)}]}
        assert hyb_b_cell_counts(cfg, str(tmp_path)) == {"s1": 1}

    def test_falls_back_to_its_own_dir_when_no_pair_is_named(self, tmp_path):
        from rebveal._capture_mode import hyb_b_cell_counts

        own = _matrix(tmp_path / "own" / "filtered_feature_bc_matrix")
        cfg = {"samples": [{"name": "s1", "cellranger_dir": str(own.parent)}]}
        assert hyb_b_cell_counts(cfg, str(tmp_path)) == {"s1": 1}

    def test_an_unreadable_matrix_yields_none_not_zero(self, tmp_path):
        from rebveal._capture_mode import hyb_b_cell_counts

        cfg = {"samples": [{"name": "s1",
                            "cellranger_dir": str(tmp_path / "absent")}]}
        assert hyb_b_cell_counts(cfg, str(tmp_path)) == {"s1": None}
