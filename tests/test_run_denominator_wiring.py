"""A rate must never leave the pipeline without its denominator's provenance.

`_cell_denominator` existed but nothing imported it, so the run still inherited
whatever barcode list was on disk and said nothing about it. These tests pin the
wiring, not the arithmetic (that lives in test_cell_denominator.py).

The two states that must be distinguishable in the run output:

  * a poly-dT library using its own CellRanger cells -- fine, report normally
  * a capture-enriched library using its OWN cells because no pair was
    configured -- the denominator is too small and the rate is inflated, and
    that has to be visible in `summary.json`, not just a log line someone
    scrolled past.

Measured cost of not distinguishing them (2026-08-08): a capture library called
11,949 of the 32,527 cells in its emulsion, reporting 79.50 per 10K where the
paired denominator gives 39.04 -- and 32 real EBV+ cells were discarded as
ambient at the same time.
"""

from __future__ import annotations

import json

import pytest

from rebveal._run import resolve_sample_denominator


def _cells(tmp_path, name, n, prefix="BC"):
    d = tmp_path / name / "filtered_feature_bc_matrix"
    d.mkdir(parents=True)
    (d / "barcodes.tsv").write_text("".join(f"{prefix}{i}\n" for i in range(n)))
    return tmp_path / name


class TestWiring:
    def test_polydt_sample_uses_own_cells_and_is_reliable(self, tmp_path):
        cr = _cells(tmp_path, "gex", 10_000)
        d = resolve_sample_denominator({"name": "s1", "cellranger_dir": str(cr)})
        assert d.n_cells == 10_000
        assert d.is_reliable is True

    def test_enriched_sample_without_a_pair_is_marked_unreliable(self, tmp_path):
        cr = _cells(tmp_path, "twist", 11_949)
        d = resolve_sample_denominator(
            {"name": "s1", "cellranger_dir": str(cr), "enriched": True})
        assert d.is_reliable is False
        assert "inflated" in d.provenance.lower()

    def test_enriched_sample_borrows_from_its_configured_pair(self, tmp_path):
        tw = _cells(tmp_path, "twist", 11_949)
        gx = _cells(tmp_path, "gex", 32_527)
        # same emulsion: every TWIST barcode is also a GEX barcode
        d = resolve_sample_denominator(
            {"name": "s1", "cellranger_dir": str(tw), "enriched": True,
             "paired_cellranger_dir": str(gx)})
        assert d.n_cells == 32_527
        assert d.is_reliable is True
        assert "paired" in d.provenance.lower()

    def test_rate_uses_the_borrowed_denominator(self, tmp_path):
        tw = _cells(tmp_path, "twist", 10_000)
        gx = _cells(tmp_path, "gex", 40_000)
        d = resolve_sample_denominator(
            {"name": "s1", "cellranger_dir": str(tw), "enriched": True,
             "paired_cellranger_dir": str(gx)})
        # 100 EBV+ cells is 25/10K against 40,000, not 100/10K against 10,000
        assert d.rate_per_10k(100) == pytest.approx(25.0)

    def test_missing_cellranger_dir_raises_rather_than_guessing(self, tmp_path):
        with pytest.raises((FileNotFoundError, OSError)):
            resolve_sample_denominator(
                {"name": "s1", "cellranger_dir": str(tmp_path / "nope")})


class TestSummaryRecord:
    def test_provenance_is_json_serialisable_for_summary(self, tmp_path):
        """summary.json must carry the provenance, or a downstream reader has
        no way to know an enriched library used its own inflated denominator."""
        from rebveal._run import denominator_summary
        cr = _cells(tmp_path, "twist", 5_000)
        d = resolve_sample_denominator(
            {"name": "s1", "cellranger_dir": str(cr), "enriched": True})
        rec = denominator_summary(d)
        json.dumps(rec)                      # must not raise
        assert rec["n_cells"] == 5_000
        assert rec["reliable"] is False
        assert rec["source"]
        assert rec["provenance"]
