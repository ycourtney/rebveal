"""The denominator is as load-bearing as the EBV threshold. Pin it.

WHY THIS EXISTS
---------------
EBV+ prevalence is 1-30 per 10,000 B cells. At that rate the cell-calling step
decides the answer twice over, and rebveal previously had no opinion about it:
``cli.py`` passed ``--soloCellFilter None`` and every downstream rate inherited
whatever barcode list happened to be on disk.

Two failures measured on the 2026-08-08 run:

1. STARsolo's default ``CellRanger2.2 3000 0.99 10`` assumes 3,000 expected
   cells. Against a ~20K recovery target it under-called by up to 2.9x
   (one library 8,042 -> 23,632 under EmptyDrops_CR; another
   12,591 -> 32,527). That inflates every rate AND discards real EBV+ cells as
   "empty droplets" -- wrong in both directions from one cause.

2. A capture-enriched library CANNOT call its own cells. Enrichment strips host
   mRNA (one capture library: median 89 UMI/cell vs its paired GEX's 5,147,
   58x less) and EmptyDrops needs host signal to recognise a cell. That
   library called 11,949 of the 32,527 cells physically in the emulsion.
   Detecting EBV in the enriched library but taking cells from the paired GEX
   recovered EBV+ cells that had been discarded and roughly halved the rate.
"""

from __future__ import annotations

import pytest

from rebveal._cell_denominator import (
    CellDenominator,
    DenominatorSource,
    barcode_overlap,
    resolve_denominator,
)


def _write(tmp_path, name, barcodes):
    p = tmp_path / name
    p.write_text("".join(f"{b}\n" for b in barcodes))
    return p


class TestOverlap:
    def test_identical_lists_overlap_fully(self, tmp_path):
        a = _write(tmp_path, "a.tsv", ["AAA", "BBB", "CCC"])
        b = _write(tmp_path, "b.tsv", ["AAA", "BBB", "CCC"])
        assert barcode_overlap(a, b) == pytest.approx(1.0)

    def test_overlap_is_relative_to_the_ENRICHED_library(self, tmp_path):
        """All of a capture library's cells are GEX cells, but only ~37% the other way.

        The fraction must be computed over the enriched library, or a small
        enriched set inside a large GEX set looks like a poor match.
        """
        enriched = _write(tmp_path, "t.tsv", ["A", "B"])
        gex = _write(tmp_path, "g.tsv", ["A", "B", "C", "D", "E"])
        assert barcode_overlap(enriched, gex) == pytest.approx(1.0)

    def test_zero_overlap_raises_because_it_means_a_format_mismatch(self, tmp_path):
        """Two real libraries always share SOME barcodes. Zero means a suffix
        or whitelist mismatch, and silently falling back to the enriched
        library's own (inflated) denominator would change every rate."""
        a = _write(tmp_path, "a.tsv", ["A", "B"])
        b = _write(tmp_path, "b.tsv", ["C", "D"])
        with pytest.raises(ValueError, match="format mismatch"):
            barcode_overlap(a, b)

    def test_cellranger_minus_one_suffix_is_normalised(self, tmp_path):
        """CellRanger writes `AAA-1`; STARsolo writes `AAA`. Pairing a
        rebveal-aligned TWIST library against a CellRanger GEX run is the exact
        configuration this module exists for."""
        starsolo = _write(tmp_path, "t.tsv", ["AAA", "BBB"])
        cellranger = _write(tmp_path, "g.tsv", ["AAA-1", "BBB-1", "CCC-1"])
        assert barcode_overlap(starsolo, cellranger) == pytest.approx(1.0)

    def test_empty_enriched_list_raises_rather_than_scoring_zero(self, tmp_path):
        empty = _write(tmp_path, "e.tsv", [])
        gex = _write(tmp_path, "g.tsv", ["A", "B"])
        with pytest.raises(ValueError, match="no called cells"):
            barcode_overlap(empty, gex)


class TestResolveDenominator:
    def test_enriched_library_borrows_from_its_pair(self, tmp_path):
        enriched = _write(tmp_path, "twist.tsv", ["A", "B"])
        gex = _write(tmp_path, "gex.tsv", ["A", "B", "C", "D"])
        d = resolve_denominator(enriched, paired=gex, is_enriched=True)
        assert d.source is DenominatorSource.PAIRED
        assert d.n_cells == 4
        assert d.barcodes == {"A", "B", "C", "D"}

    def test_non_enriched_library_uses_its_own_calls(self, tmp_path):
        own = _write(tmp_path, "gex.tsv", ["A", "B", "C"])
        d = resolve_denominator(own, paired=None, is_enriched=False)
        assert d.source is DenominatorSource.OWN
        assert d.n_cells == 3

    def test_enriched_without_a_pair_is_flagged_not_silently_accepted(self, tmp_path):
        """An enriched library with no partner still produces a number.

        It must be marked UNRELIABLE so a rate computed from it can never be
        mistaken for a paired one.
        """
        own = _write(tmp_path, "twist.tsv", ["A", "B"])
        d = resolve_denominator(own, paired=None, is_enriched=True)
        assert d.source is DenominatorSource.OWN_ENRICHED_UNRELIABLE
        assert d.is_reliable is False

    def test_low_overlap_still_pairs_because_that_is_the_point(self, tmp_path):
        """Low overlap means the two libraries DISAGREE about which droplets
        are cells -- which is exactly when the enriched library's own calls are
        least trustworthy. An earlier 0.80 threshold wrongly rejected a
        confirmed same-emulsion pair at 78% overlap.
        """
        enriched = _write(tmp_path, "t.tsv", ["A", "B", "C", "D", "E"])
        gex = _write(tmp_path, "g.tsv", ["A", "B", "C", "X", "Y", "Z"])
        d = resolve_denominator(enriched, paired=gex, is_enriched=True)
        assert d.source is DenominatorSource.PAIRED

    def test_disjoint_barcodes_raise_rather_than_silently_falling_back(self, tmp_path):
        """Falling back here would hand back the enriched library's own
        inflated denominator with a warning that reads like a biological
        finding ("different emulsions"), and a rate about twice the true one."""
        enriched = _write(tmp_path, "t.tsv", ["A", "B"])
        gex = _write(tmp_path, "g.tsv", ["X", "Y"])
        with pytest.raises(ValueError, match="format mismatch"):
            resolve_denominator(enriched, paired=gex, is_enriched=True)


class TestRateGuard:
    def test_rate_per_10k_uses_the_resolved_denominator(self, tmp_path):
        gex = _write(tmp_path, "g.tsv", [f"BC{i}" for i in range(10_000)])
        d = resolve_denominator(gex, paired=None, is_enriched=False)
        assert d.rate_per_10k(5) == pytest.approx(5.0)

    def test_rate_refuses_when_denominator_is_zero(self, tmp_path):
        empty = _write(tmp_path, "e.tsv", [])
        d = resolve_denominator(empty, paired=None, is_enriched=False)
        with pytest.raises(ValueError, match="no called cells"):
            d.rate_per_10k(1)

    def test_provenance_is_recorded_for_every_denominator(self, tmp_path):
        """A rate without its denominator's provenance is unquotable."""
        enriched = _write(tmp_path, "t.tsv", ["A"])
        gex = _write(tmp_path, "g.tsv", ["A", "B"])
        d = resolve_denominator(enriched, paired=gex, is_enriched=True)
        assert isinstance(d, CellDenominator)
        assert d.provenance  # non-empty, human-readable
        assert "paired" in d.provenance.lower()


class TestUnderCallingWarning:
    """rebveal takes cells from an EXTERNAL CellRanger filtered matrix, so the
    denominator is only as good as that run's cell calling. CellRanger/STARsolo
    defaults assume ~3,000 expected cells and under-called by up to 2.9x
    against a ~20K load (LCL1 8,042 -> 23,632 under EmptyDrops_CR). rebveal
    cannot re-call those cells, but it MUST notice and say so.
    """

    def test_flags_under_calling_when_many_barcodes_exceed_the_called_minimum(self):
        from rebveal._cell_denominator import looks_under_called
        # 8,000 called, but 23,000 barcodes carry more UMIs than the weakest
        # called cell -- the LCL1 signature.
        v = looks_under_called(n_called=8_000, n_above_min_called_umi=23_000)
        assert v.under_called is True
        assert "2.9" in v.detail or "2.88" in v.detail

    def test_no_flag_when_the_knee_agrees_with_the_calls(self):
        from rebveal._cell_denominator import looks_under_called
        v = looks_under_called(n_called=11_025, n_above_min_called_umi=11_200)
        assert v.under_called is False

    def test_zero_called_is_not_silently_ok(self):
        from rebveal._cell_denominator import looks_under_called
        v = looks_under_called(n_called=0, n_above_min_called_umi=5_000)
        assert v.under_called is True


class TestUnderCallWiring:
    """W9: the guard must actually run, not just exist.

    Shipping an unwired guard is worse than none, because the module docstring
    reads as though the run performs the check.
    """

    def _layout(self, tmp_path, n_called, n_raw):
        """CellRanger/STARsolo layout: filtered/ next to raw/."""
        base = tmp_path / "solo"
        (base / "filtered").mkdir(parents=True)
        (base / "raw").mkdir(parents=True)
        (base / "filtered" / "barcodes.tsv").write_text(
            "".join(f"BC{i}\n" for i in range(n_called)))
        (base / "raw" / "barcodes.tsv").write_text(
            "".join(f"BC{i}\n" for i in range(n_raw)))
        return base / "filtered" / "barcodes.tsv"

    def test_under_called_denominator_is_flagged_unreliable(self, tmp_path):
        """LCL1: 8,042 called against 23,632 real cells (2.94x)."""
        own = self._layout(tmp_path, 8_042, 23_632)
        d = resolve_denominator(own, paired=None, is_enriched=False)
        assert d.is_reliable is False
        assert "under-called" in d.provenance.lower()

    def test_consistent_calling_stays_reliable(self, tmp_path):
        own = self._layout(tmp_path, 11_025, 11_200)
        d = resolve_denominator(own, paired=None, is_enriched=False)
        assert d.is_reliable is True

    def test_no_raw_matrix_means_no_check_and_no_false_alarm(self, tmp_path):
        p = tmp_path / "barcodes.tsv"
        p.write_text("".join(f"BC{i}\n" for i in range(5_000)))
        d = resolve_denominator(p, paired=None, is_enriched=False)
        assert d.is_reliable is True

    def test_impossible_ratio_raises(self):
        from rebveal._cell_denominator import looks_under_called
        with pytest.raises(ValueError):
            looks_under_called(n_called=100, n_above_min_called_umi=50)
