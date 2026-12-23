"""The hyb/TWIST path must refuse a mismatched reference, not report zero.

WHAT HAPPENED
-------------
A real end-to-end run pointed the hyb pipeline at `star_RESCUE` (a V01555.2
index) while the hyb caller looks for NC_007605 features. It ran to completion
and wrote `n_positive: 0` on a hybrid-capture subset carrying roughly 108,000
EBV reads.

The config was mine. The silence is rebveal's: the STANDARD path raises
`NoEbvReadsError` on exactly this situation ("This is almost always a reference
mismatch, not a biological zero"), while the hyb path had no contig check and no
zero guard at all.

That asymmetry is the wrong way round. Hyb IS the TWIST path -- the most
sensitive assay, whose zeros are the most consequential -- and `_run.py:893`
already records the same hazard from a previous encounter: "NC_007605.fna gave
0 motif-strand reads, V01555.2.fna gave 46,195."
"""

from __future__ import annotations

import pytest

from rebveal._capture_mode import HYB_CONTIGS, assert_hyb_reference


class TestHybReferenceGuard:
    def test_v01555_index_is_rejected_for_the_hyb_path(self):
        """star_RESCUE is V01555.2-based; the hyb caller needs NC_007605."""
        with pytest.raises(ValueError, match="NC_007605"):
            assert_hyb_reference(["chr1", "V01555.2", "EBV_DEL", "V01555_TRJUNC"])

    def test_nc007605_index_is_accepted(self):
        assert_hyb_reference(["chr1", "chr2", "NC_007605.1"]) is None

    def test_error_names_both_what_was_found_and_what_is_needed(self):
        """A reference error a user cannot act on is barely better than zero."""
        with pytest.raises(ValueError) as exc:
            assert_hyb_reference(["chr1", "V01555.2"])
        msg = str(exc.value)
        assert "V01555.2" in msg          # what you gave it
        assert "NC_007605" in msg         # what it needs
        assert "0" in msg or "zero" in msg.lower()   # why you would otherwise see zero

    def test_no_ebv_contig_at_all_is_also_rejected(self):
        with pytest.raises(ValueError):
            assert_hyb_reference(["chr1", "chr2", "chrM"])

    def test_hyb_contigs_constant_is_exported(self):
        assert any("NC_007605" in c for c in HYB_CONTIGS)
