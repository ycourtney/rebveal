"""The GTF must match the BAM's contigs, exactly as the FASTA already does.

THE DEFECT
----------
`DEFAULT_GTF` is `reference/ebv_nc007605.gtf`, which annotates NC_007605.1 and
EBV_DEL. A star_RESCUE BAM is aligned to V01555.2, EBV_DEL and V01555_TRJUNC.
The only shared contig is EBV_DEL, so **V01555.2 -- the main 172 kb EBV genome,
141 exons -- was entirely unannotated** and the run proceeded silently.

Measured on a real end-to-end run of a hybrid-capture library against
star_RESCUE:

    "4 EBV genes discovered (at selected thresholds)"
    precision_filter applied: false
      reason: "reference annotates only 1 late/structural lytic genes (need 5)"

`reference/rescue/ebv_rescue.gtf` annotates all three RESCUE contigs and was
packaged but never selected automatically.

WHY THIS IS THE SAME BUG TWICE
------------------------------
`_run.py` already resolves the reference FASTA BY CONTIG, and its comment
records why: "Picking `NC_007605.fna` for a BAM aligned to V01555.2 loads a
reference no read can be looked up in... NC_007605.fna gave 0 motif-strand
reads, V01555.2.fna gave 46,195." The GTF sat one file away and never got the
same treatment.
"""

from __future__ import annotations

import pytest

from rebveal._build_pickle import gtf_contigs, resolve_gtf_for_contigs


class TestPackagedGtfCoverage:
    def test_rescue_gtf_covers_all_three_rescue_contigs(self):
        from rebveal._build_pickle import RESCUE_GTF
        assert gtf_contigs(RESCUE_GTF) >= {"V01555.2", "EBV_DEL", "V01555_TRJUNC"}

    def test_nc007605_gtf_does_not_cover_v01555(self):
        from rebveal._build_pickle import DEFAULT_GTF
        assert "V01555.2" not in gtf_contigs(DEFAULT_GTF)


class TestResolution:
    def test_rescue_bam_gets_the_rescue_gtf(self):
        """The case that silently failed."""
        chosen = resolve_gtf_for_contigs({"V01555.2", "EBV_DEL", "V01555_TRJUNC"})
        assert "rescue" in str(chosen)

    def test_nc007605_bam_gets_the_nc007605_gtf(self):
        chosen = resolve_gtf_for_contigs({"NC_007605.1", "EBV_DEL"})
        assert "nc007605" in str(chosen)

    def test_v01555_only_bam_is_covered(self):
        chosen = resolve_gtf_for_contigs({"V01555.2"})
        assert "V01555.2" in gtf_contigs(chosen)

    def test_an_explicit_gtf_is_never_overridden(self):
        """A user who names a GTF means it; resolution is only for the default."""
        from rebveal._build_pickle import DEFAULT_GTF
        chosen = resolve_gtf_for_contigs({"V01555.2"}, explicit=DEFAULT_GTF)
        assert chosen == DEFAULT_GTF

    def test_unknown_contigs_raise_rather_than_silently_defaulting(self):
        """Defaulting here is what produced a run annotating one contig of three
        and reporting '4 EBV genes discovered' as though that were the answer."""
        with pytest.raises(ValueError, match="no packaged GTF"):
            resolve_gtf_for_contigs({"chr1", "someOtherVirus"})

    def test_error_names_the_contigs_and_the_candidates(self):
        with pytest.raises(ValueError) as exc:
            resolve_gtf_for_contigs({"NOT_A_CONTIG"})
        msg = str(exc.value)
        assert "NOT_A_CONTIG" in msg
        assert "gtf" in msg.lower()
