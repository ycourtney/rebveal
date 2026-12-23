"""One reference set, resolved from the data, shared by every consumer.

WHY THIS EXISTS
---------------
Yesterday a bug was fixed where the reference FASTA was chosen by FILENAME
rather than by the BAM's contigs; `_run.py` still carries the comment:
"NC_007605.fna gave 0 motif-strand reads, V01555.2.fna gave 46,195."

Today the identical defect turned up in the GTF, one file away. A sweep then
found it in three more places. Every packaged reference defaulted to NC_007605
with no reference to what the reads were actually aligned to:

    _build_pickle.DEFAULT_GTF              -> ebv_nc007605.gtf
    _splice_scan._PACKAGED_GTF             -> ebv_nc007605.gtf
    _splice_scan._PACKAGED_FASTA           -> NC_007605.fna
    _lowcomplexity_mask.DEFAULT_LOWCOMP..  -> ebv_nc007605_lowcomplexity.bed
    _capture_splice.DEFAULT_CATALOG_PATH   -> ebv_nc007605_splice_catalog.yaml

On a star_RESCUE BAM (V01555.2 + EBV_DEL + V01555_TRJUNC) the only shared contig
is EBV_DEL, so the annotation, the splice coordinates, the masked regions and the
junction catalog were all from a different genome build -- silently. The measured
symptom: "4 EBV genes discovered", precision filter standing down on "only 1
late/structural lytic genes (need 5)".

Fixing four more call sites would just be waiting for the fifth. A reference SET
is resolved once from the BAM's contigs and handed round intact, so the pieces
cannot disagree with each other or with the data.
"""

from __future__ import annotations

import pytest

from rebveal._reference_set import ReferenceSet, resolve_reference_set

RESCUE = {"V01555.2", "EBV_DEL", "V01555_TRJUNC"}
NC = {"NC_007605.1", "EBV_DEL"}


class TestResolution:
    def test_rescue_contigs_select_the_rescue_build(self):
        rs = resolve_reference_set(RESCUE)
        assert rs.build == "rescue"
        assert "rescue" in str(rs.gtf)

    def test_nc007605_contigs_select_the_nc007605_build(self):
        rs = resolve_reference_set(NC)
        assert rs.build == "nc007605"
        assert "nc007605" in str(rs.gtf)

    def test_unknown_contigs_raise_rather_than_defaulting(self):
        with pytest.raises(ValueError, match="no packaged reference"):
            resolve_reference_set({"chr1", "someVirus"})


class TestInternalConsistency:
    """The whole point: the pieces must come from ONE build."""

    def test_every_component_is_from_the_same_build(self):
        for contigs in (RESCUE, NC):
            rs = resolve_reference_set(contigs)
            paths = [str(rs.gtf)] + [str(p) for p in (rs.fasta, rs.catalog,
                                                      rs.lowcomplexity_bed)
                                     if p is not None]
            token = "rescue" if rs.build == "rescue" else "nc007605"
            off = [p for p in paths if token not in p.lower()
                   and "V01555" not in p and "NC_007605" not in p]
            assert not off, f"{rs.build} set mixes builds: {off}"

    def test_the_gtf_actually_annotates_the_requested_contigs(self):
        from rebveal._build_pickle import gtf_contigs
        rs = resolve_reference_set(RESCUE)
        assert gtf_contigs(rs.gtf) & RESCUE == RESCUE

    def test_a_mismatched_set_cannot_be_constructed_silently(self):
        """Hand-building a set that mixes builds must fail loudly."""
        rs = resolve_reference_set(RESCUE)
        with pytest.raises(ValueError, match="internally inconsistent"):
            ReferenceSet(build="rescue", gtf=rs.gtf, fasta=None,
                         catalog=None, lowcomplexity_bed=None,
                         contigs=frozenset({"NC_007605.1"}))


class TestProvenance:
    def test_set_reports_what_it_chose_and_why(self):
        """A run must be able to record which build it used."""
        rs = resolve_reference_set(RESCUE)
        assert rs.provenance
        assert "rescue" in rs.provenance.lower()
        assert any(c in rs.provenance for c in RESCUE)

    def test_explicit_paths_are_honoured_over_resolution(self):
        rs = resolve_reference_set(RESCUE)
        forced = resolve_reference_set(NC, explicit_gtf=rs.gtf)
        assert forced.gtf == rs.gtf
