"""The splice catalog is absolute coordinates. It must match the BAM's build.

WHY
---
`ebv_nc007605_splice_catalog.yaml` is a bare list of junctions given as plain
integers -- LMP2A_intron1 is `donor: 166459, acceptor: 57, origin_wrapping:
true`. There is no contig field and no build field, so nothing in the file
says which genome those numbers index.

NC_007605.1 is 171,823 bp; V01555.2 is 172,281 bp. The coordinates do not
transfer between them, and `BUILDS['rescue']['catalog']` is `None` -- no rescue
catalog exists. So a star_RESCUE BAM reaching `call_splice_certain` matched
V01555.2 junctions against NC_007605 numbers and reported whatever agreed by
coincidence.

This is reachable in production, not hypothetical: `library_prep: twist` routes
to `capture_mode: hyb`, and hybrid-capture libraries have been realigned against
star_RESCUE.

`_capture_splice` has no contig awareness whatsoever -- `iter_read_junctions`
takes junctions from every contig in the BAM and compares them to one flat
coordinate space, so junctions on EBV_DEL and V01555_TRJUNC are scored against
LMP2A's coordinates too.

The tier this feeds is the SPLICE-CERTAIN tier: its whole claim is that a
catalog match is proof. A coincidental match on the wrong genome is a false
positive wearing the highest-confidence label the caller has.

Refusing is the correct behaviour, matching `resolve_reference_set` and
`barcode_overlap`, which both raise on substrate mismatch rather than
returning a plausible number.
"""

from __future__ import annotations

import pytest

pysam = pytest.importorskip("pysam")


def _bam(tmp_path, contigs, name="x.bam"):
    """Minimal indexed BAM whose header declares `contigs`."""
    path = tmp_path / name
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": c, "LN": ln} for c, ln in contigs]}
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass
    pysam.index(str(path))
    return path


RESCUE = [("V01555.2", 172281), ("EBV_DEL", 11831), ("V01555_TRJUNC", 7881)]
NC = [("NC_007605.1", 171823)]


class TestCatalogBuildGuard:
    def test_rescue_bam_against_nc007605_catalog_is_refused(self, tmp_path):
        from rebveal._capture_splice import call_splice_certain

        bam = _bam(tmp_path, RESCUE)
        with pytest.raises(ValueError, match="(?i)build|catalog|contig"):
            call_splice_certain(str(bam))

    def test_matching_build_is_allowed(self, tmp_path):
        """An NC_007605 BAM and the NC_007605 catalog agree; no refusal."""
        from rebveal._capture_splice import call_splice_certain

        bam = _bam(tmp_path, NC)
        assert call_splice_certain(str(bam)) == {}   # empty BAM, no matches

    def test_the_error_names_both_sides(self, tmp_path):
        """A mismatch message that does not say WHICH builds disagree sends the
        reader back to the code to find out."""
        from rebveal._capture_splice import call_splice_certain

        bam = _bam(tmp_path, RESCUE)
        with pytest.raises(ValueError) as exc:
            call_splice_certain(str(bam))
        msg = str(exc.value)
        assert "rescue" in msg.lower()
        assert "nc007605" in msg.lower().replace("_", "")

    def test_explicit_opt_out_is_available(self, tmp_path):
        """Some analyses legitimately want the catalog applied anyway. That has
        to be a decision someone typed, not a default."""
        from rebveal._capture_splice import call_splice_certain

        bam = _bam(tmp_path, RESCUE)
        assert call_splice_certain(str(bam), require_matching_build=False) == {}
