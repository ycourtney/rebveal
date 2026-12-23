"""`build-pickle` must take its GTF from the BAM, not from a module default.

THE MEASUREMENT THAT FOUND THIS
-------------------------------
Re-calling a hybrid-capture library (a star_RESCUE BAM) through the standalone CLI:

    Loaded 178 exon intervals            <- ebv_nc007605.gtf has 178 exons
    primary=34,637,662  gene_assigned=3,209,357
    t=0.1: 83 barcodes / 532 UMI

3.2 million gene-assigned reads collapsing to 532 UMIs across 83 barcodes, and
only "4 EBV genes discovered" on a full library where a 4M-pair SUBSET of the
same library found 25. The rescue GTF has 145 exons; 178 is NC_007605.

`_run._build` was wired to `resolve_reference_set` in 1.9.0, but the standalone
`build-pickle` CLI kept `DEFAULT_GTF = reference/ebv_nc007605.gtf`. Anyone
counting a rescue BAM outside `rebveal run` -- which is exactly what a cohort
re-call does -- silently got NC_007605 exon coordinates.

This is the seventh site of the same defect. The rule stands: nothing may pick
a reference by module-level default.
"""

from __future__ import annotations

import pytest

pysam = pytest.importorskip("pysam")


def _bam(tmp_path, contigs):
    p = tmp_path / "x.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"},
           "SQ": [{"SN": c, "LN": ln} for c, ln in contigs]}
    with pysam.AlignmentFile(str(p), "wb", header=hdr):
        pass
    pysam.index(str(p))
    return p


RESCUE = [("V01555.2", 172281), ("EBV_DEL", 11831), ("V01555_TRJUNC", 7881)]
NC = [("NC_007605.1", 171823)]


class TestGtfFollowsTheBam:
    def test_rescue_bam_resolves_the_rescue_gtf(self, tmp_path):
        from rebveal._build_pickle import resolve_gtf_for_bam
        got = resolve_gtf_for_bam(_bam(tmp_path, RESCUE))
        assert "rescue" in str(got), f"rescue BAM resolved to {got}"

    def test_nc_bam_resolves_the_nc_gtf(self, tmp_path):
        from rebveal._build_pickle import resolve_gtf_for_bam
        got = resolve_gtf_for_bam(_bam(tmp_path, NC))
        assert "nc007605" in str(got), f"NC BAM resolved to {got}"

    def test_explicit_gtf_wins(self, tmp_path):
        """A user-supplied --gtf must never be silently overridden."""
        from rebveal._build_pickle import resolve_gtf_for_bam
        mine = tmp_path / "mine.gtf"
        mine.write_text("# custom\n")
        assert resolve_gtf_for_bam(_bam(tmp_path, RESCUE), explicit=mine) == mine

    def test_unresolvable_bam_falls_back_without_raising(self, tmp_path):
        """Counting is the core path; an odd contig set should degrade to the
        packaged default, not abort."""
        from rebveal._build_pickle import resolve_gtf_for_bam
        got = resolve_gtf_for_bam(_bam(tmp_path, [("chrUnknown", 1000)]))
        assert got is not None

    def test_the_two_gtfs_really_differ(self):
        """Guards the tests above: if they had the same exons, picking the
        wrong one would be harmless and none of this would matter."""
        from rebveal._build_pickle import DEFAULT_GTF, RESCUE_GTF

        def n_exons(p):
            return sum(1 for l in open(p)
                       if not l.startswith("#") and len(l.split("\t")) > 2
                       and l.split("\t")[2] == "exon")

        assert n_exons(DEFAULT_GTF) != n_exons(RESCUE_GTF)


class TestCliActuallyUsesTheResolver:
    """Adding a resolver and not calling it is the mistake that produced six
    prior instances of this bug. Assert the CONSUMER."""

    def test_argparse_no_longer_predecides_the_gtf(self):
        """A non-None argparse default means 'not specified' becomes
        NC_007605 before anything has seen the BAM."""
        import inspect

        from rebveal import _build_pickle

        src = inspect.getsource(_build_pickle)
        assert "default=DEFAULT_GTF," not in src, (
            "argparse still defaults --gtf to NC_007605, so the resolver "
            "never sees an unspecified GTF")

    def test_main_resolves_from_the_sample_bam(self):
        import inspect

        from rebveal import _build_pickle

        src = inspect.getsource(_build_pickle)
        assert "resolve_gtf_for_bam(samples[0][1]" in src, (
            "main() does not resolve the GTF from the BAM it is about to count")
