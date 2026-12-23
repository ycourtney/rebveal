"""The splice scanner must know which contig a read is on.

WHY THIS FILE EXISTS
--------------------
`splice_scanner.csv` feeds the caller: `_call_internal.py` reads it, and when it
is present `HAS_SPLICE_SCANNER` turns on the splice-certain tier and the EBNA1
splice corroboration. So a wrong row here is a wrong EBV+ call, not a wrong
diagnostic.

Three defects, all the same shape -- the scanner assumed one contig, NC_007605:

1. `load_gtf` parsed fields[3..8] and **dropped fields[0], the contig**. Every
   gene from every contig landed in one flat coordinate space, so a read at
   V01555.2:5,000 collected gene names from whatever happened to span 5,000 on
   any contig in the file.
2. `load_reference(fasta, contig)` returned ONE sequence string, and
   `extract_splice_junctions` sliced it for the donor/acceptor dinucleotides.
   On a multi-contig BAM every read was motif-checked against the same
   sequence, so `is_canonical` was decided from the wrong genome.
3. Both defaulted to NC_007605 with no reference to what the reads were aligned
   to -- the same defect `_reference_set.py` was written to end.

V01555.2 and NC_007605 are different assemblies. This is the documented
"gene names shifted ~114 kb rightward" failure wearing different clothes: the
coordinates resolve, they are simply not the coordinates of this genome.

Backward compatibility is a requirement, not a nicety: the single-contig call
(`load_gtf(path)`, a plain `str` ref_seq) is what 34 existing tests and the
NC_007605 path use, and it must stay byte-identical.
"""

from __future__ import annotations

import pytest

from rebveal._splice_scan import (find_overlapping_genes_range, load_gtf)


def _gtf(tmp_path, rows):
    """rows: (contig, start, end, gene_name)"""
    p = tmp_path / "t.gtf"
    p.write_text("".join(
        f'{c}\tsrc\texon\t{s}\t{e}\t.\t+\t.\tgene_name "{g}";\n'
        for c, s, e, g in rows))
    return p


class TestGtfKeepsTheContig:
    def test_genes_from_a_different_contig_do_not_leak_in(self, tmp_path):
        """The bug: same coordinates on two contigs collided into one space."""
        p = _gtf(tmp_path, [
            ("V01555.2", 1000, 2000, "EBNA1"),
            ("EBV_DEL", 1000, 2000, "SOMETHING_ELSE"),
        ])
        genes = load_gtf(p)
        hits = find_overlapping_genes_range(1500, 1600, genes,
                                            contig="V01555.2")
        assert "EBNA1" in hits
        assert "SOMETHING_ELSE" not in hits, (
            "a gene on EBV_DEL was reported for a read on V01555.2; the "
            "contig is being dropped")

    def test_contigless_query_preserves_v1_behaviour(self, tmp_path):
        """Existing callers pass no contig and must keep matching everything."""
        p = _gtf(tmp_path, [
            ("V01555.2", 1000, 2000, "EBNA1"),
            ("EBV_DEL", 1000, 2000, "SOMETHING_ELSE"),
        ])
        genes = load_gtf(p)
        hits = find_overlapping_genes_range(1500, 1600, genes)
        assert "EBNA1" in hits and "SOMETHING_ELSE" in hits

    def test_unknown_contig_returns_nothing_rather_than_everything(self, tmp_path):
        p = _gtf(tmp_path, [("V01555.2", 1000, 2000, "EBNA1")])
        genes = load_gtf(p)
        assert find_overlapping_genes_range(1500, 1600, genes,
                                            contig="chrNotHere") == []


# A junction must clear MIN_M_BP=20 flanking and MIN_N_GAP=500 gap to qualify.
_M, _N = 25, 600


class _Read:
    """25M 600N 25M on a named contig."""

    cigartuples = [(0, _M), (3, _N), (0, _M)]
    reference_start = 0
    is_reverse = False

    def __init__(self, contig):
        self.reference_name = contig


def _seq(donor: str, acceptor: str) -> str:
    """Sequence carrying `donor`/`acceptor` at the junction's own offsets.

    `extract_splice_junctions` slices `ref_seq[intron_start:intron_start+2]`
    and `ref_seq[intron_end-2:intron_end]`. Despite a docstring that says
    1-based, the code sets intron_start = ref_pos (0-based) and
    intron_end = ref_pos + length (0-based, exclusive) -- so for 25M 600N 25M
    the offsets are 25 and 625, not 26 and 625.
    """
    s = ["A"] * (_M + _N + _M)
    start, end = _M, _M + _N
    s[start:start + 2] = list(donor)
    s[end - 2:end] = list(acceptor)
    return "".join(s)


class TestMotifsComeFromTheReadsOwnContig:
    """`is_canonical` decides whether a junction counts. Deciding it from the
    wrong contig's sequence is a wrong answer that looks like a right one."""

    def test_junction_motif_uses_the_matching_contig(self):
        from rebveal._splice_scan import extract_splice_junctions

        # GT..AG on V01555.2, garbage at the same offsets on the other contig.
        # If the scanner reads the wrong one it calls non-canonical.
        seqs = {"V01555.2": _seq("GT", "AG"),
                "EBV_DEL": _seq("CC", "CC")}

        js = extract_splice_junctions(_Read("V01555.2"), seqs)
        assert js, "no junction extracted"
        assert js[0]["is_canonical"], (
            f"motif read as {js[0]['donor']}..{js[0]['acceptor']}; the "
            "scanner used the wrong contig's sequence")

    def test_the_decoy_contig_really_would_read_as_non_canonical(self):
        """Guards the test above: if both contigs looked canonical it would
        pass without proving anything."""
        from rebveal._splice_scan import extract_splice_junctions

        js = extract_splice_junctions(_Read("EBV_DEL"),
                                      {"EBV_DEL": _seq("CC", "CC")})
        assert js and not js[0]["is_canonical"]

    def test_plain_string_ref_seq_still_works(self):
        """v1 single-contig callers pass a str; that must not break."""
        from rebveal._splice_scan import extract_splice_junctions

        js = extract_splice_junctions(_Read("NC_007605.1"), _seq("GT", "AG"))
        assert js and js[0]["is_canonical"]


class TestRunSpliceScanTakesAReferenceSet:
    def test_signature_accepts_a_resolved_set(self):
        import inspect

        from rebveal._splice_scan import run_splice_scan

        assert "ref_set" in inspect.signature(run_splice_scan).parameters, (
            "run_splice_scan cannot be told which genome it is scanning, so it "
            "falls back to the NC_007605 module defaults")

    def test_run_passes_the_resolved_set_through(self):
        import inspect

        from rebveal import _run

        src = inspect.getsource(_run._splice_scan)
        assert "ref_set" in src, (
            "_run._splice_scan calls run_splice_scan without the resolved "
            "reference set")
