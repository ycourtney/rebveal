"""Splice motif gives transcript strand where read orientation cannot.

WHY
---
Strandedness is a property of the library as built, and two of the four samples
probed here fail it, at 43.7% and 74.0% (the other two clear it at
99.9% and 99.6%). In an effectively-unstranded library, read orientation says
nothing, so `count_bam` correctly refuses the strand filter -- and then BART
(`+`) and BALF5/BALF4/BALF3 (`-`) cannot be told apart, because they occupy the
same coordinates on opposite strands.

The splice motif does not depend on the library at all. An intron read on the
sense strand of the transcript begins `GT` and ends `AG`; the same intron read
from the opposite strand appears as `CT`..`AC`. So a SPLICED read carries its
own transcript strand in the genome sequence, whatever the chemistry did.

That matters here specifically because BART is heavily spliced: 60% of LCL2's
EBV alignments carry an N-gap, and one primary library has over a million spliced reads in the
locus. Read orientation is also unreliable on these BAMs: the same GT/AG
junction reads 21% reverse in LCL1 and 99% in that primary library, so the
junction scan used
the motif instead.

Unspliced reads gain nothing from this and must stay unresolved rather than be
guessed at.
"""

from __future__ import annotations

import pytest

from rebveal._build_pickle import splice_strand_from_blocks

# A toy contig with one GT..AG intron from index 10 to 20 (0-based, half-open).
#            0123456789          20
#            |---exon--|--intron--|---exon---|
GENOME = "AAAAAAAAAA" "GT" "CCCCCC" "AG" "TTTTTTTTTT"
#          0        9   10 11 12-17  18 19  20...


def test_gt_ag_intron_is_a_plus_strand_transcript():
    # blocks are (start, end) half-open 0-based, so the intron is 10..20
    strand, n = splice_strand_from_blocks([(0, 10), (20, 30)], GENOME)
    assert strand == "+", f"GT..AG should read as +, got {strand}"
    assert n == 1


def test_ct_ac_intron_is_a_minus_strand_transcript():
    genome = "AAAAAAAAAA" "CT" "CCCCCC" "AC" "TTTTTTTTTT"
    strand, n = splice_strand_from_blocks([(0, 10), (20, 30)], genome)
    assert strand == "-", f"CT..AC should read as -, got {strand}"
    assert n == 1


def test_unspliced_read_yields_no_strand():
    """One contiguous block has no intron, so there is nothing to read."""
    strand, n = splice_strand_from_blocks([(0, 30)], GENOME)
    assert strand is None
    assert n == 0


def test_non_canonical_motif_yields_no_strand():
    """Refuse to guess rather than assign on a motif that means nothing."""
    genome = "AAAAAAAAAA" "TT" "CCCCCC" "TT" "TTTTTTTTTT"
    strand, n = splice_strand_from_blocks([(0, 10), (20, 30)], genome)
    assert strand is None
    assert n == 0


def test_conflicting_introns_yield_no_strand():
    """A read whose introns disagree is not evidence for either strand."""
    # GT..AG then CT..AC in the same read
    genome = ("AAAAAAAAAA" "GT" "CCCCCC" "AG" "TTTTTTTTTT"
              "CT" "CCCCCC" "AC" "GGGGGGGGGG")
    strand, _n = splice_strand_from_blocks(
        [(0, 10), (20, 30), (40, 50)], genome
    )
    assert strand is None, "disagreeing introns must not resolve to a strand"


def test_agreeing_introns_resolve():
    genome = ("AAAAAAAAAA" "GT" "CCCCCC" "AG" "TTTTTTTTTT"
              "GT" "CCCCCC" "AG" "GGGGGGGGGG")
    strand, n = splice_strand_from_blocks([(0, 10), (20, 30), (40, 50)], genome)
    assert strand == "+"
    assert n == 2


def test_out_of_range_blocks_are_safe():
    """A block past the end of the contig must not raise or silently wrap."""
    strand, _n = splice_strand_from_blocks([(0, 10), (900, 950)], GENOME)
    assert strand is None
