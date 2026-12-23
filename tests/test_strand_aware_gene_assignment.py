"""Gene assignment must be strand-aware and pick the most specific feature.

WHY THIS FILE EXISTS
--------------------
`count_bam` is a second, independent gene-assignment implementation that the
STARsolo path never touches. `--soloStrand Reverse` protects STARsolo; it does
nothing here. Measured on the shipped GTF with the shipped functions, before the
fix:

    RPMS1 body  155,341-155,442  ->  ['BALF5', 'RPMS1']
    A73 exon 1  156,661-156,722  ->  ['A73', 'BALF4']
    A73 exon 4  159,791-159,862  ->  ['A73', 'BALF3', 'BARF0']

Every BART molecule also credited a lytic gene. BALF5 is in `_EARLY_LYTIC` and
BALF4 in `_LATE_LYTIC`, so a latency-0/I reservoir cell acquired a lytic
signature it does not have. That inverts the biological conclusion, and adding
`BART_GENES` to `_DEF_LATENCY` made every BART+ cell carry the shadow.

The BART ORFs are `+` and sit nested inside BALF5/BALF4/BALF3 on `-`. Strand is
the only thing that separates them, and it was being parsed away: GTF column 7
never reached the interval tuple.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from rebveal._build_pickle import (
    assign_genes_cigar_aware,
    load_gtf_intervals,
)

GTF = Path(__file__).resolve().parents[1] / "src" / "rebveal" / "reference" / "ebv_nc007605.gtf"
CONTIG = "NC_007605.1"

# Real NC_007605 exons. BART is '+', nested inside lytic ORFs on '-':
#   BALF5 153,241-156,288 (-)   BALF4 156,291-158,864 (-)
#   BALF3 158,851-160,908 (-)
# The locus is annotated as ONE gene, `BART` (RPMS1/A73/BARF0 are three ORFs on
# a single spliced transcript, and their blocks overlap -- see
# test_bart_annotation.py). Each block below is BART exonic sequence nested
# antisense inside a lytic ORF.
BART_BLOCKS = {
    "exon_V": ((155_300, 155_400), "BART", "BALF5"),
    "exon_V_3p": ((156_660, 156_730), "BART", "BALF4"),
    "exon_VII": ((159_790, 159_860), "BART", "BALF3"),
}


@pytest.fixture(scope="module")
def intervals():
    return load_gtf_intervals(GTF)


def test_gtf_intervals_carry_strand(intervals):
    """GTF column 7 must survive parsing. It was being discarded entirely."""
    assert intervals, "no intervals parsed"
    strands = {iv[4] for iv in intervals}
    assert strands <= {"+", "-"}, f"unexpected strand values: {strands}"
    assert strands == {"+", "-"}, "GTF has both strands; parser kept only one"


@pytest.mark.parametrize("label", sorted(BART_BLOCKS))
def test_bart_block_never_credits_its_antisense_lytic_gene(intervals, label):
    """The whole point. A '+' BART read must not become a '-' lytic count."""
    (start, end), bart_gene, lytic_gene = BART_BLOCKS[label]
    genes = assign_genes_cigar_aware(
        [(start, end)], intervals, read_contig=CONTIG, transcript_strand="+"
    )
    assert lytic_gene not in genes, (
        f"{label}: strand-blind assignment credited {lytic_gene} to a + strand read"
    )
    assert bart_gene in genes, f"{label}: lost the real gene {bart_gene}"


@pytest.mark.parametrize("label", sorted(BART_BLOCKS))
def test_minus_strand_read_gets_the_lytic_gene_not_the_bart_gene(intervals, label):
    """The mirror image, so the test cannot pass by always answering 'BART'."""
    (start, end), bart_gene, lytic_gene = BART_BLOCKS[label]
    genes = assign_genes_cigar_aware(
        [(start, end)], intervals, read_contig=CONTIG, transcript_strand="-"
    )
    assert lytic_gene in genes, f"{label}: lost the real gene {lytic_gene}"
    assert bart_gene not in genes, f"{label}: credited + gene {bart_gene} to a - read"


def test_most_specific_feature_wins_among_same_strand_overlaps(intervals):
    """BLLF2 (447 bp) sits strictly inside BLLF1 (2,724 bp), same strand.

    Crediting both turns one read into two independent pieces of evidence,
    which every '>= N distinct genes' rule downstream then double-counts. That
    is exactly the bug the BART merge fixed: 7.7% of one library's BART-region
    molecules were credited to two gene names at once.

    This is the only strictly-nested same-strand exon pair in the packaged
    NC_007605 annotation, so it is the whole available fixture.
    """
    genes = assign_genes_cigar_aware(
        [(77_400, 77_500)], intervals, read_contig=CONTIG, transcript_strand="-"
    )
    assert genes == ["BLLF2"], f"expected the shortest containing feature, got {genes}"


def test_legacy_four_tuple_intervals_still_work():
    """Hand-built 4-tuples (no strand) must keep behaving as before.

    Several existing test modules construct intervals inline. Changing the
    contract under them would trade one silent breakage for another.
    """
    legacy = [(100, 200, "EBNA1", CONTIG)]
    assert assign_genes_cigar_aware([(120, 180)], legacy, read_contig=CONTIG) == ["EBNA1"]


def test_strand_filter_is_opt_in(intervals):
    """With no transcript_strand, behaviour is unchanged.

    This is what keeps `Unstranded` libraries working: they genuinely cannot
    resolve strand, and must match either.
    """
    genes = assign_genes_cigar_aware(
        [(155_300, 155_400)], intervals, read_contig=CONTIG
    )
    assert "BART" in genes and "BALF5" in genes, (
        "unstranded assignment should still see both, got " f"{genes}"
    )


def test_gene_span_assignment_would_be_catastrophic_for_lmp2a(intervals):
    """Guard against min/max-span assignment ever coming back.

    LMP2A's exons wrap the terminal repeat, so its span is 111x its exonic
    length. A span-based or first-match rule hands it most of the genome. This
    error has been made three times in this project's history.
    """
    lmp2a = [iv for iv in intervals if iv[2] == "LMP2A"]
    assert lmp2a, "LMP2A missing from GTF"
    exonic = sum(end - start for start, end, *_ in lmp2a)
    span = max(iv[1] for iv in lmp2a) - min(iv[0] for iv in lmp2a)
    assert span / exonic > 100, "fixture no longer demonstrates the hazard"

    # A read in the middle of the span but outside every exon belongs to
    # whatever is really there, never to LMP2A.
    midpoint = min(iv[0] for iv in lmp2a) + span // 2
    genes = assign_genes_cigar_aware(
        [(midpoint, midpoint + 50)], intervals, read_contig=CONTIG
    )
    assert "LMP2A" not in genes, (
        "a read 80 kb from any LMP2A exon was assigned to LMP2A -- "
        "assignment is using gene span, not exons"
    )
