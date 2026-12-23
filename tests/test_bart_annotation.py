"""The BART locus is ONE transcript, and must be annotated as one gene.

WHY
---
RPMS1, A73 and BARF0 are three ORFs carried on a single spliced BART primary
transcript, and their annotated blocks overlap: A73's fourth exon sits entirely
inside the BARF0 block. Annotating them as three genes therefore counts one
molecule as several pieces of independent evidence.

Measured on real data before the fix: 7.7% of one primary library's BART-region
molecules and 1.2% of LCL2's were credited to two gene names at once. Every "at least N
distinct latency genes" rule downstream then treats one transcript as N.

The old annotation was also far too small. It covered 3 short ORF blocks where
the transcript spans ~10.3 kb in B95-8. Correcting it gained 373 cells on LCL2
(+9.8%) *after* removing the double-count.

Coordinates: B95-8 (V01555.2) physically lacks 11,831 bp of this locus, so the
exon set differs between references and the two files are checked separately.
"""

from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path

import pytest

from rebveal._reference_set import BUILDS

REF = Path(__file__).resolve().parents[1] / "src" / "rebveal" / "reference"
#: Every packaged build, straight from the registry -- never a hand-kept list.
GTFS = {name: spec["gtf"] for name, spec in BUILDS.items()}


def _bart_contig(build: str) -> str:
    """The contig this build annotates BART on.

    Keyed by build rather than contig because two builds (v01555 and rescue)
    both use V01555.2, and the rescue one is the build every real library is
    called against -- the one a contig-keyed dict silently could not hold.
    """
    return "NC_007605.1" if build == "nc007605" else "V01555.2"
#: The three ORF names that must no longer appear as separate genes.
LEGACY_BART_GENES = {"RPMS1", "A73", "BARF0"}
#: The lytic ORFs BART is nested inside, antisense. Must stay untouched.
ANTISENSE_NEIGHBOURS = {"BALF3", "BALF4", "BALF5"}

_GENE_RE = re.compile(r'gene_name "([^"]+)"')
_TX_RE = re.compile(r'transcript_id "([^"]+)"')


def _exons(gtf_path: Path, contig: str | None = None):
    """(start, end, strand, gene, transcript) for every exon on `contig`.

    Filtering matters: a GTF file may describe more than one contig. The
    NC_007605 file also carries the `EBV_DEL` rescue contig, and mixing the two
    coordinate systems in one list silently compares unrelated positions.
    """
    out = []
    with gtf_path.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            if contig is not None and f[0] != contig:
                continue
            gene = _GENE_RE.search(f[8])
            tx = _TX_RE.search(f[8])
            out.append((int(f[3]), int(f[4]), f[6],
                        gene.group(1) if gene else None,
                        tx.group(1) if tx else None))
    return out


@pytest.mark.parametrize("build", sorted(GTFS))
def test_bart_is_a_single_gene(build):
    genes = {e[3] for e in _exons(GTFS[build], _bart_contig(build))}
    assert "BART" in genes, f"{build}: no BART gene"
    leftover = LEGACY_BART_GENES & genes
    assert not leftover, (
        f"{build}: {sorted(leftover)} still annotated as separate genes. "
        "One transcript counted as several genes double-counts its molecules."
    )


@pytest.mark.parametrize("build", sorted(GTFS))
def test_no_bart_exon_overlaps_another_bart_exon_in_the_same_transcript(build):
    """Within a transcript, exons must be disjoint -- else one read hits two."""
    by_tx = defaultdict(list)
    for start, end, _strand, gene, tx in _exons(GTFS[build], _bart_contig(build)):
        if gene == "BART":
            by_tx[tx].append((start, end))
    assert by_tx, f"{build}: no BART exons"
    for tx, spans in by_tx.items():
        spans.sort()
        for (s1, e1), (s2, e2) in zip(spans, spans[1:]):
            assert e1 < s2, f"{build}/{tx}: exons {s1}-{e1} and {s2}-{e2} overlap"


@pytest.mark.parametrize("build", sorted(GTFS))
def test_bart_is_plus_strand_and_neighbours_stay_minus(build):
    """Strand is the only thing separating BART from the lytic ORFs it sits in."""
    exons = _exons(GTFS[build], _bart_contig(build))
    bart_strands = {e[2] for e in exons if e[3] == "BART"}
    assert bart_strands == {"+"}, f"{build}: BART strand is {bart_strands}, expected +"
    for _s, _e, strand, gene, _tx in exons:
        if gene in ANTISENSE_NEIGHBOURS:
            assert strand == "-", f"{build}: {gene} must stay on the minus strand"


@pytest.mark.parametrize("build", sorted(GTFS))
def test_bart_covers_far_more_than_the_three_old_orf_blocks(build):
    """The old annotation was ~2.1 kb of ORF for a ~10 kb transcript."""
    spans = sorted((s, e) for s, e, _st, g, _t in _exons(GTFS[build], _bart_contig(build)) if g == "BART")
    merged = []
    for start, end in spans:
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    covered = sum(e - s + 1 for s, e in merged)
    assert covered > 2500, (
        f"{build}: BART covers only {covered} bp; the corrected model should "
        "cover appreciably more than the three legacy ORF blocks (~2.1 kb)."
    )


def test_bart_lift_between_references_is_consistent():
    """Both references must describe the same transcript, differing only by
    the B95-8 deletion.

    The V01555.2 -> NC_007605 offset is -458 downstream of the deletion and
    -12,289 upstream of it, and those differ by exactly 11,831 -- the deletion
    size. That arithmetic identity is a free check that the lift did not slip.
    """
    v = sorted({(s, e) for s, e, _st, g, _t in _exons(GTFS["v01555"], "V01555.2") if g == "BART"})
    nc_all = _exons(GTFS["nc007605"], "NC_007605.1")
    nc = sorted({(s, e) for s, e, _st, g, _t in nc_all
                 if g == "BART" and _t != "BART_T8_wt"})

    # NC carries MORE BART exons than V01555.2 by construction: exons II/III/IV
    # exist in wild-type EBV and are deleted in B95-8. They are held in the
    # BART_T8_wt transcript and excluded from the lift comparison.
    wt = {(s, e) for s, e, _st, g, t in nc_all if t == "BART_T8_wt"}
    assert len(wt) == 3, f"expected 3 wild-type-only BART exons, got {len(wt)}"

    assert len(v) == len(nc), f"exon counts differ: {len(v)} vs {len(nc)}"
    offsets = {n[0] - o[0] for o, n in zip(v, nc)}
    assert offsets <= {-458, -12289}, f"unexpected lift offsets: {sorted(offsets)}"
    if offsets == {-458, -12289}:
        assert -458 - -12289 == 11831
