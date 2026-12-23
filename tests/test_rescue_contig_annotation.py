"""The star_RESCUE contigs must carry annotation, or their reads are discarded.

WHY
---
`DEFAULT_EBV_CONTIGS` admits four contigs: NC_007605.1, V01555.2, EBV_DEL and
V01555_TRJUNC. Reads on all four pass the contig guard and reach gene
assignment. But the packaged GTFs annotated only V01555.2 and NC_007605.1, so
every read on the two rescue contigs returned no gene and was dropped as
`n_dropped_no_gene`.

That is not a rounding error. In one library, `EBV_DEL` carries 8,791,548 uniquely
mapping reads -- more than V01555.2's 7,608,050 -- and 50.0% of the sample's
total EBV reads. All of it was being thrown away at the gene-assignment step.

`EBV_DEL` is the 11,831 bp B95-8 deletion: the sequence wild-type EBV has and
B95-8 lacks. Verified by unique sequence match, it is exactly
NC_007605 139,724-151,554, and it is genuinely absent from V01555.2.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

REF = Path(__file__).resolve().parents[1] / "src" / "rebveal" / "reference"
GTFS = [REF / "ebv_nc007605.gtf", REF / "ebv_v01555.2.gtf"]
_GENE_RE = re.compile(r'gene_name "([^"]+)"')

#: EBV_DEL[1] == NC_007605[139,724], confirmed by unique 200 bp anchors at both
#: ends. So NC coordinate = EBV_DEL coordinate + 139,723.
EBV_DEL_OFFSET = 139_723
EBV_DEL_LEN = 11_831


def _features(gtf: Path):
    out = []
    with gtf.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            m = _GENE_RE.search(f[8])
            out.append((f[0], int(f[3]), int(f[4]), f[6], m.group(1) if m else None))
    return out


def _all_features():
    out = []
    for gtf in GTFS:
        out.extend(_features(gtf))
    return out


def test_ebv_del_is_annotated():
    """Otherwise 50% of a positive sample's EBV reads are silently discarded."""
    contigs = {c for c, *_ in _all_features()}
    assert "EBV_DEL" in contigs, (
        "EBV_DEL is in DEFAULT_EBV_CONTIGS but has no GTF features, so every "
        "read on it is dropped as n_dropped_no_gene."
    )


def test_ebv_del_features_are_inside_the_contig():
    """A feature past 11,831 bp would be a lift that slipped."""
    feats = [f for f in _all_features() if f[0] == "EBV_DEL"]
    assert feats, "no EBV_DEL features"
    for _c, start, end, _st, gene in feats:
        assert 1 <= start <= end <= EBV_DEL_LEN, (
            f"{gene} {start}-{end} falls outside EBV_DEL (1-{EBV_DEL_LEN})"
        )


def test_ebv_del_features_carry_strand_and_gene_names():
    for _c, _s, _e, strand, gene in [f for f in _all_features() if f[0] == "EBV_DEL"]:
        assert strand in ("+", "-"), f"{gene}: bad strand {strand!r}"
        assert gene, "EBV_DEL feature with no gene_name"


def test_ebv_del_genes_do_not_collide_with_the_main_contigs():
    """A gene named on two contigs merges their counts under one key.

    That is correct for a gene genuinely spanning the deletion boundary and
    wrong for an unrelated gene that happens to share a name, so the overlap is
    pinned here rather than left implicit.
    """
    feats = _all_features()
    del_genes = {g for c, _s, _e, _st, g in feats if c == "EBV_DEL"}
    main_genes = {g for c, _s, _e, _st, g in feats if c in ("NC_007605.1", "V01555.2")}
    shared = del_genes & main_genes
    # LF1/LF2/LF3 straddle the deletion boundary in NC_007605, so sharing a name
    # is expected and desirable -- one gene, one count.
    # BART is expected: its exons II/III/IV live in the deleted region, which is
    # present on NC_007605.1 and on EBV_DEL. Counts merge under one gene name,
    # and UMI dedup is keyed on (barcode, gene, umi), so no molecule is
    # double-counted by appearing on both.
    assert shared <= {"LF1", "LF2", "LF3", "BART"}, (
        f"unexpected gene-name collision between EBV_DEL and the main contigs: "
        f"{sorted(shared - {'LF1', 'LF2', 'LF3'})}"
    )
