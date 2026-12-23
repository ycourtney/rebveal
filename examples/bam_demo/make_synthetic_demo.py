#!/usr/bin/env python3
"""Generate a tiny synthetic BAM for the rebveal demo.

Writes `demo.bam` (and its `.bai`) next to this script, containing a handful of hand-crafted
reads aligned to the EBV contig **that the builder actually counts**. The reads are designed
so that running `rebveal._build_pickle` on the BAM produces a pickle with a predictable set of
barcodes and genes: an end-to-end test of the universal builder against known-good input.

Why the contig and coordinates are derived, not hardcoded
---------------------------------------------------------
This demo used to hardcode `V01555.2` and V01555.2 coordinates. `_build_pickle.EBV_CONTIG` is
`NC_007605.1`, and `count_bam` drops every read on any other contig, silently, to zero. The
demo therefore asserted on a clean checkout, and the same failure mode turns a real
`star_RESCUE` BAM (contigs `V01555.2` / `EBV_DEL` / `V01555_TRJUNC`) into a cohort-wide zero
that looks exactly like a biological zero.

So: the contig comes from `_build_pickle.EBV_CONTIG` and every read position is computed from
the packaged GTF at generation time. If the reference migrates again, this demo migrates with
it instead of rotting. Each good read is checked against the builder's own gene assignment
before it is written, so a coordinate that stops being unambiguous fails here rather than
three steps downstream.

Read design (12 reads total):
  - 5 "good" reads: 91M CIGAR, inside known EBV exons, distinct (CB, UB) pairs. Each passes
    the max_M >= 50 and n_splice <= 2 filters and contributes to the pickle.
  - 3 "short M block" reads: 40M CIGAR. Each FAILS the max_M >= 50 filter.
  - 2 "hyper-splice artifact" reads: 50M-N-10M-N-10M-N-10M-N-11M, n_splice = 4. Each FAILS
    the n_splice <= 2 filter even though max_M = 50 is satisfied.
  - 2 "secondary alignment" reads: flag 0x100 set. Each is skipped by the primary-only filter.

Expected pickle after running the builder:
  - 1 sample (demo_sample)
  - 5 bins at thresholds 0.1, 0.2, 0.3, 0.4, 0.5 (floats, not strings)
  - Each bin contains the same 4 barcodes (one barcode carries two genes)
  - 5 distinct (barcode, gene, umi) entries total

Run as:

    python3 examples/bam_demo/make_synthetic_demo.py

Dependencies: pysam (from the rebveal package deps).
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, List, Tuple

import pysam

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT / "src"))

from rebveal._build_pickle import (  # noqa: E402
    DEFAULT_GTF,
    EBV_CONTIG,
    assign_genes_cigar_aware,
    load_gtf_intervals,
)

READ_LEN = 91

# Genes to place one good read inside. Chosen to span latency and lytic programs and to be
# present in every reference the package has shipped.
GOOD_GENES: List[Tuple[str, str, str]] = [
    # (gene, barcode, umi)
    ("EBER1",  "AAACCTGAGCGTTGCC", "AAAGGCTGTA"),
    ("EBNA1",  "AAACCTGAGCGTTGCC", "AAAGGCTGTB"),
    ("BWRF1",  "AAACCTGCATACGCTA", "AAAGGCTGTC"),
    ("BRLF1",  "CGTAGCGAGAGTCGGT", "AAAGGCTGTD"),
    ("EBNA3C", "GTCGTAACATGCTAGT", "AAAGGCTGTE"),
]

# Positions for the reads that are meant to be rejected. These never reach gene assignment,
# so they only have to be inside the contig.
SHORT_M_READS = [
    ("BADCELL00000001", "UMI0000001", 5000),
    ("BADCELL00000002", "UMI0000002", 50000),
    ("BADCELL00000003", "UMI0000003", 100000),
]
HYPERSPLICE_READS = [
    ("BADCELL00000004", "UMI0000004", 40000),
    ("BADCELL00000005", "UMI0000005", 60000),
]
SECONDARY_READS = [
    ("BADCELL00000006", "UMI0000006", 7000),
    ("BADCELL00000007", "UMI0000007", 105000),
]


def contig_length(intervals) -> int:
    """Header LN for the EBV contig: past the last annotated exon, rounded up."""
    # Index rather than unpack: load_gtf_intervals grew a 5th field (strand).
    ends = [iv[1] for iv in intervals if iv[3] == EBV_CONTIG]
    if not ends:
        raise SystemExit(
            f"{DEFAULT_GTF} describes no contig named {EBV_CONTIG!r}; the GTF and "
            f"_build_pickle.EBV_CONTIG have diverged."
        )
    return max(max(ends) + 1000, 172_000)


def pick_positions(intervals) -> Dict[str, int]:
    """One unambiguous 1-based start per gene, derived from the packaged GTF.

    Raises:
        SystemExit: If a gene is absent, has no exon long enough for a 91 bp read, or if no
            placement inside it assigns to that gene alone.
    """
    exons_by_gene: Dict[str, List[Tuple[int, int]]] = {}
    for iv in intervals:
        start0, end_excl, gene, contig = iv[0], iv[1], iv[2], iv[3]
        if contig != EBV_CONTIG:
            continue
        exons_by_gene.setdefault(gene, []).append((start0, end_excl))

    chosen: Dict[str, int] = {}
    for gene, _bc, _umi in GOOD_GENES:
        exons = exons_by_gene.get(gene)
        if not exons:
            raise SystemExit(f"gene {gene!r} not found on {EBV_CONTIG} in {DEFAULT_GTF}")
        start0, end_excl = max(exons, key=lambda e: e[1] - e[0])
        span = end_excl - start0
        if span < READ_LEN:
            raise SystemExit(
                f"longest {gene} exon is {span} bp, shorter than the {READ_LEN} bp read"
            )
        pos0 = start0 + (span - READ_LEN) // 2
        blocks = [(pos0, pos0 + READ_LEN)]
        assigned = assign_genes_cigar_aware(blocks, intervals, read_contig=EBV_CONTIG)
        if set(assigned) != {gene}:
            raise SystemExit(
                f"read at {EBV_CONTIG}:{pos0 + 1} assigns to {sorted(assigned)}, not just {gene!r}"
            )
        chosen[gene] = pos0 + 1  # back to 1-based for mk_read
    return chosen


def make_header(ln: int) -> dict:
    """Minimal SAM header with the builder's EBV contig as the only reference."""
    return {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": EBV_CONTIG, "LN": ln}],
        "PG": [
            {
                "ID": "rebveal_demo",
                "PN": "rebveal.examples.bam_demo.make_synthetic_demo",
                "VN": "0.2",
            }
        ],
    }


def mk_read(
    name: str,
    flag: int,
    pos_1b: int,
    cigar: List[Tuple[int, int]],
    seq: str,
    qual: str,
    cb: str,
    ub: str,
    header: pysam.AlignmentHeader,
) -> pysam.AlignedSegment:
    r = pysam.AlignedSegment(header)
    r.query_name = name
    r.flag = flag
    r.reference_id = 0  # the EBV contig is the only one
    r.reference_start = pos_1b - 1  # pysam is 0-based
    r.mapping_quality = 60
    r.cigar = cigar
    r.query_sequence = seq
    r.query_qualities = pysam.qualitystring_to_array(qual)
    r.next_reference_id = -1
    r.next_reference_start = -1
    r.template_length = 0
    r.set_tag("CB", cb, value_type="Z")
    r.set_tag("UB", ub, value_type="Z")
    return r


def make_bam(out_path: Path) -> Dict[str, int]:
    intervals = load_gtf_intervals(DEFAULT_GTF)
    positions = pick_positions(intervals)

    header = pysam.AlignmentHeader.from_dict(make_header(contig_length(intervals)))
    seq_91, qual_91 = "A" * READ_LEN, "F" * READ_LEN
    seq_40, qual_40 = "A" * 40, "F" * 40

    records: List[pysam.AlignedSegment] = []

    for i, (gene, cb, ub) in enumerate(GOOD_GENES):
        records.append(
            mk_read(f"good_{i}_{gene}", 0, positions[gene], [(0, READ_LEN)],
                    seq_91, qual_91, cb, ub, header)
        )

    for i, (cb, ub, pos) in enumerate(SHORT_M_READS):
        records.append(
            mk_read(f"short_{i}", 0, pos, [(0, 40)], seq_40, qual_40, cb, ub, header)
        )

    hyper_cigar = [(0, 50), (3, 100), (0, 10), (3, 100), (0, 10),
                   (3, 100), (0, 10), (3, 100), (0, 11)]
    for i, (cb, ub, pos) in enumerate(HYPERSPLICE_READS):
        records.append(
            mk_read(f"hyper_{i}", 0, pos, hyper_cigar, seq_91, qual_91, cb, ub, header)
        )

    for i, (cb, ub, pos) in enumerate(SECONDARY_READS):
        records.append(
            mk_read(f"secondary_{i}", 256, pos, [(0, READ_LEN)],
                    seq_91, qual_91, cb, ub, header)
        )

    records.sort(key=lambda r: r.reference_start)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(str(out_path), "wb", header=header) as bam_out:
        for r in records:
            bam_out.write(r)
    pysam.index(str(out_path))
    return positions


def main() -> int:
    out_dir = Path(__file__).resolve().parent
    bam_path = out_dir / "demo.bam"
    positions = make_bam(bam_path)
    print(f"Wrote {bam_path}")
    print(f"Wrote {bam_path}.bai")
    print()
    print(f"Contig: {EBV_CONTIG} (from rebveal._build_pickle.EBV_CONTIG)")
    print(f"GTF:    {DEFAULT_GTF}")
    for gene, _cb, _ub in GOOD_GENES:
        print(f"  good read in {gene:<8} at {EBV_CONTIG}:{positions[gene]}")
    print()
    print("12 reads total:")
    print(f"  {len(GOOD_GENES)} good (should pass filter, land in pickle)")
    print(f"  {len(SHORT_M_READS)} short-M (should FAIL max_M >= 50)")
    print(f"  {len(HYPERSPLICE_READS)} hyper-splice (should FAIL n_splice <= 2)")
    print(f"  {len(SECONDARY_READS)} secondary (should be skipped)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
