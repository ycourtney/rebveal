"""Synthetic BAM, GTF and alignment-count helpers shared by the read-support gates.

Nothing here touches real data. Every read is written with pysam onto a
200 kb synthetic contig whose genes are 1 kb single-exon blocks.
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import pysam

CONTIG = "NC_007605.1"
READ_LEN = 91
REVERSE, SECONDARY, SUPPLEMENTARY = 0x10, 0x100, 0x800

#: (query name, gene, barcode, UMI, flag, cigartuples or None for a full match)
Read = Tuple[str, str, str, str, int, Optional[List[Tuple[int, int]]]]

#: {barcode: {gene: {umi: n}}}
Molecules = Dict[str, Dict[str, Dict[str, int]]]


def gene_start(genes: Sequence[str], gene: str) -> int:
    """0-based start of a gene's single 1 kb exon in the synthetic GTF."""
    return 10_000 + 5_000 * list(genes).index(gene)


def write_gtf(path: Path, genes: Sequence[str]) -> Path:
    """Write one 1 kb exon per gene."""
    path.write_text("".join(
        f'{CONTIG}\ttest\texon\t{gene_start(genes, g) + 1}\t'
        f'{gene_start(genes, g) + 1000}\t.\t+\t.\t'
        f'gene_id "{g}"; gene_name "{g}";\n' for g in genes))
    return path


def write_bam(path: Path, genes: Sequence[str], reads: Iterable[Read]) -> Path:
    """Write the reads in the order given, CB and UB tags set."""
    header = {"HD": {"VN": "1.6", "SO": "unsorted"},
              "SQ": [{"SN": CONTIG, "LN": 200_000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, gene, barcode, umi, flag, cigar in reads:
            seg = pysam.AlignedSegment()
            seg.query_name = name
            seg.reference_id = 0
            seg.reference_start = gene_start(genes, gene) + 100
            seg.mapping_quality = 255
            seg.cigartuples = cigar or [(0, READ_LEN)]
            query_len = sum(n for op, n in seg.cigartuples if op in (0, 1, 4))
            seg.query_sequence = ("ACGT" * (query_len // 4 + 1))[:query_len]
            seg.flag = flag
            seg.set_tag("CB", barcode + "-1")
            seg.set_tag("UB", umi)
            out.write(seg)
    return path


def read_pair(name: str, gene: str, barcode: str, umi: str) -> List[Read]:
    """A long-R1 read pair: the R1 cDNA piece and the R2 read, one query name."""
    return [(name, gene, barcode, umi, 0, None),
            (name, gene, barcode, umi, REVERSE, None)]


def single_record(name: str, gene: str, barcode: str, umi: str) -> List[Read]:
    """A 28 bp R1 read pair: only R2 carries cDNA, so 1 alignment."""
    return [(name, gene, barcode, umi, 0, None)]


def primary_alignments_per_umi(bam: Path, genes: Sequence[str]) -> Molecules:
    """What an alignment counter gives: primary alignments per molecule.

    This is the unit read support was counted in before 1.18.0. It is
    computed straight from the BAM, with no rebveal code, so a test can hold
    the caller's numbers against it.
    """
    starts = {gene_start(genes, g): g for g in genes}
    out: Dict[str, Dict[str, Dict[str, int]]] = defaultdict(
        lambda: defaultdict(lambda: defaultdict(int)))
    with pysam.AlignmentFile(str(bam), "rb", check_sq=False) as handle:
        for seg in handle:
            if seg.is_secondary or seg.is_supplementary or seg.is_unmapped:
                continue
            gene = starts[seg.reference_start - 100]
            barcode = str(seg.get_tag("CB")).split("-")[0]
            out[barcode][gene][str(seg.get_tag("UB"))] += 1
    return {bc: {g: dict(u) for g, u in gm.items()} for bc, gm in out.items()}
