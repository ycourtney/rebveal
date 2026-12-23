#!/usr/bin/env python3
"""Build a rebveal-compatible GTF for the NC_007605 EBV reference.

TWIST / hybridization-capture EBV data is aligned against NC_007605 (the
reference the capture probes were designed for). NC_007605 carries correct
native RefSeq gene names and the full BART region, but a handful of latency
gene names differ from the strings rebveal's caller expects. This script
parses the NC_007605 RefSeq GenBank record and emits a GTF whose ``gene_id``
values resolve against the caller.

Feature sources (per Task 1 spec): CDS, gene, misc_RNA.

Coordinate convention: Biopython locations are 0-based half-open; GTF is
1-based inclusive, so ``gtf_start = part.start + 1`` and ``gtf_end = part.end``.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

# Native NC_007605 /gene name -> rebveal caller gene_id.
# Anything not listed keeps its native NC_007605 name (already correct).
GENE_NAME_MAP: Dict[str, str] = {
    "LMP-1": "LMP1",
    "LMP-2A": "LMP2A",
    "LMP-2B": "LMP2B",
    "EBNA-LP": "EBNA-LP_exon",
    "EBNA-1": "EBNA1",
    "EBNA-2": "BYRF1_EBNA2",
    "EBNA-3A": "EBNA3A",
    "EBER-1": "EBER1",
    "EBER-2": "EBER2",
    "EBER1": "EBER1",
    "EBER2": "EBER2",
}

# NC_007605 lumps EBNA3B and EBNA3C under one /gene tag but ships two distinct
# CDS features (separate protein_ids). We split them by coordinate order.
LUMPED_EBNA3BC = "EBNA-3B/EBNA-3C"

SEQID = "NC_007605.1"
SOURCE = "RefSeq"


def normalize_gene_name(raw: str) -> str:
    """Map a native NC_007605 /gene name to the caller's expected gene_id."""
    return GENE_NAME_MAP.get(raw, raw)


def _strand_char(strand: Optional[int]) -> str:
    if strand == 1:
        return "+"
    if strand == -1:
        return "-"
    return "."


def _exon_line(
    gene_id: str,
    gene_name: str,
    transcript_id: str,
    start_1based: int,
    end_1based: int,
    strand: str,
) -> str:
    attrs = (
        f'gene_id "{gene_id}"; '
        f'gene_name "{gene_name}"; '
        f'transcript_id "{transcript_id}";'
    )
    return "\t".join(
        [
            SEQID,
            SOURCE,
            "exon",
            str(start_1based),
            str(end_1based),
            ".",
            strand,
            ".",
            attrs,
        ]
    )


def _feature_transcript_id(feature: SeqFeature, gene_id: str) -> str:
    pid = feature.qualifiers.get("protein_id", [""])[0]
    if pid:
        return pid
    return f"{gene_id}_t1"


def _feature_gene_name(feature: SeqFeature) -> Optional[str]:
    """Best-effort native gene name from /gene, else from EBER product."""
    genes = feature.qualifiers.get("gene", [])
    if genes:
        return genes[0]
    # EBER-1 / EBER-2 are misc_RNA with no /gene, name lives in /product.
    for prod in feature.qualifiers.get("product", []):
        if prod.upper().startswith("EBER-1"):
            return "EBER-1"
        if prod.upper().startswith("EBER-2"):
            return "EBER-2"
    return None


def _emit_feature_exons(
    feature: SeqFeature,
    gene_id: str,
    gene_name: str,
    transcript_id: str,
) -> List[Tuple[int, int, str, str]]:
    """Return (start, end, strand, gtf_line) tuples, one per location part."""
    rows: List[Tuple[int, int, str, str]] = []
    for part in feature.location.parts:
        start_1based = int(part.start) + 1
        end_1based = int(part.end)
        strand = _strand_char(part.strand)
        line = _exon_line(
            gene_id, gene_name, transcript_id, start_1based, end_1based, strand
        )
        rows.append((start_1based, end_1based, strand, line))
    return rows


def build_gtf_rows(record) -> List[Tuple[int, int, str, str]]:
    """Parse a NC_007605 SeqRecord into sorted GTF exon rows.

    Priority:
      1. CDS features (proper exon structure for coding genes).
      2. misc_RNA features (EBER1 / EBER2).
      3. gene features, only for gene_ids not already covered above
         (captures non-coding / no-CDS loci such as RPMS1/BART).
    """
    rows: List[Tuple[int, int, str, str]] = []
    covered_gene_ids: set = set()

    # --- Pass 1: CDS ---------------------------------------------------------
    ebna3bc_cds: List[SeqFeature] = []
    for feature in record.features:
        if feature.type != "CDS":
            continue
        native = _feature_gene_name(feature)
        if native is None:
            continue
        if native == LUMPED_EBNA3BC:
            ebna3bc_cds.append(feature)
            continue
        gene_id = normalize_gene_name(native)
        transcript_id = _feature_transcript_id(feature, gene_id)
        rows.extend(_emit_feature_exons(feature, gene_id, gene_id, transcript_id))
        covered_gene_ids.add(gene_id)

    # EBNA3B / EBNA3C: split the lumped locus by coordinate order.
    ebna3bc_cds.sort(key=lambda f: int(f.location.start))
    split_ids = ["EBNA3B", "EBNA3C"]
    for idx, feature in enumerate(ebna3bc_cds):
        gene_id = split_ids[idx] if idx < len(split_ids) else f"EBNA3_{idx}"
        transcript_id = _feature_transcript_id(feature, gene_id)
        rows.extend(_emit_feature_exons(feature, gene_id, gene_id, transcript_id))
        covered_gene_ids.add(gene_id)
    if len(ebna3bc_cds) < 2:
        logger.warning(
            "Expected 2 EBNA-3B/EBNA-3C CDS features, found %d", len(ebna3bc_cds)
        )

    # --- Pass 2: misc_RNA (EBERs) -------------------------------------------
    for feature in record.features:
        if feature.type != "misc_RNA":
            continue
        native = _feature_gene_name(feature)
        if native is None:
            continue
        gene_id = normalize_gene_name(native)
        transcript_id = _feature_transcript_id(feature, gene_id)
        rows.extend(_emit_feature_exons(feature, gene_id, gene_id, transcript_id))
        covered_gene_ids.add(gene_id)

    # --- Pass 3: gene features not already covered ---------------------------
    for feature in record.features:
        if feature.type != "gene":
            continue
        native = _feature_gene_name(feature)
        if native is None or native == LUMPED_EBNA3BC:
            continue
        gene_id = normalize_gene_name(native)
        if gene_id in covered_gene_ids:
            continue
        transcript_id = _feature_transcript_id(feature, gene_id)
        rows.extend(_emit_feature_exons(feature, gene_id, gene_id, transcript_id))
        covered_gene_ids.add(gene_id)

    rows.sort(key=lambda r: (r[0], r[1]))
    return rows


def write_gtf(record, out_path: Path) -> int:
    rows = build_gtf_rows(record)
    header = [
        "# EBV NC_007605 GTF - rebveal caller-compatible gene_id names",
        "# Built from NC_007605 RefSeq GenBank record (TWIST/hyb-capture mode)",
        "# Coordinates: 1-based inclusive, derived from NC_007605.1",
        "# Latency-gene name normalization applied; other genes keep native names",
    ]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as fh:
        for line in header:
            fh.write(line + "\n")
        for _, _, _, gtf_line in rows:
            fh.write(gtf_line + "\n")
    logger.info("Wrote %d exon features to %s", len(rows), out_path)
    return len(rows)


def parse_args() -> argparse.Namespace:
    here = Path(__file__).resolve()
    repo_root = here.parents[2]
    default_out = repo_root / "src" / "rebveal" / "reference" / "ebv_nc007605.gtf"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genbank", type=Path, required=True,
                        help="NC_007605 GenBank record (download from NCBI)")
    parser.add_argument("--out", type=Path, default=default_out)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if not args.genbank.exists():
        raise FileNotFoundError(f"GenBank record not found: {args.genbank}")
    record = SeqIO.read(str(args.genbank), "genbank")
    write_gtf(record, args.out)


if __name__ == "__main__":
    main()
