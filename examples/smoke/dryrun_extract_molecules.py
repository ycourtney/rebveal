#!/usr/bin/env python3
"""BAM -> per-molecule TSV, in the exact format ``ebv_percell.sh`` emits.

This is a Python port of the awk in ``examples/slurm/ebv_percell.sh`` so the
smoke test exercises the real extract -> adapter contract without a SLURM array job. Same
masks, same columns, same semantics:

* EBER window 6,629-7,128 on V01555.2 dropped (ambient magnet, never evidence)
* ``ebv_lowcomplexity_all.bed`` dropped (4.79% of V01555.2, 20.8% of EBV_DEL)
* CB/UB required and not ``"-"``
* molecule key is (CB, UB, contig): the same UMI at a second locus is a second molecule
* ``strand`` is the ALIGNMENT strand from SAM FLAG 0x10, not the transcript strand
* ``n_reads`` is read support per molecule, so the >=2-read floor can be applied downstream

Columns: ``sample barcode umi contig pos strand n_reads n_uniq_reads n_distinct_pos``
"""
from __future__ import annotations

import argparse
import logging
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Dict, List, Optional, Set, Tuple

import pysam

logger = logging.getLogger(__name__)

EBER_CONTIG = "V01555.2"
EBER_LO, EBER_HI = 6_629, 7_128

HEADER = ("sample", "barcode", "umi", "contig", "pos", "strand",
          "n_reads", "n_uniq_reads", "n_distinct_pos")


@dataclass
class MoleculeState:
    contig: str
    first_pos: int
    strand: str
    n_reads: int = 0
    n_uniq: int = 0
    positions: Set[int] = None  # type: ignore[assignment]

    def __post_init__(self) -> None:
        if self.positions is None:
            self.positions = set()


def load_mask(bed_path: Optional[Path]) -> Dict[str, List[Tuple[int, int]]]:
    """BED (0-based half-open) -> ``{contig: [(lo_1b, hi_1b), ...]}``."""
    spans: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    if bed_path is None:
        return spans
    try:
        text = bed_path.read_text()
    except OSError as exc:
        logger.error("cannot read mask %s: %s", bed_path, exc)
        raise
    for line in text.splitlines():
        if not line or line.startswith(("#", "track")):
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        try:
            spans[parts[0]].append((int(parts[1]) + 1, int(parts[2])))
        except ValueError:
            continue
    return spans


def in_mask(spans: Dict[str, List[Tuple[int, int]]], contig: str,
            start: int, end: Optional[int] = None) -> bool:
    """True only when the read's ENTIRE footprint lies inside masked spans.

    This module's docstring promises "same masks, same semantics" as the
    pipeline, and this is where it did not deliver: it tested the START
    position alone, while `_build_pickle._read_entirely_masked` requires the
    whole aligned footprint to be masked. The difference is not academic -- a
    read half in a repeat and half in unique sequence is informative, and the
    start-only rule threw away all 30 TR-fusion reads (the definitive
    circular-episome evidence) because the fusion's arm-1 side is TR array.
    """
    if end is None:
        end = start
    for lo, hi in spans.get(contig, ()):
        if lo <= start and end <= hi:
            return True
    return False


def extract(
    bam_path: Path,
    sample: str,
    contigs: Optional[Set[str]],
    mask: Dict[str, List[Tuple[int, int]]],
) -> Dict[Tuple[str, str, str], MoleculeState]:
    """Collapse a BAM into molecules.

    Args:
        bam_path: Coordinate-sorted BAM carrying CB/UB tags.
        sample: Sample id written into every row.
        contigs: Restrict to these contigs; ``None`` keeps all.
        mask: Low-complexity spans by contig.

    Returns:
        ``{(cb, ub, contig): MoleculeState}``.

    Raises:
        FileNotFoundError: If the BAM (or its index) is missing.
    """
    molecules: Dict[Tuple[str, str, str], MoleculeState] = {}
    stats = defaultdict(int)
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            stats["total"] += 1
            if read.is_unmapped:
                stats["unmapped"] += 1
                continue
            contig = read.reference_name or ""
            if contigs is not None and contig not in contigs:
                stats["off_contig"] += 1
                continue
            pos = read.reference_start + 1  # SAM POS, 1-based
            if contig == EBER_CONTIG and EBER_LO <= pos <= EBER_HI:
                stats["eber_masked"] += 1
                continue
            read_end = (read.reference_end or pos)   # 1-based inclusive
            if in_mask(mask, contig, pos, read_end):
                stats["lowcomplexity_masked"] += 1
                continue
            cb = read.get_tag("CB") if read.has_tag("CB") else ""
            ub = read.get_tag("UB") if read.has_tag("UB") else ""
            if not cb or cb == "-" or not ub or ub == "-":
                stats["no_cb_ub"] += 1
                continue
            nh = int(read.get_tag("NH")) if read.has_tag("NH") else 1
            key = (cb, ub, contig)
            state = molecules.get(key)
            if state is None:
                state = MoleculeState(
                    contig=contig, first_pos=pos, strand="-" if read.is_reverse else "+",
                )
                molecules[key] = state
            state.n_reads += 1
            if nh == 1:
                state.n_uniq += 1
            state.positions.add(pos)
            stats["kept"] += 1
    for k in sorted(stats):
        logger.info("  %-22s %d", k, stats[k])
    return molecules


def write_tsv(molecules: Dict[Tuple[str, str, str], MoleculeState], sample: str, out: Path) -> int:
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(HEADER)]
    for (cb, ub, contig), st in sorted(molecules.items()):
        lines.append("\t".join(str(x) for x in (
            sample, cb, ub, contig, st.first_pos, st.strand,
            st.n_reads, st.n_uniq, len(st.positions),
        )))
    out.write_text("\n".join(lines) + "\n")
    return len(molecules)


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--bam", type=Path, required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--contig", action="append", default=None,
                    help="restrict to this contig (repeatable); default: all")
    ap.add_argument("--mask-bed", type=Path, default=None)
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(levelname)s %(message)s")

    try:
        mask = load_mask(args.mask_bed)
        contigs = set(args.contig) if args.contig else None
        molecules = extract(args.bam, args.sample, contigs, mask)
        n = write_tsv(molecules, args.sample, args.out_dir / f"{args.sample}_molecules.tsv")
    except (FileNotFoundError, OSError, ValueError) as exc:
        logger.error("extraction failed: %s", exc)
        return 1
    logger.info("wrote %d molecules to %s", n, args.out_dir / f"{args.sample}_molecules.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
