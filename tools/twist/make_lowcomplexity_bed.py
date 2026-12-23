#!/usr/bin/env python3
"""Generate a low-complexity mask BED for the NC_007605 EBV reference.

Motivation
----------
EBV's EBNA2 gene carries a polyproline transactivation domain: ~120 bp of
low-complexity CC/GGC-rich DNA (with a literal ``CCCCCCCC`` run at ~36408).
Because rebveal aligns host-*unmapped* reads to a bare EBV genome, host
low-complexity reads (polyA/polyC/GGC) land on this single EBV low-complexity
island and STAR stamps them MAPQ255 "unique" (no competing locus). Those reads
inflate EBNA2 UMI counts as a pure sequence-composition artifact.

This tool scans the reference for low-complexity windows and emits a BED so the
counting tier can drop reads whose aligned span lies entirely inside a masked
window (``rebveal._capture_counts.count_unique_ebv_umis``). It catches
homopolymers AND short-tandem-repeats (GGC/CCA) that a single-base test misses,
by scoring the Shannon entropy of the overlapping-triplet distribution in a
sliding window (DUST-like). Real coding sequence has high triplet diversity and
is not flagged.

Output BED is 0-based half-open, contig ``NC_007605.1``.
"""
from __future__ import annotations

import argparse
import logging
import math
from collections import Counter
from typing import List, Tuple

logging.basicConfig(level=logging.INFO, format="%(message)s")
logger = logging.getLogger(__name__)

# Scan parameters. Window/step in bp; thresholds tuned so the EBNA2 polyproline
# island is masked while genome-wide masked bp stays small (validated in main()).
WINDOW: int = 30
STEP: int = 3
# A window is low-complexity if its overlapping-triplet Shannon entropy (bits)
# falls below this. Pure homopolymer -> 0; a 3-cycle repeat (GGC/GCG/CGG) -> 1.58;
# random DNA over 28 triplets -> ~4.5. 2.55 spans the full EBNA2 CCACC repeat
# (core + shoulders where artifact-read M-blocks start) while keeping genome-wide
# masked bp tiny (0.24%); 2.9+ starts over-masking real coding sequence.
ENTROPY_BITS_MAX: float = 2.55
# Also always mask any single-base homopolymer run of at least this length.
HOMOPOLYMER_MIN: int = 8
# Pad each flagged window by this many bp on each side before merging, so a read
# whose anchor sits just off the repeat edge is still caught.
PAD: int = 3


def read_fasta(path: str) -> Tuple[str, str]:
    """Return (contig_name, sequence) for a single-record FASTA."""
    name = ""
    seq_parts: List[str] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].strip().split()[0]
            else:
                seq_parts.append(line.strip().upper())
    return name, "".join(seq_parts)


def triplet_entropy(window: str) -> float:
    """Shannon entropy (bits) of the overlapping-triplet distribution."""
    triplets = [window[i:i + 3] for i in range(len(window) - 2)]
    if not triplets:
        return 0.0
    counts = Counter(triplets)
    n = len(triplets)
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def homopolymer_runs(seq: str, min_len: int) -> List[Tuple[int, int]]:
    """0-based half-open intervals of single-base runs >= min_len."""
    runs: List[Tuple[int, int]] = []
    i = 0
    n = len(seq)
    while i < n:
        j = i
        while j < n and seq[j] == seq[i]:
            j += 1
        if j - i >= min_len:
            runs.append((i, j))
        i = j
    return runs


def low_complexity_windows(seq: str) -> List[Tuple[int, int]]:
    """0-based half-open intervals flagged by the triplet-entropy scan."""
    flagged: List[Tuple[int, int]] = []
    n = len(seq)
    for start in range(0, n - WINDOW + 1, STEP):
        w = seq[start:start + WINDOW]
        if triplet_entropy(w) < ENTROPY_BITS_MAX:
            flagged.append((start, start + WINDOW))
    return flagged


def merge_intervals(intervals: List[Tuple[int, int]], pad: int,
                    clip: int) -> List[Tuple[int, int]]:
    """Pad, sort, and merge overlapping/adjacent 0-based half-open intervals."""
    if not intervals:
        return []
    padded = sorted((max(0, s - pad), min(clip, e + pad)) for s, e in intervals)
    merged: List[Tuple[int, int]] = [padded[0]]
    for s, e in padded[1:]:
        ls, le = merged[-1]
        if s <= le:
            merged[-1] = (ls, max(le, e))
        else:
            merged.append((s, e))
    return merged


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fasta", required=True, help="NC_007605 reference FASTA")
    ap.add_argument("--out", required=True, help="output BED path")
    args = ap.parse_args()

    contig, seq = read_fasta(args.fasta)
    logger.info(f"reference {contig}: {len(seq)} bp")

    raw = low_complexity_windows(seq) + homopolymer_runs(seq, HOMOPOLYMER_MIN)
    merged = merge_intervals(raw, PAD, len(seq))

    total_bp = sum(e - s for s, e in merged)
    logger.info(f"masked windows: {len(merged)}  total masked bp: {total_bp} "
                f"({100 * total_bp / len(seq):.2f}% of genome)")
    # Sanity: the EBNA2 polyproline island (~36360-36440) MUST be covered.
    island = any(s <= 36408 < e for s, e in merged)
    logger.info(f"EBNA2 polyC island (36408) covered: {island}")
    if not island:
        raise SystemExit("ERROR: polyproline island not masked; adjust thresholds")

    with open(args.out, "w") as out:
        for s, e in merged:
            out.write(f"{contig}\t{s}\t{e}\n")
    logger.info(f"wrote {args.out}")


if __name__ == "__main__":
    main()
