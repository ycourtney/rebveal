#!/usr/bin/env python3
"""V01555.2 -> NC_007605 EBV genome coordinate liftover.

V01555.2 (Baer et al. 1984 B95-8 sequence) and NC_007605 (the RefSeq
curation of the same B95-8 genome) are the same virus but not base-identical:
NC_007605 is 458bp shorter overall, and the two assemblies disagree locally
on tandem-repeat copy number (chiefly the BamHI-W/IR1 repeat array that
encodes EBNA-LP), which produces much larger *local* coordinate swings than
the net genome-length difference suggests. Every hardcoded V01555.2
coordinate elsewhere in this repo needs a mechanical way to become an
NC_007605 coordinate; this module is that mechanism.

Method: a pure-Python k-mer-anchored collinear-block alignment. This is
sufficient here (and avoids a heavyweight aligner dependency) because the
two FASTAs are single-contig, near-identical, and only unique k-mers are
used as anchors:

1. Index every k-mer of NC_007605 that occurs exactly once in it.
2. Scan V01555.2 left to right; each of its k-mers found in that index is an
   anchor (query_pos -> target_pos).
3. Keep only anchors whose target position increases monotonically as query
   position increases (this is what naturally drops the non-collinear
   matches produced by tandem-repeat regions, since those regions have no
   *unique* k-mers to begin with, and any stray anchor from a repeat copy at
   the wrong relative offset breaks monotonicity).
4. Compress consecutive anchors sharing the same (target - query) offset
   into collinear blocks. A changed offset marks a block boundary: either a
   small indel, or a jump across a whole gap the k-mer index couldn't anchor
   into at all (tandem-repeat copy-number difference).

`lift()` maps a V01555.2 position through whichever block contains it;
positions inside a between-assembly gap (no covering block) return None.
"""

from __future__ import annotations

import argparse
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

_HERE = Path(__file__).resolve()
_REPO_ROOT = _HERE.parents[2]
_REFERENCE_DIR = _REPO_ROOT / "src" / "rebveal" / "reference"

DEFAULT_V01555_FASTA = _REFERENCE_DIR / "V01555.2.fna"
DEFAULT_NC007605_FASTA = _REFERENCE_DIR / "NC_007605.fna"
DEFAULT_CHAIN_PATH = _REFERENCE_DIR / "v01555_to_nc007605.chain.tsv"

DEFAULT_KMER_SIZE = 31

_CHAIN_HEADER = "# v_start\tv_end\tnc_start\tnc_end\toffset"


@dataclass(frozen=True)
class LiftBlock:
    """A collinear alignment block.

    V01555.2 positions in [v_start, v_end] (1-based, inclusive) map to
    NC_007605 by a constant `offset` (nc_pos = v_pos + offset).
    """

    v_start: int
    v_end: int
    offset: int

    @property
    def nc_start(self) -> int:
        return self.v_start + self.offset

    @property
    def nc_end(self) -> int:
        return self.v_end + self.offset


# Module-level cache populated by build_chain() (or lazily by lift()).
_BLOCKS: Optional[List[LiftBlock]] = None


def _read_fasta_sequence(path: Path) -> str:
    """Read a single-contig FASTA file, return its sequence as uppercase str."""
    lines: List[str] = []
    with path.open() as fh:
        header = fh.readline()
        if not header.startswith(">"):
            raise ValueError(f"{path} does not look like FASTA (no '>' header)")
        for line in fh:
            lines.append(line.strip())
    return "".join(lines).upper()


def _build_unique_kmer_index(seq: str, k: int) -> Dict[str, int]:
    """Map each k-mer occurring exactly once in `seq` to its 0-based start.

    K-mers occurring more than once (tandem repeats, low-complexity runs)
    are dropped entirely rather than mapped ambiguously.
    """
    index: Dict[str, int] = {}
    seen_twice: Set[str] = set()
    for i in range(len(seq) - k + 1):
        kmer = seq[i : i + k]
        if kmer in seen_twice:
            continue
        if kmer in index:
            del index[kmer]
            seen_twice.add(kmer)
        else:
            index[kmer] = i
    return index


def _find_anchors(
    query_seq: str, target_index: Dict[str, int], k: int
) -> List[Tuple[int, int]]:
    """Find (query_0based_start, target_0based_start) anchors, in query order."""
    anchors: List[Tuple[int, int]] = []
    for i in range(len(query_seq) - k + 1):
        j = target_index.get(query_seq[i : i + k])
        if j is not None:
            anchors.append((i, j))
    return anchors


def _monotonic_chain(anchors: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Keep only anchors whose target position strictly increases in order."""
    kept: List[Tuple[int, int]] = []
    last_target = -1
    for q_i, t_i in anchors:
        if t_i > last_target:
            kept.append((q_i, t_i))
            last_target = t_i
    return kept


def _anchors_to_blocks(anchors: List[Tuple[int, int]], k: int) -> List[LiftBlock]:
    """Compress per-base anchors sharing a constant offset into blocks.

    Each anchor certifies that `k` consecutive bases (starting at its query
    position) share one offset, so a block's end can extend to
    `query_pos + k - 1`. Right at a breakpoint the last anchor of one block
    and the first anchor of the next can nominally overlap (the outgoing
    block's k-mer happens to still match fully just past the true indel);
    the overlap is clipped onto the incoming block so blocks never overlap.
    """
    if not anchors:
        return []

    blocks: List[LiftBlock] = []
    cur_offset = anchors[0][1] - anchors[0][0]
    cur_start = anchors[0][0]
    cur_end = anchors[0][0] + k - 1

    for q_i, t_i in anchors[1:]:
        offset = t_i - q_i
        if offset == cur_offset:
            cur_end = max(cur_end, q_i + k - 1)
            continue
        new_start = q_i
        if new_start <= cur_end:
            cur_end = new_start - 1
        blocks.append(LiftBlock(cur_start + 1, cur_end + 1, cur_offset))
        cur_offset = offset
        cur_start = new_start
        cur_end = q_i + k - 1

    blocks.append(LiftBlock(cur_start + 1, cur_end + 1, cur_offset))
    return blocks


def _write_chain(blocks: List[LiftBlock], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w") as fh:
        fh.write(_CHAIN_HEADER + "\n")
        for block in blocks:
            fh.write(
                f"{block.v_start}\t{block.v_end}\t"
                f"{block.nc_start}\t{block.nc_end}\t{block.offset}\n"
            )
    logger.info("Wrote %d liftover block(s) to %s", len(blocks), out_path)


def _read_chain(path: Path) -> List[LiftBlock]:
    blocks: List[LiftBlock] = []
    with path.open() as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            v_start, v_end, _nc_start, _nc_end, offset = line.rstrip("\n").split("\t")
            blocks.append(LiftBlock(int(v_start), int(v_end), int(offset)))
    return blocks


def build_chain(
    v01555_fasta: Path = DEFAULT_V01555_FASTA,
    nc007605_fasta: Path = DEFAULT_NC007605_FASTA,
    out_path: Path = DEFAULT_CHAIN_PATH,
    k: int = DEFAULT_KMER_SIZE,
) -> List[LiftBlock]:
    """Align V01555.2 against NC_007605 and build + persist a coordinate chain.

    Populates the module-level cache used by `lift()` and writes the chain
    TSV to `out_path` (default: reference/v01555_to_nc007605.chain.tsv).
    """
    global _BLOCKS

    v_seq = _read_fasta_sequence(v01555_fasta)
    nc_seq = _read_fasta_sequence(nc007605_fasta)

    nc_index = _build_unique_kmer_index(nc_seq, k)
    anchors = _find_anchors(v_seq, nc_index, k)
    anchors = _monotonic_chain(anchors)
    blocks = _anchors_to_blocks(anchors, k)

    if not blocks:
        raise RuntimeError(
            "No collinear alignment blocks found between "
            f"{v01555_fasta} and {nc007605_fasta}"
        )

    logger.info(
        "Built %d block(s) from %d monotonic k-mer anchors (k=%d, %d unique "
        "target k-mers)",
        len(blocks),
        len(anchors),
        k,
        len(nc_index),
    )
    _write_chain(blocks, out_path)
    _BLOCKS = blocks
    return blocks


def lift(pos_v01555: int) -> Optional[int]:
    """Convert a 1-based V01555.2 coordinate to its NC_007605 equivalent.

    Returns None if `pos_v01555` falls inside a between-assembly gap (an
    indel, or a tandem-repeat region where copy number differs between the
    two assemblies) with no covering collinear block.

    If no chain has been built yet in this process, loads the persisted
    chain TSV if present, else builds one from the default bundled FASTAs.
    """
    global _BLOCKS
    if _BLOCKS is None:
        if DEFAULT_CHAIN_PATH.exists():
            _BLOCKS = _read_chain(DEFAULT_CHAIN_PATH)
        else:
            _BLOCKS = build_chain()

    for block in _BLOCKS:
        if block.v_start <= pos_v01555 <= block.v_end:
            return pos_v01555 + block.offset
    return None


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v01555-fasta", type=Path, default=DEFAULT_V01555_FASTA)
    parser.add_argument("--nc007605-fasta", type=Path, default=DEFAULT_NC007605_FASTA)
    parser.add_argument("--out", type=Path, default=DEFAULT_CHAIN_PATH)
    parser.add_argument("--kmer-size", type=int, default=DEFAULT_KMER_SIZE)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    build_chain(args.v01555_fasta, args.nc007605_fasta, args.out, args.kmer_size)


if __name__ == "__main__":
    main()
