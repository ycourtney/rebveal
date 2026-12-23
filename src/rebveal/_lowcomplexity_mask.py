"""Low-complexity mask loading and read-vs-mask containment (Task 2.2).

Extracted from ``_build_pickle`` (which had grown past the project's
800-line file limit). Parses the packaged low-complexity BED and answers
whether a read's entire aligned footprint sits inside masked span(s), so
callers (``_build_pickle.count_bam``) can drop host/ambient sequence-
composition artifacts (e.g. the EBNA2 polyC island) before gene assignment.
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

# Packaged corrected GTF lives at src/rebveal/reference/; this module lives
# alongside it, so the same relative lookup applies to the low-complexity
# mask BED.
_PACKAGE_DIR = Path(__file__).resolve().parent

# Packaged low-complexity mask BED (0-based half-open, NC_007605.1
# coordinates; see tools/twist/make_lowcomplexity_bed.py). Covers EBV's
# handful of low-complexity islands, notably the EBNA2 polyproline/polyC
# island at 36387-36516 -- host low-complexity reads (polyA/polyC/GGC) pile
# on these because no competing EBV locus exists to out-compete them, so
# STAR-style unique/quality-passing alignment there is a sequence-
# composition artifact, not real EBV signal. Same file `_capture_mode`'s
# `HYB_LOWCOMPLEXITY_BED` points at; each module loads it independently.
DEFAULT_LOWCOMPLEXITY_BED: Path = _PACKAGE_DIR / "reference" / "ebv_nc007605_lowcomplexity.bed"


def load_lowcomplexity_bed(bed_path: Path) -> Dict[str, List[Tuple[int, int]]]:
    """Parse a low-complexity-mask BED into ``contig -> sorted [(start, end)]``.

    Unlike ``load_gtf_intervals``, no coordinate conversion happens here:
    BED is already 0-based half-open per spec, matching pysam's own
    ``reference_start`` / block coordinates directly.

    Args:
        bed_path: Path to a 3+ column BED (``contig``, ``start``, ``end``,
            extra columns ignored). Comment (``#``) and track/browser lines
            are skipped.

    Returns:
        ``{contig: [(start0, end0), ...]}``, each contig's list sorted by
        start coordinate.
    """
    intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    with Path(bed_path).open() as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            contig, start, end = parts[0], parts[1], parts[2]
            try:
                intervals[contig].append((int(start), int(end)))
            except ValueError:
                continue
    for contig in intervals:
        intervals[contig].sort()
    return dict(intervals)


def _block_entirely_masked(b_start: int, b_end: int, spans: List[Tuple[int, int]]) -> bool:
    """True iff the 0-based half-open block ``[b_start, b_end)`` sits
    completely inside a SINGLE masked span.

    Containment (half-open): ``b_start >= span_start and b_end <= span_end``.
    A block that starts inside a span but extends past its edge -- or starts
    before it -- is NOT "entirely inside": it carries real sequence outside
    the low-complexity region and must not be treated as masked.
    """
    return any(b_start >= s_start and b_end <= s_end for s_start, s_end in spans)


def _read_entirely_masked(
    blocks: Iterable[Tuple[int, int]], spans: List[Tuple[int, int]]
) -> bool:
    """True iff EVERY aligned block of a read is entirely inside a masked
    span -- the read contributes no signal outside low-complexity and must
    be dropped.

    A read with even one block (or part of one block) outside every masked
    span is kept in full: dropping it would over-mask and delete real
    signal. An empty ``blocks`` or ``spans`` can never satisfy "entirely
    inside" and is therefore kept (returns ``False``).
    """
    blocks = list(blocks)
    if not blocks or not spans:
        return False
    return all(_block_entirely_masked(b_start, b_end, spans) for b_start, b_end in blocks)


def resolve_mask_spans(mask_bed: Optional[Path], contig: str) -> List[Tuple[int, int]]:
    """Load ``mask_bed`` (once) and return ``contig``'s masked spans.

    Args:
        mask_bed: BED path, or ``None`` to disable the mask (returns ``[]``).
        contig: Contig whose spans to return (e.g. ``EBV_CONTIG``).

    Returns:
        ``[]`` when ``mask_bed`` is ``None`` or ``contig`` has no masked
        spans; otherwise that contig's sorted ``[(start0, end0), ...]``.

    Raises:
        FileNotFoundError: If ``mask_bed`` is given but does not exist.
    """
    if mask_bed is None:
        return []
    mask_bed_path = Path(mask_bed)
    if not mask_bed_path.exists():
        raise FileNotFoundError(f"Low-complexity mask BED not found: {mask_bed_path}")
    return load_lowcomplexity_bed(mask_bed_path).get(contig, [])
