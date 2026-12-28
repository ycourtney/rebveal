"""The read-support gate on the splice-certain tier.

WHY THIS EXISTS
---------------
`splice-certain` promotes a cell to `high` on structure alone: a canonical
(GT-AG/GC-AG) junction with at least 20 bp of aligned sequence anchoring both
sides, matching a latency-diagnostic pattern, with the EBNA2 polyC island
structurally excluded. It deliberately does NOT require the ambient-Poisson FDR
test, because its claim is about the read itself rather than the read's rarity.

That argument has a hole. The structure proves the MOLECULE is genuine EBV
latency mRNA. It does not prove the molecule was transcribed in that droplet's
cell. Ambient is genuine mRNA in the wrong droplet: a molecule released by a
lysed infected cell carries the same real, anchored, canonical latency junction
as one still inside a cell. So structural certainty is orthogonal to the
ambient question, not a substitute for it, and a cell promoted on a SINGLE
spliced read is a cell promoted on evidence ambient can supply.

Measured, on two cohorts (docs/validation_results.md):

  - ANCA, 62 libraries: 7 barcodes carry any canonical junction. The tier
    promotes exactly 1 cell, and it is the one with the FEWEST junction reads
    of the seven: 1 read, 1 EBV molecule, ambient p 0.278. The barcodes with
    4, 5, 6 and 31 junction reads either reached `high` through the gene-count
    test on their own or carried no latency-diagnostic junction.
  - CNS, 16 splice-certain cells, all in one sample: 13 carry 30 to 198
    molecules (median 76), and 2 of the remaining 3 rest on 86 and 132 junction
    reads. The last is a NON-B cell resting on a single read, which the earlier
    call had as EBV-negative.

Both doubtful cells, in two cohorts analysed years apart, are the single-read
ones. So the gate belongs on junction read support, which is the quantity
splice-certainty actually asserts, and not on the molecule count: gating on
molecules would also discard the two CNS cells with 86 and 132 junction reads,
which are plainly real (same clone and same junctions as 13 well-supported
cells).

WHAT THIS DOES NOT FIX
----------------------
Two reads can come from one molecule. The gate raises the floor; it does not
make a splice-certain call independent of ambient. A latency junction seen on
many reads in a sample whose other cells carry the same junction is still
consistent with heavy ambient from a strong local clone.
"""

from __future__ import annotations

import logging
from typing import Dict, Optional, Tuple

logger = logging.getLogger(__name__)

#: Minimum canonical reads on ONE latency-diagnostic junction before the
#: splice-certain tier may promote a cell to `high`. Set it in a run config as
#: `pipeline.min_latency_junction_reads`. 1 restores the pre-1.18.0 behaviour.
DEFAULT_MIN_LATENCY_JUNCTION_READS: int = 2

#: What `junction_read_counts` separates its entries and its count with.
_ENTRY_SEP = "|"
_COUNT_SEP = ":"


def parse_junction_read_counts(raw: Optional[str]) -> Dict[Tuple[int, int], int]:
    """Parse a `junction_read_counts` cell into `{(donor, acceptor): reads}`.

    Args:
        raw: The scanner column, `"516-5938:1|6611-9857:4"`, or None/empty.

    Returns:
        Reads per junction. Empty when `raw` is empty or holds nothing usable;
        malformed entries are skipped rather than raising, matching how
        `JunctionClassifier.classify_cell` treats `junction_coords`.
    """
    counts: Dict[Tuple[int, int], int] = {}
    if not raw or not raw.strip():
        return counts
    for entry in raw.split(_ENTRY_SEP):
        entry = entry.strip()
        if not entry or _COUNT_SEP not in entry:
            continue
        coords, _, n_raw = entry.rpartition(_COUNT_SEP)
        donor, _, acceptor = coords.strip().partition("-")
        try:
            counts[(int(donor), int(acceptor))] = int(n_raw)
        except ValueError:
            continue
    return counts


def max_latency_junction_reads(splice_entry: Dict, classifier) -> Optional[int]:
    """Reads on the best-supported latency-diagnostic junction of one cell.

    Each junction is classified ALONE, so the answer is the support of a single
    junction that is itself latency-diagnostic, never a sum over junctions that
    only together look like latency.

    Args:
        splice_entry: One cell's splice-scanner row, as the caller holds it.
            Reads `junction_read_counts`, falling back to `canonical_spliced`.
        classifier: A `rebveal.splice.JunctionClassifier`.

    Returns:
        The read count, 0 when no junction is latency-diagnostic, or None when
        the row carries no per-junction counts AND no usable fallback, so the
        caller cannot tell and must say so rather than guess.
    """
    counts = parse_junction_read_counts(splice_entry.get("junction_read_counts"))

    if not counts:
        # A scanner CSV from before 1.18.0 has no per-junction column. The
        # total canonical count is an UPPER BOUND on any one junction's
        # support, so it still settles the case this gate is for: a cell whose
        # whole canonical total is 1 cannot have a latency junction with 2.
        # Above that the split is unknown and the honest answer is None.
        try:
            total = int(splice_entry.get("canonical_spliced") or 0)
        except (TypeError, ValueError):
            return None
        if total <= 0:
            return 0
        if total == 1:
            raw = splice_entry.get("junction_coords") or ""
            lone = [jc for jc in raw.split(_ENTRY_SEP) if jc.strip()]
            if len(lone) != 1:
                return None
            return 1 if _is_latency(lone[0], classifier) else 0
        return None

    best = 0
    for (donor, acceptor), n_reads in counts.items():
        if n_reads <= best:
            continue
        if _is_latency(f"{donor}-{acceptor}", classifier):
            best = n_reads
    return best


def _is_latency(junction: str, classifier) -> bool:
    """Is this ONE junction latency-diagnostic on its own?"""
    try:
        result = classifier.classify_cell(junction)
    except Exception:  # noqa: BLE001 - a classifier failure is not a call
        logger.warning("could not classify junction %s", junction)
        return False
    counters = getattr(result, "counters", None)
    if isinstance(counters, dict):
        return int(counters.get("n_latency_junctions", 0)) >= 1
    return int(getattr(result, "n_latency_junctions", 0) or 0) >= 1


def passes_read_gate(splice_entry: Dict, classifier, min_reads: int
                     ) -> Tuple[bool, str]:
    """Decide whether one cell may be promoted by the splice-certain tier.

    Args:
        splice_entry: The cell's splice-scanner row.
        classifier: A `rebveal.splice.JunctionClassifier`.
        min_reads: `pipeline.min_latency_junction_reads`.

    Returns:
        `(passes, why)`. `why` is for the call table and the log, and names the
        read count so a reader can see what the call rests on.
    """
    if min_reads <= 1:
        return True, "read gate off"
    best = max_latency_junction_reads(splice_entry, classifier)
    if best is None:
        return False, (
            "splice read support unknown: the scanner CSV predates 1.18.0 and "
            "has no junction_read_counts column. Re-run the splice scan, or "
            "set pipeline.min_latency_junction_reads: 1 to accept the old "
            "behaviour")
    if best >= min_reads:
        return True, f"{best} reads on a latency junction"
    return False, (
        f"{best} read{'' if best == 1 else 's'} on the best latency junction, "
        f"below min_latency_junction_reads: {min_reads}")
