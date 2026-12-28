"""Diagnostic: UMIs that are a copy of the reference, not a random tag.

On a 5' 10x library the R1 read is cell barcode, UMI, template-switch oligo
(TSO), then cDNA. `rebveal extract` recovers that cDNA from a long R1 at a
fixed offset and takes the UMI from the bases after the barcode. A few R1
reads hold the barcode followed directly by contiguous transcript sequence,
with no UMI and no TSO. Their "UMI" is then the reference sequence that sits
one TSO length upstream of where the recovered R1 cDNA aligns.

Such a UMI is fixed by the position of the read. Two molecules that start at
one site share it, and one transcript primed at several sites gets several.

`TemplatedUmiScan` counts these while `_build_pickle.count_bam` walks the BAM.
It reads each counted alignment once. `collapse_templated` then counts a
cell's flagged UMIs of one gene as a single molecule, because a templated UMI
is fixed by position and cannot carry a molecule count. Nothing else changes.
"""
from __future__ import annotations

import logging
from collections import Counter
from math import comb
from typing import Collection, Dict, List, Optional, Sequence, Set, Tuple

from rebveal._extract import TSO_SEQ

logger = logging.getLogger(__name__)

#: Bases between the end of the UMI and the first recovered R1 cDNA base.
TSO_SLOT_LEN: int = len(TSO_SEQ)
#: A UMI matches the reference when it differs at this many bases or fewer.
MAX_UMI_MISMATCH: int = 1
#: Sidecar key, under each library, holding the summary.
SIDECAR_KEY: str = "templated_umi"

_SOFT_CLIP = 4
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def upstream_reference(contig_seq: str, ref_start: int, ref_end: int,
                       cigartuples: Sequence[Tuple[int, int]], is_reverse: bool,
                       gap: int, length: int) -> Optional[str]:
    """Reference bases that sit upstream of a read's 5' end, in read sense.

    The 5' end is the first sequenced base, so a soft clip there moves it
    outward by the clip length. On a reverse-strand alignment, upstream is at
    higher coordinates and the result is reverse-complemented.

    Args:
        contig_seq: Uppercase sequence of the contig the read aligned to.
        ref_start: 0-based leftmost aligned reference position.
        ref_end: 0-based position one past the rightmost aligned base.
        cigartuples: The alignment's CIGAR as `(operation, length)` pairs.
        is_reverse: True when the read aligned to the reverse strand.
        gap: Bases between the returned window and the read's 5' end.
        length: Length of the window.

    Returns:
        The window, or None when it runs past either end of the contig.
    """
    if not is_reverse:
        clip = cigartuples[0][1] if cigartuples[0][0] == _SOFT_CLIP else 0
        end = ref_start - clip - gap
        start = end - length
    else:
        clip = cigartuples[-1][1] if cigartuples[-1][0] == _SOFT_CLIP else 0
        start = ref_end + clip + gap
        end = start + length
    if start < 0 or end > len(contig_seq):
        return None
    window = contig_seq[start:end]
    return window.translate(_COMPLEMENT)[::-1] if is_reverse else window


def chance_match_rate(umi_len: int, max_mismatch: int = MAX_UMI_MISMATCH) -> float:
    """Chance that a random UMI matches a given window within the tolerance.

    Args:
        umi_len: UMI length in bases.
        max_mismatch: Mismatches allowed.

    Returns:
        The probability under uniform, independent bases.
    """
    if umi_len <= 0:
        return 0.0
    ways = sum(comb(umi_len, k) * 3 ** k for k in range(min(max_mismatch, umi_len) + 1))
    return ways / 4 ** umi_len


def _within(a: str, b: str, max_mismatch: int) -> bool:
    """True when two equal-length strings differ at `max_mismatch` bases or fewer."""
    mismatches = 0
    for x, y in zip(a, b):
        if x != y:
            mismatches += 1
            if mismatches > max_mismatch:
                return False
    return True


class TemplatedUmiScan:
    """Counts molecules whose UMI matches the reference upstream of the read.

    Every counted alignment is tested, because a BAM doesn't say which
    alignments came from R1. `summary` then keeps the R1-derived ones when
    their length gives them away: `rebveal extract` cuts barcode, UMI and TSO
    off R1, so with equal R1 and R2 read lengths the recovered piece is that
    much shorter than the longest read. When no alignment has that length,
    every alignment is kept and the summary says so.

    Memory is one counter entry per read length plus one entry per matching
    molecule.

    Args:
        gap: Bases between the UMI and the recovered cDNA.
        max_mismatch: Mismatches allowed between UMI and reference.
    """

    def __init__(self, gap: int = TSO_SLOT_LEN,
                 max_mismatch: int = MAX_UMI_MISMATCH) -> None:
        self._gap = gap
        self._max_mismatch = max_mismatch
        self._seen_by_len: Counter = Counter()
        self._tested_by_len: Counter = Counter()
        self._prefix_lens: Counter = Counter()
        self._umi_lens: Counter = Counter()
        self._hits: Dict[Tuple[str, str], List[int]] = {}

    def add(self, barcode: str, umi: str, contig_seq: Optional[str],
            ref_start: int, ref_end: int,
            cigartuples: Sequence[Tuple[int, int]], is_reverse: bool,
            query_length: int) -> bool:
        """Test one counted alignment.

        Args:
            barcode: Cell barcode, without the GEM-well suffix.
            umi: The molecule's UMI.
            contig_seq: Sequence of the contig the read aligned to, or None
                when it wasn't loaded (the alignment is then not tested).
            ref_start: 0-based leftmost aligned reference position.
            ref_end: 0-based position one past the rightmost aligned base.
            cigartuples: The alignment's CIGAR.
            is_reverse: True for a reverse-strand alignment.
            query_length: Read length, soft clips included.

        Returns:
            True when the UMI matches the reference upstream of the read.
        """
        self._seen_by_len[query_length] += 1
        self._prefix_lens[len(barcode) + len(umi)] += 1
        if contig_seq is None or not umi:
            return False
        window = upstream_reference(contig_seq, ref_start, ref_end, cigartuples,
                                    is_reverse, self._gap, len(umi))
        if window is None:
            return False
        self._tested_by_len[query_length] += 1
        self._umi_lens[len(umi)] += 1
        if not _within(umi, window, self._max_mismatch):
            return False
        self._hits.setdefault((barcode, umi), []).append(query_length)
        return True

    def templated_molecules(self) -> Set[Tuple[str, str]]:
        """The `(barcode, UMI)` pairs `summary` counts as templated.

        Same R1-length filter `summary` applies, so the two never disagree.

        Returns:
            One pair per flagged molecule.
        """
        r1_len = self._r1_cdna_length()
        if r1_len is None:
            return set(self._hits)
        return {m for m, lens in self._hits.items() if r1_len in lens}

    def _r1_cdna_length(self) -> Optional[int]:
        """Read length of the R1-recovered alignments, or None if not seen."""
        if not self._seen_by_len:
            return None
        prefix = self._prefix_lens.most_common(1)[0][0] + self._gap
        candidate = max(self._seen_by_len) - prefix
        return candidate if self._seen_by_len.get(candidate) else None

    def summary(self, n_molecules: int) -> Dict[str, object]:
        """The per-library record for the pickle sidecar.

        Args:
            n_molecules: Distinct (barcode, UMI) molecules counted in the
                library, the denominator of the fraction.

        Returns:
            A JSON-ready dict. `n_templated_molecules` and
            `fraction_templated` are the headline numbers.
            `expected_by_chance` is how many tested alignments would match
            with random UMIs.
        """
        r1_len = self._r1_cdna_length()
        if r1_len is None:
            n_tested = sum(self._tested_by_len.values())
            hits = {m: lens for m, lens in self._hits.items()}
        else:
            n_tested = self._tested_by_len.get(r1_len, 0)
            hits = {m: [n for n in lens if n == r1_len]
                    for m, lens in self._hits.items()}
            hits = {m: lens for m, lens in hits.items() if lens}
        umi_len = self._umi_lens.most_common(1)[0][0] if self._umi_lens else 0
        n_hit = len(hits)
        return {
            "measured": bool(sum(self._tested_by_len.values())),
            "r1_derived_identified": r1_len is not None,
            "r1_cdna_length": r1_len,
            "umi_to_cdna_gap": self._gap,
            "max_umi_mismatch": self._max_mismatch,
            "n_alignments_tested": n_tested,
            "n_templated_alignments": sum(len(v) for v in hits.values()),
            "n_templated_molecules": n_hit,
            "n_molecules": n_molecules,
            "fraction_templated": (n_hit / n_molecules) if n_molecules else 0.0,
            "expected_by_chance": round(
                n_tested * chance_match_rate(umi_len, self._max_mismatch), 4),
        }


def collapse_templated(
    barcode_counts: Dict[str, Dict[str, Dict[str, int]]],
    templated: Collection[Tuple[str, str]],
) -> Tuple[Dict[str, Dict[str, Dict[str, int]]], List[Dict[str, object]]]:
    """Count a cell's templated UMIs of one gene as a single molecule.

    A templated UMI is the reference sequence at the read's position, so two
    reads that start at different sites of ONE transcript are recorded as two
    molecules. The molecule count is therefore not knowable, while the viral
    sequence itself is (these reads carry a full cDNA alignment). Collapsing
    each `(barcode, gene)` group of templated UMIs to one molecule states what
    the data supports, that at least one transcript of this gene was in this
    droplet, and nothing beyond it.

    Only groups of 2 or more collapse, which is also what protects the screen's
    chance hits: a real UMI matches the reference about once per thousand
    tested alignments, and such a hit lands twice in one cell and gene far
    more rarely still. A lone flagged molecule is left exactly as it was.

    The surviving UMI is the group's best supported one, ties broken by sort
    order, so the result does not depend on dict iteration order. Its read
    support is the MAX over the group, never the sum: the reads come from
    different positions, so adding them would let a group clear a read floor
    that no single molecule in it clears.

    Args:
        barcode_counts: `{barcode: {gene: {umi: n_fragments}}}`, not modified.
        templated: The `(barcode, umi)` pairs the scan flagged.

    Returns:
        The collapsed counts, and one record per group that collapsed.
    """
    flagged = set(templated)
    if not flagged:
        return barcode_counts, []
    out: Dict[str, Dict[str, Dict[str, int]]] = {}
    collapsed: List[Dict[str, object]] = []
    for bc, genes in barcode_counts.items():
        out[bc] = {}
        for gene, per_umi in genes.items():
            hits = sorted(u for u in per_umi if (bc, u) in flagged)
            if len(hits) < 2:
                out[bc][gene] = dict(per_umi)
                continue
            keep = max(hits, key=lambda u: (per_umi[u], u))
            support = max(per_umi[u] for u in hits)
            kept = {u: n for u, n in per_umi.items() if u not in set(hits)}
            kept[keep] = support
            out[bc][gene] = kept
            collapsed.append({
                "barcode": bc, "gene": gene, "umis": hits, "kept": keep,
                "n_removed": len(hits) - 1, "read_support": support,
            })
    return out, collapsed


def count_molecules(barcode_counts: Dict[str, Dict[str, Dict[str, int]]]) -> int:
    """Distinct (barcode, UMI) molecules in one threshold bin of a count dict.

    Args:
        barcode_counts: `{barcode: {gene: {umi: n_fragments}}}`.

    Returns:
        The number of molecules; one UMI under 2 genes of a cell counts once.
    """
    total = 0
    for genes in barcode_counts.values():
        umis: set = set()
        for per_umi in genes.values():
            umis.update(per_umi)
        total += len(umis)
    return total


def warn_if_templated(label: str, summary: Dict[str, object]) -> bool:
    """Log one warning line when a library has templated UMIs.

    Args:
        label: Name of the library or BAM, for the log line.
        summary: The dict `TemplatedUmiScan.summary` returned.

    Returns:
        True when a warning was logged.
    """
    n_hit = int(summary.get("n_templated_molecules", 0) or 0)
    if not n_hit:
        return False
    which = ("R1-derived alignment" if summary.get("r1_derived_identified")
             else "alignment (R1-derived reads could not be told apart)")
    logger.warning(
        "%s: %d of %d molecules (%.2f%%) have a UMI that matches the reference "
        "%d bases upstream of their %s; %s alignments expected by chance, %d "
        "seen. Those R1 reads hold transcript sequence where the UMI and TSO "
        "belong, so the UMI is set by position. Each cell's flagged UMIs of one "
        "gene are counted as a single molecule.",
        label, n_hit, summary.get("n_molecules", 0),
        100.0 * float(summary.get("fraction_templated", 0.0) or 0.0),
        summary.get("umi_to_cdna_gap"), which,
        summary.get("expected_by_chance"),
        summary.get("n_templated_alignments", 0))
    return True
