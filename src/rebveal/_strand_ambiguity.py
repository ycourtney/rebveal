"""Strand as three states, and annotation ambiguity as a first-class outcome.

THE DEFECT THIS FIXES
---------------------
`strand_filter` had two useful values and one overloaded one. `"unstranded"`
meant BOTH "this library genuinely carries no strand information" AND "the
probe could not tell", and in either case a read overlapping an
antisense-annotated pair was credited to BOTH genes.

Measured consequence on one enriched library: BALF3 (lytic, minus) scored 25 molecules and
BARF0 (BART-region latency, plus) scored 23 -- from the SAME molecules, because
BARF0 (159,579-160,994) sits entirely inside BALF3 (159,309-161,366) on the
opposite strand. The same holds for A73 inside BALF4 and RPMS1 inside BALF5.
Read as biology that is "a substantial lytic programme". Reading the splice
motifs directly gave 13 GT..AG and 0 CT..AC -- every canonical junction is
plus-strand, i.e. the latency side. Crediting both genes was wrong twice.

THE RULE
--------
An ambiguity that cannot be resolved is REPRESENTED, never guessed. A molecule
in an antisense-overlapping window whose strand is indeterminate is labelled
ambiguous and reported separately. The worst case then is a molecule labelled
"ambiguous BALF3/BARF0", which is true; the worst case before was BALF3:25 read
as a lytic programme, which is false twice.
"""
from __future__ import annotations

import collections
import logging
from typing import Dict, FrozenSet, Iterable, List, Optional, Sequence, Set, Tuple

logger = logging.getLogger(__name__)

SENSE = "sense"
ANTISENSE = "antisense"
#: The probe ran and could not determine a convention. NOT the same as a
#: library that genuinely has none -- that is `UNSTRANDED`, declared by the
#: operator, never inferred.
INDETERMINATE = "indeterminate"
UNSTRANDED = "unstranded"

STRAND_STATES = (SENSE, ANTISENSE, INDETERMINATE, UNSTRANDED)

#: Purity outside this band is a real measurement; inside it the probe cannot
#: distinguish a stranded library from an unstranded one. The LC runs measured
#: 0.489 and 0.496 -- squarely inside -- and were silently called "unstranded".
INDETERMINATE_BAND: Tuple[float, float] = (0.35, 0.65)


def classify_strand(purity: Optional[float], n_obs: int,
                    min_obs: int = 100) -> str:
    """Turn a measured antisense fraction into a strand state.

    Args:
        purity: Fraction of reads antisense to their gene, or None if unmeasured.
        n_obs: Observations behind it. Too few is indeterminate, not unstranded.
        min_obs: Below this the measurement carries no weight.

    Returns:
        One of `STRAND_STATES`. Never `UNSTRANDED` -- that value exists only for
        an operator to declare, because "I could not tell" and "there is nothing
        to tell" are different claims and only one of them is measurable.
    """
    if purity is None or n_obs < min_obs:
        return INDETERMINATE
    lo, hi = INDETERMINATE_BAND
    if purity >= hi:
        return ANTISENSE
    if purity <= lo:
        return SENSE
    return INDETERMINATE


def antisense_overlap_pairs(
    intervals: Iterable[Tuple[int, int, str, str, str]],
) -> Dict[str, FrozenSet[str]]:
    """Gene -> the genes that overlap it on the OPPOSITE strand.

    A property of the annotation, computed once. On the rescue build this
    yields BALF3<->BARF0, BALF4<->A73, BALF5<->RPMS1 -- the pairs that cannot be
    told apart by coordinate alone.

    Args:
        intervals: `(start, end, gene, contig, strand)` exon tuples.

    Returns:
        `{gene: frozenset(opposite-strand genes it overlaps)}`, omitting genes
        with no such partner.
    """
    by_contig: Dict[str, List[Tuple[int, int, str, str]]] = collections.defaultdict(list)
    for iv in intervals:
        if len(iv) < 5:
            continue
        s, e, g, c, st = iv[:5]
        by_contig[c].append((int(s), int(e), str(g), str(st)))
    out: Dict[str, Set[str]] = collections.defaultdict(set)
    for _c, ivs in by_contig.items():
        ivs.sort()
        for i, (s1, e1, g1, st1) in enumerate(ivs):
            for (s2, e2, g2, st2) in ivs[i + 1:]:
                if s2 >= e1:
                    break
                if g1 != g2 and st1 != st2 and s2 < e1 and s1 < e2:
                    out[g1].add(g2)
                    out[g2].add(g1)
    return {g: frozenset(v) for g, v in out.items() if v}


def resolve_assignment(
    candidate_genes: Sequence[Tuple[str, str]],
    tx_strand: Optional[str],
    overlaps: Dict[str, FrozenSet[str]],
) -> Tuple[FrozenSet[str], FrozenSet[str]]:
    """Assign a read to genes, separating the resolved from the ambiguous.

    Args:
        candidate_genes: `(gene_name, gene_strand)` for every gene the read
            overlaps by coordinate.
        tx_strand: `"+"`, `"-"`, or None when strand could not be determined.
        overlaps: From `antisense_overlap_pairs`.

    Returns:
        `(assigned, ambiguous)`. When `tx_strand` is known the read goes to the
        matching-strand genes only. When it is None, any gene with an
        antisense partner ALSO present among the candidates is ambiguous and is
        NOT counted toward either -- that is the whole point.
    """
    names = {g for g, _ in candidate_genes}
    if tx_strand in ("+", "-"):
        return frozenset(g for g, st in candidate_genes if st == tx_strand), frozenset()
    ambiguous = {g for g in names if overlaps.get(g, frozenset()) & names}
    return frozenset(names - ambiguous), frozenset(ambiguous)


def summarise(n_assigned: int, n_ambiguous: int, state: str) -> Dict[str, object]:
    """Numbers that must travel with any per-gene count."""
    total = n_assigned + n_ambiguous
    return {
        "strand_state": state,
        "molecules_assigned": n_assigned,
        "molecules_strand_ambiguous": n_ambiguous,
        "ambiguous_fraction": (n_ambiguous / total) if total else 0.0,
        "note": (
            "strand could not be determined; molecules in antisense-overlapping "
            "windows are reported as ambiguous rather than credited to both genes"
            if state == INDETERMINATE else ""
        ),
    }
