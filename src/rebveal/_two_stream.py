"""Two-stream EBV molecule table: GEX plus any enrichment arms, deduplicated.

WHY THIS EXISTS
---------------
Running one arm alone loses real cells. Measured on one two-arm
cohort:

  * Cross-arm molecule overlap is 0.7% (5 of 718). The 2.3 protocol split sends
    long cDNA to GEX and the short amplicon fraction to EBER, so a molecule
    lands in one library or the other. The arms are complementary by
    construction, not redundant -- the union is 718 molecules where the better
    single arm gives 448.
  * The EBER arm's every call rested on EBER1 alone (246 of 251 molecules), and
    its splice tier is structurally inert because EBERs are non-spliced Pol III
    transcripts. GEX carries polyadenylated spliced EBV transcripts, so splice
    evidence only exists there.

DESIGN
------
The combination rule is a REPORTING choice, not a pipeline choice. This module
emits one row per distinct (cell_barcode, UMI) carrying a set of the arms that
saw it, so pooled / corroborated / single-arm are all queries against the same
table rather than separate runs. That also means a third arm (TWIST on cDNA)
is another bit, not a redesign.

Both arms share the RT reaction -- EBVseq primers are spiked at RT -- so a
(barcode, UMI) is the SAME physical molecule in both libraries and MUST be
deduplicated across arms. Counting it once per arm double-counts.
"""
from __future__ import annotations

import collections
import logging
from dataclasses import dataclass, field
from typing import Dict, FrozenSet, Iterable, List, Optional, Sequence, Set, Tuple

logger = logging.getLogger(__name__)

#: Arms whose molecules share a UMI space and may be pooled. TWIST on genomic
#: DNA or saliva is NOT here: it has no cell barcodes and is sample-level
#: evidence, a categorically different object that must not enter this table.
POOLABLE_ARMS: Tuple[str, ...] = ("gex", "eber", "twist_cdna")


@dataclass(frozen=True)
class Molecule:
    """One physical molecule, with the arms that observed it."""

    barcode: str
    umi: str
    arms: FrozenSet[str]
    reads: Dict[str, int] = field(default_factory=dict)
    genes: FrozenSet[str] = frozenset()

    @property
    def n_arms(self) -> int:
        return len(self.arms)

    @property
    def corroborated(self) -> bool:
        """Seen in more than one arm -- the same molecule through two chemistries.

        Near-impossible for UMI error to produce, since the error would have to
        occur identically in both libraries. Rare in practice (0.7%), so this is
        a quality signal rather than a primary tier.
        """
        return len(self.arms) > 1

    @property
    def total_reads(self) -> int:
        return sum(self.reads.values())


def merge_arms(
    per_arm: Dict[str, Dict[Tuple[str, str], Tuple[int, FrozenSet[str]]]],
) -> List[Molecule]:
    """Deduplicate molecules across arms.

    Args:
        per_arm: `{arm_name: {(barcode, umi): (read_count, gene_names)}}`. Each
            arm's map must ALREADY have that arm's own filters applied (mask,
            read floor, contig allowlist) -- this function does not re-filter.

    Raises:
        ValueError: An arm is not in `POOLABLE_ARMS`. Pooling a substrate that
            does not share the UMI space is a category error, not a warning.

    Returns:
        One `Molecule` per distinct (barcode, umi), carrying every arm that saw
        it. Read counts are kept per arm rather than summed, so a caller can
        still apply an arm-specific floor afterwards.
    """
    for arm in per_arm:
        if arm not in POOLABLE_ARMS:
            raise ValueError(
                f"arm {arm!r} is not poolable (expected one of {list(POOLABLE_ARMS)}). "
                "Arms that do not share a cell-barcode/UMI space -- TWIST on gDNA "
                "or saliva -- are sample-level evidence and must not be merged "
                "into a per-cell molecule table."
            )
    arms_by_key: Dict[Tuple[str, str], Set[str]] = collections.defaultdict(set)
    reads_by_key: Dict[Tuple[str, str], Dict[str, int]] = collections.defaultdict(dict)
    genes_by_key: Dict[Tuple[str, str], Set[str]] = collections.defaultdict(set)
    for arm, table in per_arm.items():
        for key, (n_reads, genes) in table.items():
            arms_by_key[key].add(arm)
            reads_by_key[key][arm] = int(n_reads)
            genes_by_key[key].update(genes or ())
    out = [
        Molecule(barcode=bc, umi=umi, arms=frozenset(arms_by_key[(bc, umi)]),
                 reads=dict(reads_by_key[(bc, umi)]),
                 genes=frozenset(genes_by_key[(bc, umi)]))
        for (bc, umi) in arms_by_key
    ]
    out.sort(key=lambda m: (m.barcode, m.umi))
    return out


def per_cell(molecules: Iterable[Molecule]) -> Dict[str, Dict]:
    """Collapse molecules to per-cell evidence, keeping every rung available.

    Returns a dict per barcode with the pooled count, the per-arm counts, the
    corroborated count and the gene set -- so the reporting choice stays open.
    """
    cells: Dict[str, Dict] = {}
    for m in molecules:
        c = cells.setdefault(m.barcode, {
            "molecules": 0, "corroborated": 0,
            "by_arm": collections.Counter(), "genes": set(), "arms": set(),
        })
        c["molecules"] += 1
        if m.corroborated:
            c["corroborated"] += 1
        for a in m.arms:
            c["by_arm"][a] += 1
        c["arms"].update(m.arms)
        c["genes"].update(m.genes)
    for c in cells.values():
        c["by_arm"] = dict(c["by_arm"])
        c["genes"] = sorted(c["genes"])
        c["arms"] = sorted(c["arms"])
        c["n_genes"] = len(c["genes"])
    return cells


def arm_summary(molecules: Sequence[Molecule]) -> Dict[str, object]:
    """Counts that must travel with any pooled number.

    `overlap_fraction` is the diagnostic: near zero means the arms are
    complementary and pooling is the win; high means they are redundant and
    pooling adds little over either alone.
    """
    total = len(molecules)
    by_arm = collections.Counter()
    only = collections.Counter()
    corroborated = 0
    for m in molecules:
        for a in m.arms:
            by_arm[a] += 1
        if m.corroborated:
            corroborated += 1
        elif m.arms:
            only[next(iter(m.arms))] += 1
    return {
        "molecules_pooled": total,
        "molecules_by_arm": dict(by_arm),
        "molecules_unique_to_arm": dict(only),
        "molecules_corroborated": corroborated,
        "overlap_fraction": (corroborated / total) if total else 0.0,
    }
