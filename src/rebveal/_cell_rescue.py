"""Rescue real cells that CellRanger's filtered list drops.

WHY THIS EXISTS
---------------
One real barcode carried 21 EBV molecules pooled across arms --
which would rank it among the top EBV+ cells in that sample -- with 16,003 GEX
UMI, 3,665 genes detected, B markers present (MS4A1/CD79A/CD79B/CD19/IGHM
summing to 75) and zero T/myeloid markers. It is unambiguously a B cell.

CellRanger excluded it because it carries 118,411 Antibody Capture UMI and was
called an ADT aggregate. A cell-surface-protein artefact therefore removed a
real EBV+ B cell from the analysis -- and worse, the excluded barcode then sat
in the ambient reference used to judge the cells that survived, so the same
molecule both vanished from the numerator and raised the bar for everyone else.

An audit of every barcode discarded this way across 13 samples found exactly one
real cell and roughly 103 single-molecule ambient droplets, so the rule below is
deliberately strict: it is meant to recover that one case without readmitting
ambient.

THIS IS A CELL-DEFINITION CHANGE, NOT A CALLING CHANGE. Rescued barcodes enter
the denominator and become eligible for calling; they are also REMOVED from the
ambient reference, which is the half that is easy to forget.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set

logger = logging.getLogger(__name__)

#: Markers that must be present for a rescued barcode to count as a B cell.
B_MARKERS: Sequence[str] = ("MS4A1", "CD79A", "CD79B", "CD19", "IGHM", "IGHD")

#: Markers whose presence disqualifies it. A barcode carrying both B and T
#: signal is a doublet, and a doublet is not a cell you want in a rate.
NOT_B_MARKERS: Sequence[str] = ("CD3E", "CD3D", "CD14", "LYZ", "NKG7", "GNLY")


@dataclass(frozen=True)
class RescueThresholds:
    """Strict by construction. Measured basis for each value:

    `min_gex_umi` / `min_genes`: the rescued cell has 16,003 UMI and 3,665
    genes; the discarded ambient droplets in the same audit had 2-62 UMI. Any
    cut between those separates them, so these sit far above the ambient cloud
    rather than near the boundary.

    `min_b_marker_umi`: 1 is enough BECAUSE `NOT_B_MARKERS` must be zero -- the
    pair of conditions is what carries the specificity, not either alone.
    """

    min_gex_umi: int = 1000
    min_genes: int = 500
    min_b_marker_umi: int = 1
    max_not_b_umi: int = 0


@dataclass(frozen=True)
class RescueVerdict:
    barcode: str
    rescued: bool
    reason: str
    gex_umi: int
    n_genes: int
    b_marker_umi: int
    not_b_umi: int


def judge_barcode(
    barcode: str,
    counts: Mapping[str, int],
    gex_umi: int,
    n_genes: int,
    thresholds: RescueThresholds = RescueThresholds(),
) -> RescueVerdict:
    """Decide whether one dropped barcode is a real B cell.

    Args:
        barcode: The bare 16 bp barcode.
        counts: Gene name -> UMI, from the RAW matrix (the filtered matrix does
            not contain dropped barcodes, which is the whole point).
        gex_umi: Total Gene Expression UMI for the barcode.
        n_genes: Genes detected.
        thresholds: See `RescueThresholds`.

    Returns:
        A `RescueVerdict` carrying the reason either way, so a rescue is
        auditable rather than a silent change to the denominator.
    """
    b = sum(int(counts.get(m, 0)) for m in B_MARKERS)
    nb = sum(int(counts.get(m, 0)) for m in NOT_B_MARKERS)
    if gex_umi < thresholds.min_gex_umi:
        r = f"gex_umi {gex_umi} < {thresholds.min_gex_umi}"
    elif n_genes < thresholds.min_genes:
        r = f"n_genes {n_genes} < {thresholds.min_genes}"
    elif nb > thresholds.max_not_b_umi:
        r = f"non-B markers present ({nb} UMI) -- possible doublet"
    elif b < thresholds.min_b_marker_umi:
        r = "no B-cell markers detected"
    else:
        return RescueVerdict(barcode, True,
                             f"real B cell: {gex_umi} UMI, {n_genes} genes, "
                             f"B markers {b}, non-B {nb}", gex_umi, n_genes, b, nb)
    return RescueVerdict(barcode, False, r, gex_umi, n_genes, b, nb)


def rescue(
    candidates: Iterable[str],
    matrix_lookup,
    thresholds: RescueThresholds = RescueThresholds(),
) -> Dict[str, RescueVerdict]:
    """Judge every candidate barcode. `matrix_lookup(bc) -> (counts, umi, genes)`.

    Only barcodes that CARRY EBV EVIDENCE should be passed in. Rescuing the
    whole raw matrix would readmit tens of thousands of empty droplets and
    change the denominator far more than the numerator.
    """
    out: Dict[str, RescueVerdict] = {}
    for bc in candidates:
        got = matrix_lookup(bc)
        if got is None:
            out[bc] = RescueVerdict(bc, False, "not in raw matrix", 0, 0, 0, 0)
            continue
        counts, gex_umi, n_genes = got
        out[bc] = judge_barcode(bc, counts, gex_umi, n_genes, thresholds)
    n = sum(1 for v in out.values() if v.rescued)
    if n:
        logger.warning(
            "cell rescue: %d barcode(s) readmitted as real B cells that "
            "CellRanger dropped. They enter the denominator AND must be removed "
            "from the ambient reference: %s",
            n, ", ".join(sorted(b for b, v in out.items() if v.rescued)))
    return out
