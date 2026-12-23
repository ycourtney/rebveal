"""Decide the EBER policy from the data, per library.

WHY THIS MODULE EXISTS
----------------------
EBER is either the single best per-cell EBV marker or pure noise, and which one
depends entirely on how the library was made. A fixed global default is wrong for
half the estate whichever value it takes.

In TWIST / EBVseq panel libraries EBER reads are a BULK AMPLICON. They carry
EBER1's own first 16 bp where the cell barcode belongs, so 0.000-0.001% are
genuinely barcoded. They were never single-cell evidence and including them
manufactures calls.

In plain 5' GEX they are genuine. Verified on Younis 2025 realigned on correct
substrate:

    sample         EBER barcodes   reads/molecule   top-barcode share
    SRR35978539              127              1.0                9.6%
    SRR35978549              236              8.0                5.9%

Hundreds of distinct barcodes, ~1 read per molecule, no barcode dominating.

WHAT GETTING IT WRONG COSTS
---------------------------
Applying the TWIST rule to Younis took its EBV+ B-cell rate from 23.19 per 10K
to 0.43 per 10K -- from inside the 1-30/10K biological expectation to an
apparent detection failure. EBERs are ~10^6-10^7 copies per infected cell, which
is why EBER-ISH is the histology gold standard, and in latency 0/I they are
much of what a cell transcribes at all.

THE ASYMMETRY THAT SETS THE DEFAULT
-----------------------------------
The two errors are not equally bad. Wrongly INCLUDING an amplicon inflates a
rate visibly and is caught by an ambient comparison. Wrongly EXCLUDING genuine
EBER silently deletes the signal and looks like clean biology. So when the
evidence is ambiguous this returns UNKNOWN and a conservative policy, and says
so loudly rather than picking.
"""

from __future__ import annotations

import logging
import statistics
from dataclasses import dataclass
from typing import Dict, Mapping, Optional

logger = logging.getLogger(__name__)

__all__ = [
    "EberVerdict",
    "detect_eber_amplicon",
    "MIN_BARCODES_TO_JUDGE",
    "AMPLICON_TOP_SHARE",
    "AMPLICON_READS_PER_MOLECULE",
]

#: Below this many EBER-carrying barcodes the shape is uninformative: a shallow
#: but genuine sample looks identical to an amplicon. Return UNKNOWN instead.
MIN_BARCODES_TO_JUDGE: int = 20

#: A single barcode holding this share of all EBER molecules is the amplicon
#: signature -- one template amplified, not a population of cells.
AMPLICON_TOP_SHARE: float = 0.50

#: Reads per molecule this high, TOGETHER with concentration, means amplified.
#: Depth alone must not condemn: a deeply-sequenced GEX library legitimately
#: reaches tens of reads per molecule across thousands of barcodes.
AMPLICON_READS_PER_MOLECULE: float = 100.0

#: Barcodes that are not real cell barcodes at all. The TWIST amplicon put
#: EBER1's own sequence here; STARsolo writes "-" when nothing corrects.
_INVALID_BARCODES = {"-", "", "N" * 16}


@dataclass(frozen=True)
class EberVerdict:
    """Why a policy was chosen, not just which one.

    Attributes:
        is_amplicon: True, False, or None when the data cannot decide.
        policy: ``"exclude"`` or ``"include"``, ready to hand to the caller.
        n_barcodes: Distinct barcodes carrying any EBER molecule.
        median_reads_per_molecule: Amplification proxy.
        top_barcode_share: Share of EBER molecules on the busiest barcode.
        reason: Human-readable justification, for the run log.
    """

    is_amplicon: Optional[bool]
    policy: str
    n_barcodes: int
    median_reads_per_molecule: float
    top_barcode_share: float
    reason: str


def detect_eber_amplicon(
    eber_by_barcode: Mapping[str, Mapping[str, int]],
    min_barcodes: int = MIN_BARCODES_TO_JUDGE,
    top_share_cut: float = AMPLICON_TOP_SHARE,
    reads_cut: float = AMPLICON_READS_PER_MOLECULE,
) -> EberVerdict:
    """Judge whether this library's EBER signal is a bulk amplicon.

    Args:
        eber_by_barcode: ``{barcode: {umi: read_count}}`` for EBER genes only.
        min_barcodes: Below this, return UNKNOWN rather than guess.
        top_share_cut: Busiest-barcode share that indicates amplification.
        reads_cut: Reads per molecule that, WITH concentration, indicates it.

    Returns:
        An :class:`EberVerdict`. ``policy`` is safe to use directly; on UNKNOWN
        it is ``"exclude"``, which is conservative but must be surfaced because
        a wrong exclusion is the silent failure.
    """
    per_bc: Dict[str, int] = {}
    reads: list = []
    invalid_molecules = 0
    for bc, umis in eber_by_barcode.items():
        n = len(umis)
        if not n:
            continue
        per_bc[bc] = n
        reads.extend(umis.values())
        if bc in _INVALID_BARCODES:
            invalid_molecules += n

    total = sum(per_bc.values())
    if not total:
        return EberVerdict(None, "exclude", 0, 0.0, 0.0,
                           "no EBER molecules; policy unknown, defaulting to exclude")

    n_bc = len(per_bc)
    median_reads = float(statistics.median(reads))
    top_share = max(per_bc.values()) / total

    # An invalid barcode carrying real mass is decisive on its own: that is
    # sequence in the barcode slot, which no genuine cell produces.
    invalid_share = invalid_molecules / total
    if invalid_share >= 0.5:
        return EberVerdict(
            True, "exclude", n_bc, median_reads, top_share,
            f"{invalid_share:.0%} of EBER molecules sit on an INVALID barcode "
            f"-- bulk amplicon, never single-cell evidence")

    if n_bc < min_barcodes:
        return EberVerdict(
            None, "exclude", n_bc, median_reads, top_share,
            f"only {n_bc} EBER-carrying barcode(s): too few to tell a shallow "
            f"genuine signal from an amplicon (unknown). Excluding is the safe "
            f"default, but this SILENTLY drops signal if it is real -- set "
            f"--eber-policy explicitly if you know the chemistry")

    # Concentration is the real discriminator. Depth alone is not: a deeply
    # sequenced GEX library reaches high reads/molecule across many barcodes.
    if top_share >= top_share_cut:
        return EberVerdict(
            True, "exclude", n_bc, median_reads, top_share,
            f"one barcode holds {top_share:.0%} of EBER molecules across "
            f"{n_bc} barcodes -- amplified template, not a cell population")

    if median_reads >= reads_cut and top_share >= top_share_cut / 2:
        return EberVerdict(
            True, "exclude", n_bc, median_reads, top_share,
            f"median {median_reads:.0f} reads/molecule AND {top_share:.0%} on one "
            f"barcode -- amplified")

    return EberVerdict(
        False, "include", n_bc, median_reads, top_share,
        f"EBER spread over {n_bc} barcodes, median {median_reads:.0f} reads/molecule, "
        f"top barcode only {top_share:.0%} -- genuine per-cell signal, include it")
