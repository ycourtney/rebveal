"""Resolve WHICH barcodes count as cells, and record why.

At an EBV+ prevalence of 1-30 per 10,000 B cells, the cell-calling step decides
the answer twice over: it sets the denominator of every rate, and it decides
which EBV-bearing barcodes are cells rather than ambient droplets. rebveal
previously had no opinion about it -- ``cli.py`` passed ``--soloCellFilter None``
and downstream rates inherited whatever barcode list was on disk.

TWO MEASURED FAILURES (2026-08-08 run)
--------------------------------------
**1. The aligner default under-calls.** STARsolo's ``CellRanger2.2 3000 0.99 10``
assumes 3,000 expected cells. Against a ~20K recovery target:

    LCL GEX          8,042 -> 23,632   (2.94x)
    primary-cell GEX 12,591 -> 32,527  (2.58x)
    Raji GEX         9,732 -> 12,204   (1.25x)

under ``EmptyDrops_CR``. A too-small denominator inflates the rate AND drops
real EBV+ cells into the "ambient" bin. Both errors, one cause.

**2. A capture-enriched library cannot call its own cells.** Enrichment strips
host mRNA, and EmptyDrops needs host signal to recognise a cell:

    hybrid capture   median   89 UMI/cell, called 11,949
    paired GEX       median 5,147 UMI/cell, called 32,527   (same emulsion)

100.0% of the capture library's cells were among the GEX cells. Detecting EBV in the
enriched library while taking the cell definition from its paired GEX recovered
about a third more EBV+ cells and roughly halved the reported rate.

WHY THE OVERLAP THRESHOLD IS LOW
--------------------------------
An earlier implementation refused to pair below 80% barcode overlap and thereby
rejected a pair at 78% that was known to come from the same emulsion. That reasoning was backwards: low overlap means the two libraries DISAGREE
about which droplets are cells, which is precisely when the enriched library's
own calls are least trustworthy. The threshold here only guards against pairing
genuinely different samples.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from enum import Enum
from pathlib import Path
from typing import Optional, Set

logger = logging.getLogger(__name__)

__all__ = [
    "CellDenominator",
    "DenominatorSource",
    "MIN_PAIRING_OVERLAP",
    "UNDER_CALL_RATIO",
    "UnderCallVerdict",
    "barcode_overlap",
    "load_barcodes",
    "looks_under_called",
    "resolve_denominator",
]

#: Ratio of (barcodes at or above the weakest called cell's UMI count) to
#: (cells actually called) above which the upstream run looks under-called.
#: 1.5 is deliberately loose -- EmptyDrops legitimately admits some barcodes
#: below a strict knee, so only a gross mismatch should fire.
UNDER_CALL_RATIO: float = 1.5

#: Below this fraction the two libraries are treated as different emulsions.
#: Deliberately permissive: it exists to catch mis-pairing, not disagreement.
MIN_PAIRING_OVERLAP: float = 0.30


class DenominatorSource(Enum):
    """Where the cell definition came from. Always reported with the rate."""

    #: Library's own called cells. Correct for poly-dT / whole-transcriptome.
    OWN = "own"
    #: Cells taken from a paired library of the same emulsion. Correct for
    #: capture-enriched libraries.
    PAIRED = "paired"
    #: Enriched library forced to use its own calls -- no usable partner. The
    #: denominator is too small and the rate is inflated. Never silently OK.
    OWN_ENRICHED_UNRELIABLE = "own_enriched_unreliable"


@dataclass(frozen=True)
class CellDenominator:
    """The set of barcodes that count as cells, plus its provenance.

    Attributes:
        barcodes: Called-cell barcodes.
        source: How this set was chosen.
        provenance: Human-readable justification, for logs and result tables.
        overlap: Barcode overlap with the paired library, when one was used.
    """

    barcodes: Set[str]
    source: DenominatorSource
    provenance: str
    overlap: Optional[float] = None

    @property
    def n_cells(self) -> int:
        return len(self.barcodes)

    @property
    def is_reliable(self) -> bool:
        """False when a rate computed from this must carry a caveat."""
        return self.source in (DenominatorSource.OWN, DenominatorSource.PAIRED)

    def rate_per_10k(self, n_positive: int) -> float:
        """EBV+ cells per 10,000 called cells.

        Raises:
            ValueError: If there are no called cells. A rate with an empty
                denominator is not a small number, it is undefined, and
                returning 0.0 or inf would both be read as a result.
        """
        if not self.barcodes:
            raise ValueError(
                "cannot compute a rate: no called cells in the denominator "
                f"({self.provenance})")
        return 10_000.0 * n_positive / len(self.barcodes)


def load_barcodes(path: Path) -> Set[str]:
    """Read a ``barcodes.tsv`` (optionally gzipped); first column only."""
    path = Path(path)
    opener = None
    if path.suffix == ".gz":
        import gzip
        opener = lambda p: gzip.open(p, "rt")   # noqa: E731
    else:
        opener = lambda p: p.open()             # noqa: E731
    try:
        with opener(path) as fh:
            out = set()
            for line in fh:
                bc = line.strip().split("\t")[0]
                if not bc:
                    continue
                # CellRanger emits `AAACCTGAGAAACCAT-1`; STARsolo emits it bare.
                # Pairing a rebveal-aligned TWIST library against a CellRanger
                # GEX run is the exact configuration this module exists for, and
                # without this the two score 0% overlap and the pair is rejected.
                # Same normalisation as _build_counts._norm / _build_pickle.
                out.add(bc[:-2] if bc.endswith("-1") else bc)
            return out
    except OSError as exc:
        logger.error("cannot read barcodes from %s: %s", path, exc)
        raise


def barcode_overlap(enriched: Path, paired: Path) -> float:
    """Fraction of the ENRICHED library's cells that are also paired cells.

    Directional on purpose. A capture library legitimately calls far fewer
    cells than its poly-dT partner (11,949 vs 32,527 in one real pair), so a
    symmetric measure would score a perfect pairing as a poor one -- 100% of that
    capture library's cells are GEX cells, but only 37% the reverse.
    """
    e = load_barcodes(enriched)
    if not e:
        # No information, NOT "different emulsions". An enriched library with
        # zero called cells is the strongest case for borrowing a denominator.
        raise ValueError(
            f"{enriched} lists no called cells, so overlap is undefined; "
            "an enriched library with no cells of its own is exactly when the "
            "paired denominator is needed, not when it should be rejected")
    p_bc = load_barcodes(paired)
    ov = len(e & p_bc) / len(e)
    if ov == 0.0 and p_bc:
        # Two real libraries share at least SOME barcodes. Zero means a format
        # mismatch (suffix, whitelist), and guessing changes every rate.
        raise ValueError(
            f"zero barcode overlap between {enriched} and {paired}: two real "
            "libraries always share some barcodes, so this is a format mismatch "
            "(-1 suffix, different whitelist), not a biological finding")
    return ov


def _raw_barcode_count(own: Path) -> Optional[int]:
    """Barcodes in the sibling ``raw/`` matrix, if the standard layout exists.

    CellRanger and STARsolo both write ``filtered/`` beside ``raw/``. When they
    do, the two counts are comparable and a large excess means the THRESHOLD,
    not the data, set the cell count.
    """
    for sib in (own.parent.parent / "raw" / own.name,
                own.parent.parent / "raw" / "barcodes.tsv.gz"):
        if sib.exists():
            try:
                return len(load_barcodes(sib))
            except OSError:
                return None
    return None


def resolve_denominator(own: Path, paired: Optional[Path],
                        is_enriched: bool,
                        min_overlap: float = MIN_PAIRING_OVERLAP) -> CellDenominator:
    """Choose the cell definition for one library and record why.

    Args:
        own: This library's called-cell barcode file.
        paired: Same-emulsion partner's barcode file, if one exists.
        is_enriched: True for capture-enriched (TWIST/EBVseq) libraries, which
            cannot call their own cells.
        min_overlap: Guard against pairing different samples.

    Returns:
        A :class:`CellDenominator`. Callers must surface ``provenance`` and must
        not report a rate from an unreliable one without saying so.
    """
    if not is_enriched:
        bc = load_barcodes(own)
        # W9: actually RUN the under-calling check rather than only documenting
        # it. A too-small denominator inflates the rate and drops real EBV+
        # cells into the ambient bin at the same time.
        raw_n = _raw_barcode_count(own)
        if raw_n and bc:
            verdict = looks_under_called(len(bc), raw_n)
            if verdict.under_called:
                logger.warning("%s: %s", own, verdict.detail)
                return CellDenominator(
                    barcodes=bc, source=DenominatorSource.OWN_ENRICHED_UNRELIABLE,
                    provenance=f"own called cells, but UNDER-CALLED: {verdict.detail}")
        return CellDenominator(
            barcodes=bc, source=DenominatorSource.OWN,
            provenance="own called cells (whole-transcriptome library)")

    if paired is None:
        bc = load_barcodes(own)
        logger.warning(
            "enriched library has no paired library: using its own %d called "
            "cells. Capture strips host mRNA, so this denominator is too small "
            "and any rate from it is INFLATED.", len(bc))
        return CellDenominator(
            barcodes=bc, source=DenominatorSource.OWN_ENRICHED_UNRELIABLE,
            provenance="own calls, NO paired library -- denominator too small, "
                       "rate inflated")

    try:
        ov = barcode_overlap(own, paired)
    except ValueError as exc:
        logger.error("cannot compare %s with %s: %s", own, paired, exc)
        raise
    if ov < min_overlap:
        bc = load_barcodes(own)
        logger.warning(
            "enriched library shares only %.0f%% of its barcodes with the "
            "proposed pair (min %.0f%%): treating them as different emulsions "
            "and falling back to its own calls.", 100 * ov, 100 * min_overlap)
        return CellDenominator(
            barcodes=bc, source=DenominatorSource.OWN_ENRICHED_UNRELIABLE,
            provenance=f"own calls; proposed pair rejected at {ov:.0%} overlap",
            overlap=ov)

    bc = load_barcodes(paired)
    logger.info("enriched library using PAIRED denominator: %d cells "
                "(%.0f%% barcode overlap)", len(bc), 100 * ov)
    return CellDenominator(
        barcodes=bc, source=DenominatorSource.PAIRED,
        provenance=f"paired library cells ({ov:.0%} barcode overlap); enriched "
                   "libraries cannot call their own cells",
        overlap=ov)


@dataclass(frozen=True)
class UnderCallVerdict:
    """Does the upstream cell calling look like it missed most of the cells?

    rebveal takes its cells from an EXTERNAL CellRanger/STARsolo run and cannot
    re-call them. What it CAN do is notice when that run's defaults clearly
    under-called, because the consequence is silent and double-edged: a small
    denominator inflates the rate, and the cells left out take their EBV+
    members with them into the "ambient" bin.
    """

    under_called: bool
    ratio: float
    detail: str


def looks_under_called(n_called: int, n_above_min_called_umi: int,
                       ratio_cut: float = UNDER_CALL_RATIO) -> UnderCallVerdict:
    """Compare cells called against barcodes that clear the same UMI bar.

    Args:
        n_called: Cells in the upstream filtered matrix.
        n_above_min_called_umi: Barcodes whose UMI count is at least that of the
            weakest called cell. If cell calling were consistent these should be
            similar; a large excess means the threshold, not the data, set the
            cell count.
        ratio_cut: Excess ratio above which to warn.

    Returns:
        An :class:`UnderCallVerdict`. Surface ``detail`` next to any rate.
    """
    if n_called <= 0:
        return UnderCallVerdict(
            True, float("inf"),
            "upstream run called ZERO cells; no rate can be computed from it")
    if n_above_min_called_umi < n_called:
        raise ValueError(
            f"{n_above_min_called_umi} barcodes above the weakest called cell's "
            f"UMI count is fewer than the {n_called} cells called, which is "
            "arithmetically impossible: the called set is a subset")
    ratio = n_above_min_called_umi / n_called
    if ratio < ratio_cut:
        return UnderCallVerdict(
            False, ratio,
            f"cell calling looks consistent ({n_called} called, "
            f"{n_above_min_called_umi} above the same UMI bar, {ratio:.2f}x)")
    return UnderCallVerdict(
        True, ratio,
        f"UNDER-CALLED: {n_above_min_called_umi} barcodes clear the weakest "
        f"called cell's UMI count but only {n_called} cells were called "
        f"({ratio:.2f}x). Re-call with EmptyDrops_CR "
        "(`STAR --runMode soloCellFiltering <raw>/ <out>/ "
        "--soloCellFilter EmptyDrops_CR`); measured examples: LCL1 "
        "8,042->23,632, a primary-cell GEX library 12,591->32,527. A too-small denominator "
        "inflates the rate AND discards real EBV+ cells as ambient.")
