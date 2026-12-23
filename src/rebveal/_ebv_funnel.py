"""Where did a library's EBV reads die? A bare "0 EBV+ cells" is unactionable.

Four libraries on the 2026-08-08 run all reported zero and meant four different
things. Only the funnel separates them:

    library            EBVrd  nonEBER  validCB   mol  mol>=2  CELLS  diagnosis
    library A          25871        0        0     0       0      0  EBER amplicon only
    library B          50387    14915        0     0       0      0  unbarcoded
    library C          27935     4654     4624     8       2      0  ambient, not cells
    library D       37071552 36644831 27853203  7550    5170   >100  infected cells

A has no EBV transcription at all beyond the amplicon. B has genuine EBV
sequence that never came from a barcoded cell. C has real molecules sitting in
empty droplets. Only D has infected cells. Collapsing all four to "0" throws
away the distinction between "this donor has no virus", "this library is
contaminated", "this is ambient" and "this assay failed".

The stages, each a strict subset of the last:

    EBV reads -> non-EBER -> valid CB+UB -> molecules -> >=2 reads -> in a cell
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from enum import Enum

logger = logging.getLogger(__name__)

__all__ = ["Funnel", "FunnelStage", "diagnose"]


class FunnelStage(Enum):
    """Which stage consumed the evidence, and therefore what the zero means."""

    #: Nothing aligned to EBV at all.
    NO_EBV_READS = "no_ebv_reads"
    #: Everything sits in the EBER window. EBER is a bulk amplicon carrying
    #: EBER1's own first 16 bp in the cell-barcode slot, so it is never
    #: single-cell evidence. The donor shows no EBV transcription.
    EBER_AMPLICON_ONLY = "eber_amplicon_only"
    #: Real EBV sequence outside EBER, but none of it carries a valid CB+UB.
    #: Free virus, amplicon, or index hopping -- not infected cells.
    UNBARCODED = "unbarcoded"
    #: Barcoded molecules exist but none clears the >=2-read support bar. At
    #: high saturation a single-read molecule is UMI error.
    SINGLETON_MOLECULES = "singleton_molecules"
    #: Molecules survive but sit in empty droplets. This is ambient EBV, and it
    #: is the per-library false-positive floor rather than a negative result.
    AMBIENT_NOT_CELLS = "ambient_not_cells"
    #: Evidence survives every stage: genuinely infected cells.
    INFECTED_CELLS = "infected_cells"


_MEANING = {
    FunnelStage.NO_EBV_READS:
        "no EBV reads aligned; check the index actually contains the EBV contigs",
    FunnelStage.EBER_AMPLICON_ONLY:
        "ALL EBV reads are EBER, which is a bulk amplicon and never single-cell "
        "evidence -- this donor shows no EBV transcription",
    FunnelStage.UNBARCODED:
        "genuine non-EBER EBV sequence present but NONE of it is barcoded -- "
        "free virus, amplicon or index hopping, not infected cells",
    FunnelStage.SINGLETON_MOLECULES:
        "molecules exist but none has >=2-read support -- sequenced too "
        "shallowly to distinguish real molecules from UMI error",
    FunnelStage.AMBIENT_NOT_CELLS:
        "molecules survive but all sit in empty droplets -- ambient EBV, i.e. "
        "this library's false-positive floor, not a negative result",
    FunnelStage.INFECTED_CELLS:
        "evidence survives every stage: infected cells",
}


@dataclass(frozen=True)
class Funnel:
    """Survivor counts at each stage.

    Read stages (``reads`` -> ``non_eber`` -> ``valid_cb``) are strict subsets.
    Molecule stages are NOT: many reads collapse into one molecule, and
    ``cells`` and ``mol_2plus`` are different units. What is enforced is the set
    of physically impossible relations.

    Raises:
        ValueError: If counts are negative or not monotonically non-increasing.
            A rise means a counting bug upstream, and silently reporting it
            would hide the very thing this class exists to expose.
    """

    reads: int
    non_eber: int
    valid_cb: int
    molecules: int
    mol_2plus: int
    cells: int
    #: Whether molecules were filtered at >=2-read support. `_pickle_compat`
    #: discards read counts entirely, so a caller run on that substrate calls
    #: cells over molecules that were never filtered -- and `cells <= mol_2plus`
    #: is then not a real invariant. Raising there silently nulled the funnel on
    #: a VALID library.
    read_support_counted: bool = True

    def __post_init__(self) -> None:
        for name, v in (("reads", self.reads), ("non_eber", self.non_eber),
                        ("valid_cb", self.valid_cb), ("molecules", self.molecules),
                        ("mol_2plus", self.mol_2plus), ("cells", self.cells)):
            if v < 0:
                raise ValueError(f"{name} must be >= 0, got {v}")

        # READ stages: each is a strict subset of the one before. Written out
        # rather than zipped over a slice, which silently checked the wrong
        # pairs if a stage was ever inserted.
        if self.non_eber > self.reads:
            raise ValueError(
                f"funnel is not monotonic: non_eber={self.non_eber} exceeds "
                f"reads={self.reads}; each stage must be a subset of the previous")
        if self.valid_cb > self.non_eber:
            raise ValueError(
                f"funnel is not monotonic: valid_cb={self.valid_cb} exceeds "
                f"non_eber={self.non_eber}; each stage must be a subset of the previous")

        # MOLECULE stages. `molecules` legitimately drops far below `valid_cb`
        # (many reads collapse into one molecule), so the relation is not a
        # subset -- but the two impossible directions must still be caught.
        if self.molecules > self.valid_cb:
            # No `if self.valid_cb and ...` guard: valid_cb == 0 with molecules
            # > 0 is the case that MOST needs catching, and the old truthiness
            # test exempted it, labelling a broken count as UNBARCODED.
            raise ValueError(
                f"impossible funnel: {self.molecules} molecules from "
                f"{self.valid_cb} barcoded reads -- a molecule requires a CB+UB, "
                "so this is an upstream counting bug, not a biological result")
        if self.valid_cb > 0 and self.molecules == 0:
            raise ValueError(
                f"impossible funnel: {self.valid_cb} barcoded reads but 0 "
                "molecules -- barcoded reads collapse into at least one molecule")
        if self.mol_2plus > self.molecules:
            raise ValueError(
                f"funnel is not monotonic: mol_2plus={self.mol_2plus} exceeds "
                f"molecules={self.molecules}")
        if self.read_support_counted and self.cells > self.mol_2plus:
            raise ValueError(
                f"cells={self.cells} exceeds surviving molecules="
                f"{self.mol_2plus}: with >=2-read support counted, each called "
                "cell needs at least one surviving molecule")
        if not self.read_support_counted and self.cells > self.molecules:
            raise ValueError(
                f"cells={self.cells} exceeds molecules={self.molecules}")

    @property
    def stage(self) -> "FunnelStage":
        return diagnose(self)

    @property
    def report(self) -> str:
        """One line: the numbers, the verdict LABEL, and what it means.

        The label is included so the diagnosis is greppable in a log and
        joinable in a results table, not only readable by a human.
        """
        stage = self.stage
        return (f"{self.reads:,} EBV reads -> {self.non_eber:,} non-EBER -> "
                f"{self.valid_cb:,} barcoded -> {self.molecules:,} molecules -> "
                f"{self.mol_2plus:,} with >=2 reads -> {self.cells:,} cells | "
                f"[{stage.value}] {_MEANING[stage]}")


def diagnose(funnel: Funnel) -> FunnelStage:
    """Identify the stage that consumed the evidence.

    Returns the FIRST stage at which the count reaches zero, because that is
    the one that determines what the result means. A library that dies at
    ``non_eber`` is a different finding from one that dies at ``cells``.
    """
    if funnel.cells > 0:
        return FunnelStage.INFECTED_CELLS
    if funnel.reads == 0:
        return FunnelStage.NO_EBV_READS
    if funnel.non_eber == 0:
        return FunnelStage.EBER_AMPLICON_ONLY
    if funnel.valid_cb == 0:
        return FunnelStage.UNBARCODED
    if funnel.mol_2plus == 0:
        return FunnelStage.SINGLETON_MOLECULES
    return FunnelStage.AMBIENT_NOT_CELLS
