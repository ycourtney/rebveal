"""The `eber_candidate` tier: B cells holding EBER below the calling floor.

A B cell is only tested when it holds at least `MIN_LATENCY_UMI` (2) molecules
on the latency panel, so an infected cell captured with 1 latency molecule is
never called. EBER1/EBER2 are the most abundant EBV RNAs in a latently
infected cell, and quiet latency (0/I) transcribes little else. This module
decides which of those untested cells get `call = eber_candidate` in
`ebv_positive_cells.csv` in place of `evidence_only`.

A candidate is UNCONFIRMED. It was never tested against ambient, it is in no
FDR family, and it is not counted as EBV+. A single ambient EBER molecule in a
real B cell looks exactly like it.

Everything here is pure: `_call_internal` gathers the facts and wires the
result in. Nothing in this module can change which cells are called.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Iterable, Mapping, Optional, Tuple

from rebveal._extract import TSO_SEQ

__all__ = [
    "EBER_GENES", "TSO_SHARED_BASES", "HOMOPOLYMER_RUN", "MIN_CANDIDATE_READS",
    "EberMolecules", "umi_screen", "collect_eber_molecules", "is_eber_candidate",
    "candidate_why", "rejected_why", "tier_off_reason", "setting_enabled",
]

#: The genes whose molecules can make a candidate.
EBER_GENES: Tuple[str, ...] = ("EBER1", "EBER2")
#: A UMI sharing this many contiguous bases with the TSO is a TSO fragment.
TSO_SHARED_BASES: int = 8
#: A UMI with a single-base run this long is low-complexity.
HOMOPOLYMER_RUN: int = 6
#: A candidate molecule needs this many read pairs even at
#: `min_reads_per_umi: 1`. The R2 read and the R1 cDNA of one pair count once.
MIN_CANDIDATE_READS: int = 2

_TSO_KMERS = frozenset(TSO_SEQ[i:i + TSO_SHARED_BASES]
                       for i in range(len(TSO_SEQ) - TSO_SHARED_BASES + 1))
_Key = Tuple[str, Any, str]


def umi_screen(umi: object) -> Optional[str]:
    """Why a UMI cannot support a candidate, or None when it passes.

    Args:
        umi: The UMI as stored in the counts pickle.
    """
    seq = str(umi).upper()
    if not seq or set(seq) - set("ACGT"):
        return "holds a base outside ACGT"
    if any(base * HOMOPOLYMER_RUN in seq for base in "ACGT"):
        return f"has a homopolymer run of {HOMOPOLYMER_RUN} or more"
    for i in range(len(seq) - TSO_SHARED_BASES + 1):
        if seq[i:i + TSO_SHARED_BASES] in _TSO_KMERS:
            return (f"shares {TSO_SHARED_BASES} or more bases with the 10x "
                    f"template-switch oligo {TSO_SEQ}")
    return None


@dataclass(frozen=True)
class EberMolecules:
    """One barcode's EBER molecules at or above the read floor.

    Attributes:
        n_pass: Distinct molecules that pass the UMI screen.
        genes: The EBER genes those molecules are on, sorted.
        best_reads: Most read pairs behind any passing molecule (0 if none).
        rejected: `(umi, reason)` for each molecule the screen rejected.
    """

    n_pass: int = 0
    genes: Tuple[str, ...] = ()
    best_reads: int = 0
    rejected: Tuple[Tuple[str, str], ...] = ()


def _summarise(gene_map: Mapping[str, Any], min_reads: int,
               gene_name_map: Mapping[str, str],
               genes: Iterable[str]) -> Optional[EberMolecules]:
    """EBER molecules of one barcode, or None when it holds none."""
    reads: Dict[str, int] = {}
    genes_of: Dict[str, set] = {}
    elsewhere: Dict[str, set] = {}
    for raw_gene, umi_counts in gene_map.items():
        gene = gene_name_map.get(raw_gene, raw_gene)
        if not isinstance(umi_counts, dict):
            continue
        if gene not in EBER_GENES:
            for umi in umi_counts:
                elsewhere.setdefault(str(umi), set()).add(gene)
        if gene not in genes:
            continue
        for umi, count in umi_counts.items():
            if not isinstance(count, (int, float)) or count < min_reads:
                continue
            reads[str(umi)] = max(reads.get(str(umi), 0), int(count))
            genes_of.setdefault(str(umi), set()).add(gene)
    if not reads:
        return None
    reasons = {umi: umi_screen(umi) for umi in reads}
    for umi in reads:
        if reasons[umi] is None and umi in elsewhere:
            reasons[umi] = (f"is also assigned to {'+'.join(sorted(elsewhere[umi]))}"
                            ", so it is one ambiguously placed molecule")
    passing = sorted(u for u, why in reasons.items() if why is None)
    return EberMolecules(
        n_pass=len(passing),
        genes=tuple(sorted({g for u in passing for g in genes_of[u]})),
        best_reads=max((reads[u] for u in passing), default=0),
        rejected=tuple(sorted((u, str(why)) for u, why in reasons.items()
                              if why is not None)),
    )


def collect_eber_molecules(
    raw: Optional[Mapping[str, Any]],
    min_reads: int = 1,
    gene_name_map: Optional[Mapping[str, str]] = None,
    key_map: Optional[Mapping[str, str]] = None,
    genes: Iterable[str] = EBER_GENES,
) -> Dict[_Key, EberMolecules]:
    """Walk a raw v2 pickle and screen every EBER molecule in it.

    A UMI seen on both EBER1 and EBER2 in one barcode is reported here as 1
    molecule. The caller's floor counts it once per gene, so that cell holds 2
    latency molecules, is tested, and never reaches this tier. A UMI that the
    same barcode also holds on a non-EBER gene is 1 ambiguously placed
    molecule and is rejected. A molecule needs
    `max(min_reads, MIN_CANDIDATE_READS)` read pairs; fewer is ignored.

    Args:
        raw: `{sample: {threshold: {barcode: {gene: {umi: reads}}}}}`, or None.
        min_reads: The run's `min_reads_per_umi`.
        gene_name_map: Raw gene name to canonical name, when the pickle uses
            other spellings for EBER1/EBER2.
        key_map: Pickle sample key to the caller's sample name.
        genes: The EBER genes to read, by canonical name. The caller passes
            the ones on its latency panel.

    Returns:
        `{(sample, threshold, barcode): EberMolecules}`, with an entry only for
        barcodes holding at least 1 EBER molecule at the read floor. Empty for
        a None pickle or one whose per-gene values are not per-UMI dicts.
    """
    out: Dict[_Key, EberMolecules] = {}
    if not isinstance(raw, Mapping):
        return out
    names = dict(gene_name_map or {})
    wanted = frozenset(genes) & frozenset(EBER_GENES)
    floor = max(int(min_reads), MIN_CANDIDATE_READS)
    for sample_key, thresh_map in raw.items():
        sample = (key_map or {}).get(sample_key, sample_key)
        if not isinstance(thresh_map, Mapping):
            continue
        for thresh, bc_map in thresh_map.items():
            if not isinstance(bc_map, Mapping):
                continue
            for barcode, gene_map in bc_map.items():
                if not isinstance(gene_map, Mapping):
                    continue
                found = _summarise(gene_map, floor, names, wanted)
                if found is not None:
                    out[(sample, thresh, barcode)] = found
    return out


def setting_enabled(value: object) -> bool:
    """Whether `pipeline.eber_candidates` leaves the tier on. Default is on."""
    if isinstance(value, str):
        return value.strip().lower() not in {"false", "no", "off", "0"}
    return value is None or bool(value)


def tier_off_reason(*, eber_policy: str, enabled: bool,
                    has_read_support: bool,
                    eber_on_panel: bool = True) -> Optional[str]:
    """Why the tier is off for a library, or None when it runs.

    Returns:
        `"disabled"`, `"policy"`, `"not_on_panel"` or `"no_read_support"`
        (first that applies), or None.
    """
    if not enabled:
        return "disabled"
    if eber_policy != "include":
        return "policy"
    if not eber_on_panel:
        return "not_on_panel"
    if not has_read_support:
        return "no_read_support"
    return None


def is_eber_candidate(*, is_b_cell: bool, already_called: bool,
                      eber_policy: str, has_read_support: bool,
                      was_tested: bool, n_latency: int, min_latency_umi: int,
                      n_eber_pass: int, enabled: bool = True) -> bool:
    """Whether one cell gets `call = eber_candidate`. Every clause must hold.

    Args:
        is_b_cell: The barcode is an annotated B cell.
        already_called: Its row is already `high` or `filtered`.
        eber_policy: The run's effective `eber_policy`.
        has_read_support: Its counts carry per-UMI read support (BAM-counted).
        was_tested: The cell entered the tested set, by the floor or by the
            splice bypass.
        n_latency: Its latency-panel molecule count, as the floor counts it.
        min_latency_umi: The caller's `MIN_LATENCY_UMI`.
        n_eber_pass: EBER molecules with enough reads that pass the UMI screen.
        enabled: `pipeline.eber_candidates`.
    """
    return bool(
        is_b_cell
        and not already_called
        and eber_policy == "include"
        and has_read_support
        and not was_tested
        and int(n_latency) < int(min_latency_umi)
        and int(n_eber_pass) >= 1
        and enabled
    )


def candidate_why(found: EberMolecules, min_latency_umi: int,
                  n_off_panel: int = 0) -> str:
    """The `why` cell of an `eber_candidate` row.

    Args:
        found: The cell's screened EBER molecules.
        min_latency_umi: The caller's floor.
        n_off_panel: EBV molecules the cell holds off the latency panel
            (lytic genes and the like), named so they are visible on the row.
    """
    noun = "molecule" if found.n_pass == 1 else "molecules"
    reads = "read pair" if found.best_reads == 1 else "read pairs"
    why = (f"{found.n_pass} EBER {noun} ({'+'.join(found.genes)}), best "
           f"supported by {found.best_reads} {reads}; below the "
           f"{min_latency_umi}-molecule floor, so not tested against "
           f"ambient and not counted as EBV+")
    if n_off_panel > 0:
        why += (f"; also holds {n_off_panel} EBV "
                f"molecule{'' if n_off_panel == 1 else 's'} off the latency "
                f"panel (lytic or other genes)")
    return why


def rejected_why(found: EberMolecules) -> str:
    """What to add to `why` when the screen rejected every EBER molecule."""
    n = len(found.rejected)
    reasons = sorted({f"UMI {umi} {why}" for umi, why in found.rejected})
    reasons = [r.replace(" is also assigned", ": the same UMI is also assigned")
               for r in reasons]
    return (f"not an eber_candidate: the UMI screen rejected "
            f"{'its EBER molecule' if n == 1 else f'all {n} of its EBER molecules'}"
            f" ({'; '.join(reasons)})")
