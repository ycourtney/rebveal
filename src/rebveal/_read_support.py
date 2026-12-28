"""Read support of a molecule, counted in sequenced fragments.

A 10x read pair is one sequenced fragment. `rebveal extract` can write two
FASTQ records for it: the R2 read, and the cDNA recovered from a long R1. Both
can align, with the same query name, cell barcode and UMI. The read support of
a molecule is the number of distinct fragments behind it, so the two
alignments of one pair count once.

`FragmentTally` does that count for `_build_pickle.count_bam`. The sidecar
helpers record which unit a count pickle was built in, so a pickle from an
older build, which counted alignments, is told apart from a current one.
"""
from __future__ import annotations

import json
import logging
from array import array
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

logger = logging.getLogger(__name__)

#: Suffixes `rebveal extract` appends to the read name of its two records.
#: STAR drops everything from the first `/`, so its BAMs carry the bare name.
#: An aligner that keeps the suffix must still see one fragment.
EXTRACT_NAME_SUFFIXES: Tuple[str, ...] = ("/r1cdna", "/r2")

#: Sidecar key and value saying a pickle's read support counts fragments.
SIDECAR_UNIT_KEY: str = "read_support_unit"
UNIT_FRAGMENT: str = "fragment"
#: What a sidecar without the key means: the build counted alignments.
UNIT_ALIGNMENT: str = "alignment"
#: No sidecar, or one that names no unit rebveal knows (a merge of arms that
#: disagree writes this).
UNIT_UNKNOWN: str = "unknown"
#: The pickle holds no per-molecule read support at all (matrix-built, or no
#: molecules), so the question does not arise.
UNIT_NOT_APPLICABLE: str = "not_applicable"

#: Config key (`pipeline.read_support_attested`) and `rebveal call` flag
#: (`--read-support-attested`) with which a user states, on their own
#: knowledge, that an older pickle's counts equal fragment counts.
ATTEST_KEY: str = "read_support_attested"
#: The one statement accepted: every read pair gave at most 1 alignment
#: record to the count (28 bp R1, or no R1 cDNA recovery).
ATTEST_SINGLE_RECORD: str = "single_record_per_pair"
ATTEST_VALUES: Tuple[str, ...] = (ATTEST_SINGLE_RECORD,)

#: Where a `ReadSupportCheck.unit` came from.
SOURCE_RECORDED: str = "recorded"      # the build wrote it in the sidecar
SOURCE_ATTESTED: str = "attested"      # the user said so; nothing measured it
SOURCE_UNKNOWN: str = "unknown"        # nobody said

_SIDECAR_SUFFIX = ".reference.json"

_Counts = Dict[float, Dict[str, Dict[str, Dict[str, int]]]]


def fragment_name(query_name: Optional[str]) -> str:
    """The name of the sequenced fragment an alignment came from.

    Args:
        query_name: The alignment's query name.

    Returns:
        The query name without the record suffix `rebveal extract` adds.
    """
    name = query_name or ""
    for suffix in EXTRACT_NAME_SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


class FragmentTally:
    """Distinct fragments per (barcode, gene, UMI) at each match threshold.

    A fragment counts at a threshold when at least 1 of its alignments
    qualifies there. Memory is 17 bytes per added alignment plus one entry
    per molecule.

    Args:
        thresholds: The match-fraction bins, ascending. An alignment that
            qualifies for `n` of them qualifies for the first `n`.
    """

    def __init__(self, thresholds: Sequence[float]) -> None:
        if list(thresholds) != sorted(thresholds):
            raise ValueError("thresholds must be ascending")
        self._thresholds: Tuple[float, ...] = tuple(thresholds)
        self._molecule_id: Dict[Tuple[str, str, str], int] = {}
        self._molecule: "array[int]" = array("q")
        self._fragment: "array[int]" = array("q")
        self._n_levels: "array[int]" = array("b")

    def add(self, barcode: str, gene: str, umi: str, query_name: Optional[str],
            n_levels: int) -> None:
        """Record one alignment.

        Args:
            barcode: Cell barcode, suffix already stripped.
            gene: Gene the alignment was assigned to.
            umi: The UMI.
            query_name: The alignment's query name.
            n_levels: How many of the thresholds it qualifies for.
        """
        if n_levels <= 0:
            return
        key = (barcode, gene, umi)
        mol = self._molecule_id.setdefault(key, len(self._molecule_id))
        self._molecule.append(mol)
        self._fragment.append(hash(fragment_name(query_name)))
        self._n_levels.append(n_levels)

    def counts(self) -> _Counts:
        """`{threshold: {barcode: {gene: {umi: n_fragments}}}}`."""
        out: _Counts = {t: {} for t in self._thresholds}
        if not self._molecule:
            return out
        mol = np.frombuffer(self._molecule, dtype=np.int64)
        frag = np.frombuffer(self._fragment, dtype=np.int64)
        lev = np.frombuffer(self._n_levels, dtype=np.int8)
        order = np.lexsort((lev, frag, mol))
        mol, frag, lev = mol[order], frag[order], lev[order]
        # The last row of each (molecule, fragment) run holds its best level.
        last = np.ones(len(mol), dtype=bool)
        last[:-1] = (mol[1:] != mol[:-1]) | (frag[1:] != frag[:-1])
        mol, lev = mol[last], lev[last]
        keys: List[Tuple[str, str, str]] = list(self._molecule_id)
        for i, threshold in enumerate(self._thresholds):
            per_mol = np.bincount(mol[lev > i], minlength=len(keys))
            bucket = out[threshold]
            for mol_id in np.flatnonzero(per_mol):
                barcode, gene, umi = keys[mol_id]
                bucket.setdefault(barcode, {}).setdefault(gene, {})[umi] = int(
                    per_mol[mol_id])
        return out


def read_support_unit(pickle_path: Path) -> Optional[str]:
    """Which unit the read support of a count pickle was built in.

    Args:
        pickle_path: The count pickle. Its sidecar sits beside it.

    Returns:
        `"fragment"` for a current build. `"alignment"` when a sidecar exists
        and does not say, which is what every build before 1.18.0 wrote.
        Whatever else a sidecar says (`rebveal merge` can write `"unknown"`).
        None when there is no readable sidecar, so the unit is unknown.
    """
    sidecar = Path(str(pickle_path) + _SIDECAR_SUFFIX)
    try:
        data = json.loads(sidecar.read_text())
    except (OSError, ValueError):
        return None
    if not isinstance(data, dict):
        return None
    return str(data.get(SIDECAR_UNIT_KEY) or UNIT_ALIGNMENT)


def has_molecules(raw: Mapping[str, Any]) -> bool:
    """Whether a raw count pickle holds at least 1 molecule.

    Args:
        raw: `{sample: {threshold: {barcode: {gene: {umi: reads}}}}}`.
    """
    return any(umis
               for thresh_map in raw.values()
               for bc_map in (thresh_map or {}).values()
               for gene_map in (bc_map or {}).values()
               for umis in (gene_map or {}).values())


def validate_attestation(value: object) -> Optional[str]:
    """Check a `read_support_attested` setting.

    Args:
        value: The config or command-line value. None, empty and False mean
            "not attested".

    Returns:
        The attestation, or None when there is none.

    Raises:
        ValueError: For any value other than the ones in `ATTEST_VALUES`.
    """
    if value is None or value is False or value == "":
        return None
    if isinstance(value, str) and value in ATTEST_VALUES:
        return value
    raise ValueError(
        f"{ATTEST_KEY} must be {' or '.join(ATTEST_VALUES)}, got {value!r}. "
        "It states that every read pair gave at most 1 alignment record to "
        "the count file (a 28 bp R1, or no R1 cDNA recovery). Leave it out "
        "if you can't say that.")


@dataclass(frozen=True)
class ReadSupportCheck:
    """What is known about the read-support unit of one count pickle.

    Attributes:
        pickle: The count pickle.
        unit: `fragment`, `alignment`, `unknown` or `not_applicable`. Under
            an attestation this is `fragment`.
        source: `recorded` (the build wrote it), `attested` (the user stated
            it) or `unknown`.
        attested: The attestation that was relied on, else None.
        recorded_unit: What the sidecar alone says, before any attestation.
        error: Set when the run must stop. The full message for the user.
        notes: Lines to log.
    """

    pickle: str
    unit: str
    source: str
    attested: Optional[str] = None
    recorded_unit: Optional[str] = None
    error: Optional[str] = None
    notes: Tuple[str, ...] = ()

    def to_dict(self) -> Dict[str, object]:
        """The provenance record for `summary.json`."""
        return {"pickle": self.pickle, "unit": self.unit, "source": self.source,
                "attested": self.attested, "sidecar_unit": self.recorded_unit}


def check_read_support(pickle_path: Path, raw: Mapping[str, Any],
                       carries_read_support: bool,
                       floor_reasons: Sequence[str] = (),
                       attested: Optional[str] = None) -> ReadSupportCheck:
    """Decide whether a count pickle's read support can meet a floor.

    A pickle with no molecules, or a matrix-built one, has no read support to
    be wrong, so it always passes. A pickle whose sidecar says `fragment`
    passes. Any other pickle (an older sidecar, no sidecar, or a merge of arms
    that disagree) stops a run that uses read support, unless the user attests
    that its counts equal fragment counts.

    Args:
        pickle_path: The count pickle.
        raw: Its contents, as `_pickle_compat.load_raw` returns them.
        carries_read_support: `_pickle_compat.carries_read_support` for it.
        floor_reasons: Why this run reads read support, in words. Empty when
            it doesn't (floor of 1 and no `eber_candidate` tier).
        attested: A validated `read_support_attested` value, or None.

    Returns:
        The check. `error` is set when the run must stop.
    """
    path = str(pickle_path)
    if not has_molecules(raw) or not carries_read_support:
        return ReadSupportCheck(path, UNIT_NOT_APPLICABLE, SOURCE_RECORDED)
    sidecar_unit = read_support_unit(Path(pickle_path))
    if sidecar_unit == UNIT_FRAGMENT:
        notes = ((f"{ATTEST_KEY}: {attested} was not needed for {path}; its "
                  "sidecar already records fragment counts.",)
                 if attested else ())
        return ReadSupportCheck(path, UNIT_FRAGMENT, SOURCE_RECORDED,
                                recorded_unit=sidecar_unit, notes=notes)
    recorded = sidecar_unit if sidecar_unit == UNIT_ALIGNMENT else UNIT_UNKNOWN
    if attested:
        return ReadSupportCheck(
            path, UNIT_FRAGMENT, SOURCE_ATTESTED, attested=attested,
            recorded_unit=sidecar_unit,
            notes=(attestation_line(path, attested),))
    source = SOURCE_RECORDED if recorded == UNIT_ALIGNMENT else SOURCE_UNKNOWN
    if floor_reasons:
        return ReadSupportCheck(
            path, recorded, source, recorded_unit=sidecar_unit,
            error=stale_read_support_message(Path(pickle_path), sidecar_unit,
                                             floor_reasons))
    return ReadSupportCheck(
        path, recorded, source, recorded_unit=sidecar_unit,
        notes=(f"{path} does not record fragment-counted read support "
               f"({_origin(sidecar_unit)}). This run uses a floor of 1 and "
               "no eber_candidate tier, so it does not read read support and "
               "is unaffected.",))


def attestation_line(pickle_path: object, attested: str) -> str:
    """One line for logs and the answer file: the unit was attested."""
    return (f"read support of {pickle_path} is USER-ATTESTED, not measured "
            f"({ATTEST_KEY}: {attested}). The count file predates 1.18.0 or "
            "has no sidecar. The user states every read pair gave 1 record, "
            "so its counts are taken as read pairs.")


def _origin(sidecar_unit: Optional[str]) -> str:
    """In words, why a pickle is not known to hold fragment counts."""
    if sidecar_unit is None:
        return ("it has no .reference.json sidecar, so rebveal can't tell "
                "which version counted it")
    if sidecar_unit == UNIT_ALIGNMENT:
        return "rebveal before 1.18.0 counted it"
    return (f"its sidecar gives the read-support unit as {sidecar_unit!r}, "
            "which `rebveal merge` writes when its inputs disagree or don't say")


def stale_read_support_message(pickle_path: Path,
                               sidecar_unit: Optional[str] = UNIT_ALIGNMENT,
                               floor_reasons: Sequence[str] = ()) -> str:
    """The message for a pickle that can't meet a read-support floor.

    It says what changed in 1.18.0, who is unaffected, the two ways forward,
    and that results at a floor of 1 without the candidate tier stand.

    Args:
        pickle_path: The count pickle.
        sidecar_unit: `read_support_unit(pickle_path)`.
        floor_reasons: Why this run reads read support.
    """
    why = (" This run reads read support because "
           + " and ".join(floor_reasons) + "." if floor_reasons else "")
    return (
        f"{pickle_path} can't be used with a read-support floor: "
        f"{_origin(sidecar_unit)}.{why}\n"
        "  What changed: rebveal before 1.18.0 counted alignments. On a "
        "library with R1 cDNA recovery (a long R1), the R2 read and the R1 "
        "cDNA of one read pair can both align, so 1 read pair could count as "
        "2 reads. From 1.18.0 a read pair counts once.\n"
        "  Who is unaffected: a library with a 28 bp R1, or one aligned "
        "without R1 cDNA recovery, has 1 record per read pair. Its counts are "
        "the same under both rules.\n"
        "  Two ways forward:\n"
        "    1. Rebuild the count file from the BAM. `rebveal run` recounts "
        "an older count file by itself; `rebveal build-pickle` does it "
        "directly.\n"
        "    2. If the BAM is gone and you know every read pair gave 1 "
        f"record, say so: `rebveal call --read-support-attested "
        f"{ATTEST_SINGLE_RECORD}`, or `pipeline.{ATTEST_KEY}: "
        f"{ATTEST_SINGLE_RECORD}` in the config. The outputs then record "
        "that the unit was attested by you and not measured.\n"
        "  Results made with min_reads_per_umi: 1 and without the "
        "eber_candidate tier don't read read support and are unaffected. To "
        "run that way now, set min_reads_per_umi: 1 and pass "
        "--no-eber-candidates.")
