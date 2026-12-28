"""What a result set says about its own read floor and its own ambient null.

Two facts decide how far a call set can be trusted, and both used to live only
in the config or the log:

* The read floor. How many reads a molecule needed before it was counted, in
  which unit, and from which count substrate. Two runs that differ only in
  `min_reads_per_umi` wrote the same `summary.json` and the same header.
* The ambient null. `threshold_calibrated: true` says a match threshold was
  selected. It says nothing about whether a known-negative cell was ever
  tested, or whether the dispersion was estimated. A B-cell-pure library
  reports it as true with 0 negatives tested and a Poisson null by assumption.

The helpers here build the records `summary.json` carries and the header lines
`ebv_positive_cells.csv` carries. They report. They change no call.
"""
from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

from rebveal._pickle_compat import carries_read_support
from rebveal._read_support import (UNIT_ALIGNMENT, UNIT_FRAGMENT,
                                   read_support_unit)

logger = logging.getLogger(__name__)

SUBSTRATE_BAM: str = "bam"
SUBSTRATE_MATRIX: str = "matrix"
#: No molecule to tell the substrate from, or more than one answer.
UNKNOWN: str = "unknown"
MIXED: str = "mixed"
#: A matrix-built pickle stores 1 placeholder read per molecule: no unit.
UNIT_NOT_APPLICABLE: str = "not_applicable"

#: Reason codes for `ambient_null[sample]["reasons"]`.
REASON_NOT_CALIBRATED: str = "threshold_not_calibrated"
REASON_NONE_TESTED: str = "no_nonb_cell_tested"
REASON_POISSON: str = "dispersion_assumed_poisson"
REASON_MEAN_FROM_B: str = "ambient_mean_fit_on_cells_under_test"

_MAX_NAMED_SAMPLES = 8


def _has_molecule(raw: Mapping[str, Any]) -> bool:
    """Whether a raw v2 pickle holds at least 1 molecule."""
    for thresh_map in raw.values():
        for bc_map in thresh_map.values():
            for gene_map in bc_map.values():
                if any(gene_map.values()):
                    return True
    return False


def count_substrate(raw: Optional[Mapping[str, Any]]) -> str:
    """Which substrate a count pickle was built from, read off its molecules.

    Args:
        raw: The unpickled v2 contents, or None when it could not be loaded.

    Returns:
        `"matrix"` when every molecule is a 1-read placeholder, `"bam"` when
        molecules carry real UMIs, `"unknown"` when there is no molecule to
        tell from (an empty pickle looks the same either way).
    """
    if raw is None:
        return UNKNOWN
    try:
        if not _has_molecule(raw):
            return UNKNOWN
        if carries_read_support(Path("."), raw=dict(raw)):
            return SUBSTRATE_BAM
        return SUBSTRATE_MATRIX
    except (AttributeError, TypeError, ValueError) as exc:
        logger.warning("could not read the count substrate: %s", exc)
        return UNKNOWN


def pickle_read_support(pickle_path: Any,
                        raw: Optional[Mapping[str, Any]]) -> Dict[str, str]:
    """The read-support unit and count substrate of one pickle.

    Args:
        pickle_path: The count pickle. Its sidecar sits beside it.
        raw: Its unpickled contents, or None.

    Returns:
        `{"read_support_unit", "count_substrate"}`. The unit is `"fragment"`
        (one per read pair), `"alignment"` (a build before 1.18.0),
        `"unknown"` (no sidecar) or `"not_applicable"` (matrix counts).
    """
    substrate = count_substrate(raw)
    if substrate == SUBSTRATE_MATRIX:
        return {"read_support_unit": UNIT_NOT_APPLICABLE,
                "count_substrate": substrate}
    unit = read_support_unit(Path(str(pickle_path)))
    return {"read_support_unit": unit or UNKNOWN, "count_substrate": substrate}


def _one_or_mixed(values: Sequence[str]) -> str:
    distinct = sorted(set(values))
    if not distinct:
        return UNKNOWN
    return distinct[0] if len(distinct) == 1 else MIXED


def read_floor_record(min_reads_per_umi: int, min_latency_umi: int,
                      pickles: Sequence[Mapping[str, str]]) -> Dict[str, Any]:
    """The read-floor block of `summary.json`.

    Args:
        min_reads_per_umi: The floor the run applied to every molecule.
        min_latency_umi: Latency molecules a cell needs to enter the test.
        pickles: One `pickle_read_support` result per count pickle.

    Returns:
        `{"min_reads_per_umi", "min_latency_umi", "read_support_unit",
        "count_substrate"}`. The last two are `"mixed"` when the pickles of
        one run disagree.
    """
    return {
        "min_reads_per_umi": int(min_reads_per_umi),
        "min_latency_umi": int(min_latency_umi),
        "read_support_unit": _one_or_mixed(
            [p.get("read_support_unit", UNKNOWN) for p in pickles]),
        "count_substrate": _one_or_mixed(
            [p.get("count_substrate", UNKNOWN) for p in pickles]),
    }


def read_floor_lines(record: Optional[Mapping[str, Any]]) -> List[str]:
    """Header lines stating the read floor, its unit and the calling floor.

    Args:
        record: A `read_floor_record` result. None writes no line.

    Returns:
        Comment lines for the answer file, without a trailing newline.
    """
    if not record:
        return []
    n = int(record.get("min_reads_per_umi", 1))
    unit = record.get("read_support_unit", UNKNOWN)
    key = f"min_reads_per_umi: {n}"
    if record.get("count_substrate") == SUBSTRATE_MATRIX:
        line = ("# read floor: none applied. The counts come from a "
                "UMI-collapsed matrix, which records no read support per "
                f"molecule ({key})")
    elif unit == UNIT_FRAGMENT:
        line = (f"# read floor: every molecule seen in at least {n} read "
                f"pair{'s' if n != 1 else ''} ({key}; the 2 reads of one "
                "pair count once)")
    elif unit == UNIT_ALIGNMENT:
        line = (f"# read floor: every molecule seen in at least {n} "
                f"alignment{'s' if n != 1 else ''} ({key}). The counts were "
                "built before 1.18.0, which counted the 2 reads of one pair "
                "as 2, so read support can be twice the true value")
    else:
        why = ("the count files of this run disagree" if unit == MIXED
               else "no sidecar beside the counts says whether read pairs or "
                    "alignments were counted")
        line = (f"# read floor: every molecule seen in at least {n} "
                f"read{'s' if n != 1 else ''} ({key}). UNIT UNKNOWN: {why}")
    floor = int(record.get("min_latency_umi", 0))
    return [line,
            f"# calling floor: a cell needs at least {floor} latency "
            f"molecule{'s' if floor != 1 else ''} to enter the T3 test "
            f"(min_latency_umi: {floor})"]


def _chosen_report(report: Optional[Mapping[Any, Any]]) -> Dict[str, Any]:
    """`{how, status, n_nonb_tested, n_fp}` at a sample's chosen threshold."""
    report = report or {}
    selection = report.get("_selection") or {}
    selected = selection.get("selected")
    chosen = (report.get(selected) or {}) if selected is not None else {}
    calibrated = chosen.get("status") == "calibrated"
    tested = chosen.get("n_nonb_tested") if calibrated else None
    flagged = chosen.get("n_fp") if calibrated else None
    return {"how": selection.get("how"), "status": chosen.get("status"),
            "n_nonb_tested": None if tested is None else int(tested),
            "n_fp": None if flagged is None else int(flagged)}


def ambient_null_record(
        samples: Sequence[str],
        threshold_reports: Optional[Mapping[str, Any]],
        dispersion_by_sample: Optional[Mapping[str, Mapping[str, Any]]],
        glm_source_by_sample: Optional[Mapping[str, Any]],
        n_nonb_by_sample: Optional[Mapping[str, int]],
        n_empty_by_sample: Optional[Mapping[str, int]],
) -> Dict[str, Dict[str, Any]]:
    """Per sample: was the ambient null measured, and on what did it rest.

    `measured` is True only when the run tested at least 1 known-negative
    cell at the chosen threshold AND estimated the dispersion from data. It
    is False for a sample whose `threshold_calibrated` is true but whose
    negatives carried no viral molecule, and for any sample whose dispersion
    fell back to Poisson.

    Args:
        samples: Every sample of the run.
        threshold_reports: `{sample: report}` from the threshold calibration.
        dispersion_by_sample: `{sample: DispersionEstimate.as_dict()}`.
        glm_source_by_sample: `{sample: population the ambient mean was fit on}`.
        n_nonb_by_sample: Non-B cells per sample.
        n_empty_by_sample: Empty droplets per sample.

    Returns:
        `{sample: {"measured", "reasons", "n_nonb_cells", "n_nonb_tested",
        "n_nonb_flagged", "n_empty_droplets", "threshold_selection",
        "dispersion_source", "dispersion_phi", "ambient_mean_source"}}`.
    """
    out: Dict[str, Dict[str, Any]] = {}
    for sample in samples:
        chosen = _chosen_report((threshold_reports or {}).get(sample))
        disp = dict((dispersion_by_sample or {}).get(sample) or {})
        disp_source = disp.get("source")
        mean_source = (glm_source_by_sample or {}).get(sample)
        reasons: List[str] = []
        if chosen["n_nonb_tested"] is None:
            reasons.append(REASON_NOT_CALIBRATED)
        elif chosen["n_nonb_tested"] == 0:
            reasons.append(REASON_NONE_TESTED)
        if disp_source in (None, "insufficient_data"):
            reasons.append(REASON_POISSON)
        if mean_source == "b_cells_trimmed" or disp_source == "b_cells_trimmed":
            reasons.append(REASON_MEAN_FROM_B)
        out[str(sample)] = {
            "measured": not reasons,
            "reasons": reasons,
            "n_nonb_cells": int((n_nonb_by_sample or {}).get(sample, 0)),
            "n_nonb_tested": chosen["n_nonb_tested"],
            "n_nonb_flagged": chosen["n_fp"],
            "n_empty_droplets": int((n_empty_by_sample or {}).get(sample, 0)),
            "threshold_selection": chosen["how"],
            "dispersion_source": disp_source,
            "dispersion_phi": disp.get("phi"),
            "ambient_mean_source": mean_source,
        }
    return out


def ambient_null_warning(record: Optional[Mapping[str, Mapping[str, Any]]]
                         ) -> List[str]:
    """One header line when the ambient null was assumed for any sample.

    Args:
        record: An `ambient_null_record` result. None writes no line.

    Returns:
        A single `# WARNING:` line, or nothing when every sample measured
        its own null.
    """
    if not record:
        return []
    bad = {s: r for s, r in sorted(record.items()) if not r.get("measured")}
    if not bad:
        return []
    names = list(bad)
    if len(names) == len(record) and len(names) > 1:
        who = f"all {len(names)} samples"
    elif len(names) > _MAX_NAMED_SAMPLES:
        who = (f"{len(names)} of {len(record)} samples ("
               + ", ".join(names[:_MAX_NAMED_SAMPLES]) + ", ...)")
    else:
        who = ", ".join(names)
    n_nonb = sum(int(r.get("n_nonb_cells") or 0) for r in bad.values())
    n_tested = sum(int(r.get("n_nonb_tested") or 0) for r in bad.values())
    n_empty = sum(int(r.get("n_empty_droplets") or 0) for r in bad.values())
    poisson = sum(1 for r in bad.values()
                  if REASON_POISSON in (r.get("reasons") or ()))
    parts = [f"{n_tested:,} of {n_nonb:,} non-B cell{'s' if n_nonb != 1 else ''} "
             "carried enough viral signal to be tested",
             f"{n_empty:,} empty droplet{'s' if n_empty != 1 else ''}"]
    if poisson:
        parts.append("dispersion ASSUMED Poisson (phi = 1)"
                     + ("" if poisson == len(bad)
                        else f" in {poisson} of them"))
    if any(REASON_MEAN_FROM_B in (r.get("reasons") or ())
           for r in bad.values()):
        parts.append("background fit on the B cells under test")
    return [
        f"# WARNING: AMBIENT NULL ASSUMED, NOT MEASURED ({who}): "
        + "; ".join(parts)
        + ". Every fdr below rests on an assumed background, and no "
        "false-positive rate was measured here. In summary.json, "
        "threshold_calibrated: true means a threshold was selected; "
        "ambient_null_measured says whether the null was measured."]
