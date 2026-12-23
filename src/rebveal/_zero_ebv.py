"""Report samples with zero EBV reads, next to the evidence that they aligned.

A sample that puts no read on the EBV contig is the expected outcome for most
unenriched PBMC libraries, and `build_cohort_pickle` records it in the pickle's
reference sidecar (`zero_ebv_reads`) without raising. This module is the half a
user reads: `rebveal run` calls it right after the build and prints each zero
sample with STAR's own host mapping numbers.

Those numbers matter because `rebveal align` deletes the full BAM once the EBV
subset is written. `Log.final.out` is the only surviving record of whether the
library aligned at all, and "0 EBV reads out of 106M mapped" is a different
statement from "0 EBV reads out of 0 mapped". The second is an alignment
failure, and it raises.

A zero is never reported as EBV-negative. It is undetermined at that depth.
"""

from __future__ import annotations

import json
import logging
import re
from collections.abc import Mapping
from pathlib import Path
from typing import Union

logger = logging.getLogger(__name__)

__all__ = [
    "ZeroFromFailedAlignmentError",
    "report_zero_ebv_samples",
    "star_mapping_summary",
    "zero_ebv_libraries",
    "zero_ebv_samples",
]

PathLike = Union[str, Path]

_LOG_FIELDS = {
    "input_reads": re.compile(r"Number of input reads\s*\|\s*(\d+)"),
    "uniquely_mapped": re.compile(r"Uniquely mapped reads number\s*\|\s*(\d+)"),
    "uniquely_mapped_pct": re.compile(r"Uniquely mapped reads %\s*\|\s*([\d.]+)%"),
}


#: Unique host mapping below this is flagged, not vouched for. A 10x GEX library
#: on a combined host+EBV index normally maps well above it; the number only
#: decides the WORDING of the report line, never whether a run fails.
LOW_UNIQUE_MAPPING_PCT = 50.0


class ZeroFromFailedAlignmentError(RuntimeError):
    """A zero-EBV sample whose alignment placed no read anywhere."""


def star_mapping_summary(star_dir: PathLike) -> dict[str, float] | None:
    """Read the host mapping numbers out of STAR's `Log.final.out`.

    Args:
        star_dir: A sample's STAR output directory.

    Returns:
        `{"input_reads", "uniquely_mapped", "uniquely_mapped_pct"}`, or `None`
        when the log is missing or does not carry all three fields.
    """
    log = Path(star_dir) / "Log.final.out"
    try:
        text = log.read_text()
    except OSError:
        return None
    values: dict[str, str] = {}
    for key, rx in _LOG_FIELDS.items():
        match = rx.search(text)
        if match is None:
            return None
        values[key] = match.group(1)
    return {
        "input_reads": int(values["input_reads"]),
        "uniquely_mapped": int(values["uniquely_mapped"]),
        "uniquely_mapped_pct": float(values["uniquely_mapped_pct"]),
    }


def zero_ebv_libraries(counts_pkl: PathLike) -> dict[str, dict]:
    """Sidecar entries for libraries the build recorded with zero EBV reads.

    Args:
        counts_pkl: Counts pickle whose reference sidecar carries the flags.

    Returns:
        `{sample: sidecar entry}` for zero-EBV libraries only. Empty when
        there is no sidecar.
    """
    from rebveal._build_pickle import sidecar_path

    sidecar = sidecar_path(Path(counts_pkl))
    try:
        libraries = (json.loads(sidecar.read_text()) or {}).get("libraries") or {}
    except FileNotFoundError:
        return {}
    except (OSError, ValueError) as exc:
        logger.warning("could not read zero-EBV flags from %s: %s", sidecar, exc)
        return {}
    return {name: lib for name, lib in libraries.items()
            if (lib or {}).get("zero_ebv_reads") is True}


def zero_ebv_samples(counts_pkl: PathLike) -> list[str]:
    """Samples the build recorded as carrying zero EBV reads.

    Args:
        counts_pkl: Counts pickle whose reference sidecar carries the flags.

    Returns:
        Sample names in sidecar order. Empty when there is no sidecar, as on
        the Solo-matrix (enriched) build.
    """
    return list(zero_ebv_libraries(counts_pkl))


def _describe(name: str, star_dir: PathLike, matched: object) -> str:
    """One report line for one zero-EBV sample; raises on a failed alignment."""
    if matched is False:
        return (
            f"{name}: 0 EBV reads, forced through with allow_empty on a BAM "
            "whose reference does NOT match the EBV contig allowlist. This zero "
            "says nothing about EBV; fix the allowlist or the index and rebuild.")
    summary = star_mapping_summary(star_dir)
    log = Path(star_dir) / "Log.final.out"
    if summary is None:
        return (
            f"{name}: 0 reads on the EBV contig. Its host mapping rate could "
            f"not be read (no usable Log.final.out under {star_dir}), so a "
            "failed alignment is NOT ruled out. Treat as undetermined; do not "
            "report this sample as EBV-negative.")
    redo = (f"Then delete {star_dir} and rerun so this sample is realigned.")
    if summary["input_reads"] == 0:
        raise ZeroFromFailedAlignmentError(
            f"{name}: 0 reads on the EBV contig, and STAR saw 0 input reads "
            f"({log}). Nothing was aligned, so this zero says nothing about "
            f"EBV. Check the cDNA FASTQ. {redo}")
    if summary["uniquely_mapped"] == 0:
        raise ZeroFromFailedAlignmentError(
            f"{name}: 0 reads on the EBV contig, and STAR mapped 0 of "
            f"{summary['input_reads']:,} input reads uniquely anywhere ({log}). "
            "The alignment failed, so this zero says nothing about EBV. Check "
            "the cDNA FASTQ and the index (an EBV-only index with no host "
            f"genome gives exactly this on an EBV-free sample). {redo}")
    mapped = (f"STAR mapped {summary['uniquely_mapped']:,} of "
              f"{summary['input_reads']:,} input reads uniquely "
              f"({summary['uniquely_mapped_pct']:.2f}%)")
    if summary["uniquely_mapped_pct"] < LOW_UNIQUE_MAPPING_PCT:
        return (
            f"{name}: 0 reads on the EBV contig; {mapped}. That host mapping "
            "rate is LOW for a 10x library, so the alignment itself is in "
            "doubt. Check it before reading anything into this zero.")
    return (
        f"{name}: 0 reads on the EBV contig; {mapped}. The alignment ran; no "
        "EBV read was found. That is undetermined at this depth; do not report "
        "this sample as EBV-negative.")


def report_zero_ebv_samples(counts_pkl: PathLike,
                            star_dirs: Mapping[str, PathLike]) -> list[str]:
    """Describe every zero-EBV sample, with STAR's host mapping numbers.

    Args:
        counts_pkl: Counts pickle whose reference sidecar carries the flags.
        star_dirs: `{sample: STAR output directory}` for the samples in THIS
            run. A sidecar entry for any other sample is ignored: `run` skips
            the build when the pickle already covers the config, so a sample
            since dropped from the config can still be in the sidecar.

    Returns:
        One line per zero-EBV sample, ready to print. Empty when none.

    Raises:
        ZeroFromFailedAlignmentError: If STAR's log for a zero-EBV sample shows
            no input reads, or reads went in and none mapped uniquely. That
            zero carries no information about EBV.
    """
    return [
        _describe(name, star_dirs[name], lib.get("zero_ebv_reference_matched"))
        for name, lib in zero_ebv_libraries(counts_pkl).items()
        if name in star_dirs
    ]
