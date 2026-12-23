"""Refuse to run when the reference actually used is not the one asked for.

THE DEFECT THIS FIXES
---------------------
A cohort config set `gtf: .../ebv_only_RESCUE.gtf`; the run used the packaged
`.../rescue/ebv_rescue.gtf` and said nothing. Those two files annotate DIFFERENT
gene sets -- the packaged one has BART (40 exons) and no BARF0, the other has
BARF0/A73/RPMS1 and no BART -- so which file is used decides whether a gene is
countable at all. A silent substitution here does not fail; it produces
confidently wrong per-gene numbers, and two cohorts run months apart become
incomparable without anything in either output saying so.

The same class covers a missing FASTA. Without sequence, splice-motif strand
resolution cannot run, so `strand_resolved` comes back False and BART cannot be
separated from BALF -- a capability silently absent rather than announced.
"""
from __future__ import annotations

import logging
import os
from typing import Dict, Iterable, List, Mapping, Optional

logger = logging.getLogger(__name__)

#: Capabilities that depend on a reference file being present, and what is lost
#: without it. Used to turn an absent file into a named, refusable consequence.
CAPABILITY_REQUIRES: Dict[str, str] = {
    "fasta": "splice-motif strand resolution (the only way to separate BART "
             "from the antisense BALF ORFs in an effectively-unstranded library)",
    "catalog": "the splice-certainty tier",
    "lowcomplexity_bed": "the low-complexity mask (4.79% of V01555.2, 20.8% of "
                         "EBV_DEL, and the EBNA2 polyproline island)",
    "junctions": "curated splice junctions at alignment",
}


def _same_file(a: Optional[str], b: Optional[str]) -> bool:
    if not a or not b:
        return a == b
    try:
        return os.path.samefile(a, b)
    except OSError:
        return os.path.abspath(a) == os.path.abspath(b)


def assert_reference_honoured(
    requested: Mapping[str, Optional[str]],
    resolved: Mapping[str, Optional[str]],
    ack: bool = False,
) -> None:
    """Raise when a reference file named in the config is not the one resolved.

    Args:
        requested: What the config asked for, e.g. `{"gtf": ..., "fasta": ...}`.
            Keys whose value is None were not requested and are not checked.
        resolved: What the pipeline will actually use.
        ack: Set from `reference_substitution_ack` to proceed deliberately.

    Raises:
        ValueError: A requested file differs from the resolved one.
    """
    bad: List[str] = []
    for key, want in requested.items():
        if not want:
            continue
        got = resolved.get(key)
        if not _same_file(str(want), str(got) if got else None):
            bad.append(f"  {key}: config asked for {want!r}, run would use {got!r}")
    if not bad:
        return
    msg = ("the reference actually used is not the one configured:\n"
           + "\n".join(bad)
           + "\n\nThese files annotate different gene sets -- the packaged "
             "rescue GTF carries BART and no BARF0, the hg38-derived one "
             "carries BARF0/A73/RPMS1 and no BART -- so a silent substitution "
             "changes which genes can be counted at all and makes cohorts run "
             "months apart incomparable. Fix the path, or set "
             "`reference_substitution_ack: true` to accept it deliberately.")
    if ack:
        logger.warning("reference substitution ACKNOWLEDGED: %s", msg)
        return
    raise ValueError(msg)


def missing_capabilities(resolved: Mapping[str, Optional[str]]) -> Dict[str, str]:
    """Capabilities that will be silently absent, and what each costs.

    Returns `{key: consequence}` for every reference file that is missing.
    Callers should record this in the run summary and on the answer file so a
    reader can see what the run could NOT do, rather than inferring it from a
    zero.
    """
    return {k: why for k, why in CAPABILITY_REQUIRES.items() if not resolved.get(k)}


def warn_missing(resolved: Mapping[str, Optional[str]]) -> Dict[str, str]:
    """Log each absent capability once, loudly, and return them."""
    missing = missing_capabilities(resolved)
    for key, why in missing.items():
        logger.warning(
            "reference file %r is absent, so this run CANNOT do: %s. A zero in "
            "the corresponding output means 'not attempted', not 'not found'.",
            key, why)
    return missing
