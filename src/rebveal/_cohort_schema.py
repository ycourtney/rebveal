"""Donor and library type as explicit fields, and a guard that GEX is present.

WHY THIS EXISTS
---------------
One cohort was called from its EBER libraries alone for weeks, and
nothing caught it. Two things made that possible:

  1. A sample entry can carry only ONE fastq pair, and `library_prep` is
     top-level, so a run is one substrate. The two channels had to go in as
     separate entries -- which one cohort did, as `donor1_GEX` and
     `donor1_HHV2`.
  2. Those entries encode donor and library type IN THE NAME. A guard that
     parses names is guessing, so nothing could enforce "GEX must be present".

What it cost: the EBER arm sees EBER1 and almost nothing else (246 of 251
molecules in the called cells), its splice tier is structurally inert because
EBERs are non-spliced Pol III transcripts, and cross-arm molecule overlap is
0.7% -- so the arms are complementary and one of them was simply missing.
Adding the GEX channel raised one library's calls by about half.

THE FIX
-------
`donor` and `library` become real fields, defaulted for backward compatibility,
and a run whose entries are all non-GEX refuses unless acknowledged. Nothing
here changes the pipeline: arms stay separate runs, joined afterwards by donor.

THE SPIKED-GEX CASE
-------------------
`library_prep` outranks the sample name, so a whole-transcriptome library whose
cDNA was primer-spiked before the size split resolves to an enrichment kind and
trips the guard, even when its file is named `*_GEX`. Its `library_prep` is
honest and must not be changed to `none`, which would default `eber_policy` to
include on a library that carries the EBER amplicon. The fix is `library: gex`
on that entry. The guard's message names it, with the condition attached: on a
genuinely enriched library that label is the original failure, wearing a bypass.
"""
from __future__ import annotations

import logging
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set

logger = logging.getLogger(__name__)

#: Library kinds a sample entry may declare. `gex` is the whole-transcriptome
#: channel that every donor must have; the rest are enrichment channels.
GEX = "gex"
ENRICHMENT_KINDS = ("eber", "twist", "ebvseq")
LIBRARY_KINDS = (GEX,) + ENRICHMENT_KINDS

#: `library_prep` values that imply the entry is an enrichment channel.
_PREP_TO_KIND = {
    "none": GEX, "v1": "ebvseq", "v2": "ebvseq", "v2.2": "ebvseq",
    "latency16": "eber", "twist": "twist",
}


def infer_library(sample: Mapping, study_prep: Optional[str]) -> str:
    """The library kind for an entry, explicit field winning over inference.

    Inference order: an explicit `library` field; then the study's
    `library_prep`; then the sample name's suffix, which is what an earlier
    cohort encoded (`donor1_GEX`). Name parsing is LAST and only a fallback --
    it is exactly the guessing this module exists to replace.
    """
    lib = (sample.get("library") or "").strip().lower()
    if lib:
        if lib not in LIBRARY_KINDS:
            raise ValueError(
                f"sample {sample.get('name')!r}: library must be one of "
                f"{list(LIBRARY_KINDS)}, got {lib!r}")
        return lib
    if study_prep:
        got = _PREP_TO_KIND.get(str(study_prep).strip().lower())
        if got:
            return got
    name = str(sample.get("name") or "")
    for kind in LIBRARY_KINDS:
        if name.lower().endswith("_" + kind):
            return kind
    return GEX


def infer_donor(sample: Mapping) -> str:
    """The donor an entry belongs to.

    Explicit `donor` wins. Otherwise the name with a recognised library suffix
    stripped, so `sampleG6_EBER` and `sampleG6_GEX` group without anyone declaring it.
    """
    d = (sample.get("donor") or "").strip()
    if d:
        return d
    name = str(sample.get("name") or "")
    low = name.lower()
    for kind in LIBRARY_KINDS:
        if low.endswith("_" + kind):
            return name[: -(len(kind) + 1)]
    return name


def normalise(cfg: Dict) -> Dict:
    """Fill `donor` and `library` on every sample entry. Idempotent."""
    prep = cfg.get("library_prep")
    for s in cfg.get("samples") or []:
        s["library"] = infer_library(s, prep)
        s["donor"] = infer_donor(s)
    return cfg


def donors_missing_gex(cfg: Mapping) -> Dict[str, List[str]]:
    """Donors that have an enrichment channel and no GEX channel.

    Returns `{donor: [library kinds present]}`, empty when every donor is
    covered. Only looks WITHIN this config -- a donor whose GEX lives in a
    separate run is invisible here, which is why the guard is waivable.
    """
    by_donor: Dict[str, Set[str]] = {}
    for s in cfg.get("samples") or []:
        by_donor.setdefault(infer_donor(s), set()).add(
            infer_library(s, cfg.get("library_prep")))
    return {d: sorted(k) for d, k in by_donor.items() if GEX not in k}


def assert_gex_present(cfg: Mapping) -> None:
    """Refuse a run whose donors have enrichment channels but no GEX.

    Raises:
        ValueError: At least one donor has no GEX channel and
            `gex_absent_ack` is not set.
    """
    missing = donors_missing_gex(cfg)
    if not missing:
        return
    if cfg.get("gex_absent_ack"):
        logger.warning(
            "gex_absent_ack: this config has no standard gene-expression "
            "(GEX) library for %d donor(s): %s. An enriched library holds "
            "mostly different EBV molecules from the GEX library of the same "
            "cells, so results from this config alone miss the ones only the "
            "GEX library holds.",
            len(missing), ", ".join(sorted(missing)))
        return
    lines = "\n".join(f"  {d}: has {k}, no gex" for d, k in sorted(missing.items()))
    raise ValueError(
        f"{len(missing)} donor(s) have an enriched library but no standard "
        f"gene-expression (GEX) library in this config:\n{lines}\n\n"
        "An enriched library and the GEX library of the same cells hold "
        "mostly different EBV molecules, so calls from the enriched library "
        "alone miss cells. `library_prep` applies to the whole config, so a "
        "library listed above is treated as enriched because of the prep you "
        "declared, whatever its file is named. Do one of:\n"
        "  1. If a library above IS your gene expression library, and it "
        "reads as enriched only because its cDNA was primer-spiked before the "
        "size split, give that sample `library: gex`. Leave `library_prep` "
        "alone, because the primers really were in the tube. Only for a "
        "whole-transcriptome library: never set this on a real enriched "
        "library, which is the silent failure this check exists to catch.\n"
        "  2. Run the GEX libraries in their own config (`library_prep: "
        "none` for an unprimed library, or the pool that was in the tube plus "
        "`library: gex` for a spiked one). In this config set "
        "`gex_absent_ack: true`, and give each enriched sample "
        "`paired_cellranger_dir:` (the Cell Ranger outs/ of its GEX library) "
        "so its cells come from the GEX run. `rebveal merge` can then pool "
        "the two runs.\n"
        "  3. If these cells have no GEX library, set `gex_absent_ack: true`.")


def group_by_donor(cfg: Mapping) -> Dict[str, Dict[str, Dict]]:
    """`{donor: {library_kind: sample_entry}}`, for a downstream merge."""
    out: Dict[str, Dict[str, Dict]] = {}
    for s in cfg.get("samples") or []:
        out.setdefault(infer_donor(s), {})[
            infer_library(s, cfg.get("library_prep"))] = dict(s)
    return out
