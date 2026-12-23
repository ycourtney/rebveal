"""Pickle loader for rebveal v2 per-UMI read-count pickles.

v2 pickles store ``{sample: {threshold: {barcode: {gene: {umi: int_read_count}}}}}``.
The per-UMI read support lets downstream code reject ambient singleton UMIs,
but in rebveal v1.0 the caller consumes a simplified ``{gene: umi_count}``
view, which is what :func:`load_pickle` returns.
"""
from __future__ import annotations

import pickle
import re
from pathlib import Path
from typing import Any, Dict, Iterable, Optional, Tuple

#: UMI names `_build_counts` invents for a STARsolo matrix, which is already
#: UMI-collapsed and so has no real UMI sequences or read counts to store.
_SYNTHETIC_UMI_RE = re.compile(r"^u\d+$")


def load_raw(path: Path) -> Dict[str, Any]:
    """Unpickle a v2 pickle as stored, with per-UMI read counts intact.

    A cohort pickle can be large. A caller that needs more than one of the
    summaries below loads it once with this and hands the result to each as
    ``raw=``.

    Args:
        path: v2 pickle path.

    Returns:
        ``{sample: {threshold: {barcode: {gene: {umi: read_count}}}}}``.
    """
    with open(path, "rb") as f:
        return pickle.load(f)


def carries_read_support(path: Path, raw: Optional[Dict[str, Any]] = None) -> bool:
    """Whether a pickle records how many reads support each molecule.

    A pickle built from a STARsolo matrix does not: every molecule is a
    placeholder UMI with a read count of exactly 1, so a read-support floor
    above 1 removes all of them. A pickle built from the BAM does, even when
    its molecules all happen to be singletons.

    Args:
        path: v2 pickle path.
        raw: The pickle's contents if already loaded (see :func:`load_raw`);
            `path` is then not opened.

    Returns:
        False when the pickle holds molecules and every one is a placeholder;
        True otherwise, including for a pickle with no molecules at all.
    """
    if raw is None:
        raw = load_raw(path)
    seen_any = False
    for thresh_map in raw.values():
        for bc_map in thresh_map.values():
            for gene_map in bc_map.values():
                for umi_counts in gene_map.values():
                    if not isinstance(umi_counts, dict):
                        return True
                    for umi, count in umi_counts.items():
                        seen_any = True
                        if count != 1 or not _SYNTHETIC_UMI_RE.match(str(umi)):
                            return True
    return not seen_any


def load_pickle(
    path: Path,
    min_reads: int = 1,
    raw: Optional[Dict[str, Any]] = None,
) -> Dict[str, Dict[float, Dict[str, Dict[str, int]]]]:
    """Load a rebveal v2 pickle and collapse to ``{gene: umi_count}``.

    Args:
        path: Pickle file path.
        min_reads: Minimum reads supporting a molecule for it to be counted.

            Default 1 counts every UMI, which is what rebveal has always done
            and is preserved so no historical number moves silently.

            Recommended practice is **2**: at 99.4% sequencing
            saturation a single-read molecule is UMI error, and that rule is
            what eliminated one library whose EBV molecules were 100% singletons. Measured on the Raji
            ground-truth fixture -- 27.4% of its molecules are singletons:

                >=1 read  : 1,149 molecules, 212 EBV+ cells
                >=2 reads :   834 molecules, 197 EBV+ cells
                >=3 reads :   282 molecules, 115 EBV+ cells

            On a 100%-infected line the filter costs 7% of calls. At a patient
            prevalence of 1-30 per 10K, where ambient singletons dominate the
            numerator, the proportional effect is far larger.

    Raises:
        ValueError: If ``min_reads`` is below 1.

    Returns:
        ``{sample: {threshold: {barcode: {gene: umi_count}}}}``.
    """
    if min_reads < 1:
        raise ValueError(f"min_reads must be >= 1, got {min_reads}")

    if raw is None:
        raw = load_raw(path)

    out: Dict[str, Dict[float, Dict[str, Dict[str, int]]]] = {}
    for sample_id, thresh_map in raw.items():
        out_sample: Dict[float, Dict[str, Dict[str, int]]] = {}
        for thresh, bc_map in thresh_map.items():
            out_bc: Dict[str, Dict[str, int]] = {}
            for bc, gene_map in bc_map.items():
                # `len(umi_counts)` counts every UMI regardless of read
                # support; that is the historic behaviour and the reason the
                # >=2-read rule was never applied by the caller.
                collapsed = {
                    gene: sum(1 for c in umi_counts.values() if c >= min_reads)
                    for gene, umi_counts in gene_map.items() if umi_counts
                }
                collapsed = {g: n for g, n in collapsed.items() if n}
                if collapsed:
                    out_bc[bc] = collapsed
            out_sample[thresh] = out_bc
        out[sample_id] = out_sample
    return out


def distinct_umi_counts(
    path: Path,
    min_reads: int = 1,
    raw: Optional[Dict[str, Any]] = None,
) -> Dict[str, Dict[float, Dict[str, int]]]:
    """Distinct molecules per barcode, counted ACROSS genes.

    `load_pickle` collapses each gene independently, so summing its output
    counts (gene, UMI) PAIRS rather than molecules. Where two annotated
    features overlap -- `EBV_DEL_region`/`LF2`, `BALF4`/`A73` -- one molecule
    is assigned to both and counted twice. Measured on the 20260829 cohort:
    one library reports 30 gene-UMI pairs for 23 distinct UMIs, another 168 for 159, so
    roughly 5-6% inflation concentrated in exactly the cells that carry the
    overlapping loci.

    This is a REPORTING correction only. The per-gene vectors that the ambient
    GLM and the deviance tests consume are deliberately left alone: the model
    is fitted on gene-level counts and changing them would move every call. Use
    this for the molecule numbers a human reads.

    Args:
        path: Pickle file path.
        min_reads: Minimum reads supporting a molecule, as `load_pickle`.

    Raises:
        ValueError: If `min_reads` is below 1.

    Returns:
        `{sample: {threshold: {barcode: n_distinct_umi}}}`.
    """
    if min_reads < 1:
        raise ValueError(f"min_reads must be >= 1, got {min_reads}")
    if raw is None:
        raw = load_raw(path)
    out: Dict[str, Dict[float, Dict[str, int]]] = {}
    for sample_id, thresh_map in raw.items():
        out_sample: Dict[float, Dict[str, int]] = {}
        for thresh, bc_map in thresh_map.items():
            out_bc: Dict[str, int] = {}
            for bc, gene_map in bc_map.items():
                seen = set()
                for umi_counts in gene_map.values():
                    if not umi_counts:
                        continue
                    seen.update(u for u, c in umi_counts.items() if c >= min_reads)
                if seen:
                    out_bc[bc] = len(seen)
            out_sample[thresh] = out_bc
        out[sample_id] = out_sample
    return out


def detect_format_version(path: Path,
                          raw: Optional[Dict[str, Any]] = None) -> int:
    """Return 2 for a valid v2 pickle. Raises ValueError for v1 or empty."""
    if raw is None:
        raw = load_raw(path)
    for thresh_map in raw.values():
        for bc_map in thresh_map.values():
            for gene_map in bc_map.values():
                if not gene_map:
                    continue
                sample_value = next(iter(gene_map.values()))
                if isinstance(sample_value, dict):
                    return 2
                raise ValueError(
                    f"Pickle {path} is legacy v1 format (int-valued inner dict). "
                    f"Rebuild with `python -m rebveal._build_pickle` for v2."
                )
    raise ValueError(f"Pickle {path} is empty or has unrecognized shape")


#: Thresholds reported in every run's sensitivity table. 1 is the current
#: default; 2 is the recommended floor where read support is recorded.
DEFAULT_SENSITIVITY_THRESHOLDS: Tuple[int, ...] = (1, 2, 3)


def read_support_sensitivity(
    path: Path,
    thresholds: Iterable[int] = DEFAULT_SENSITIVITY_THRESHOLDS,
    current: int = 1,
    raw: Optional[Dict[str, Any]] = None,
) -> Dict[int, Dict[str, object]]:
    """What each read-support threshold would have counted.

    The threshold is a scientific choice, not a tuning knob, and it is the
    parameter most likely to be questioned. rebveal counts every UMI
    (``min_reads=1``) while ``>=2`` is the recommended floor, so every run
    reports the sensitivity rather than leaving the gap to be rediscovered.

    Measured on the Raji ground-truth fixture, 27.4% of whose molecules are
    singletons: 1,149 molecules / 212 cells at ``>=1``; 834 / 197 at ``>=2``;
    282 / 115 at ``>=3``. On a 100%-infected line the filter costs 7% of calls;
    at a patient prevalence of 1-30 per 10K, where ambient singletons dominate a
    small numerator, the proportional effect is larger.

    Args:
        path: v2 pickle path.
        thresholds: Read-support cutoffs to evaluate.
        current: The threshold actually in use, flagged as ``is_current``.
        raw: The pickle's contents if already loaded (see :func:`load_raw`);
            `path` is then not opened.

    Returns:
        ``{threshold: {molecules, cells, singleton_fraction, is_current}}``.
        ``singleton_fraction`` is over ALL molecules and so is identical at
        every threshold; it is repeated for convenience when a reader looks at
        one row.
    """
    if raw is None:
        raw = load_raw(path)

    all_counts: list = []
    for thresh_map in raw.values():
        for bc_map in thresh_map.values():
            for gene_map in bc_map.values():
                for umi_counts in gene_map.values():
                    all_counts.extend(umi_counts.values())
    n_all = len(all_counts)
    singleton_fraction = (
        sum(1 for c in all_counts if c == 1) / n_all if n_all else 0.0)

    out: Dict[int, Dict[str, object]] = {}
    for thr in thresholds:
        n_mol = 0
        cells = set()
        for sample_id, thresh_map in raw.items():
            for bc_map in thresh_map.values():
                for bc, gene_map in bc_map.items():
                    kept = sum(1 for umi_counts in gene_map.values()
                               for c in umi_counts.values() if c >= thr)
                    if kept:
                        n_mol += kept
                        cells.add((sample_id, bc))
        out[thr] = {"molecules": n_mol, "cells": len(cells),
                    "singleton_fraction": singleton_fraction,
                    "is_current": thr == current}
    return out


def distinct_umi_counts_for_genes(
    path: Path,
    genes: Iterable[str],
    min_reads: int = 1,
    raw: Optional[Dict[str, Any]] = None,
) -> Dict[str, Dict[float, Dict[str, int]]]:
    """Distinct molecules per barcode within a set of genes.

    The same count as :func:`distinct_umi_counts`, restricted to `genes`. Genes
    that share exons (LMP2A and LMP2B) are both credited with a molecule that
    lies in the shared part, so summing their per-gene counts reports more
    molecules than the cell holds. This is a REPORTING number only; the
    per-gene vectors the statistical tests consume are not touched.

    Args:
        path: v2 pickle path.
        genes: Gene names as they appear in the pickle.
        min_reads: Minimum reads supporting a molecule, as `load_pickle`.
        raw: The pickle's contents if already loaded (see :func:`load_raw`);
            `path` is then not opened.

    Raises:
        ValueError: If `min_reads` is below 1.

    Returns:
        ``{sample: {threshold: {barcode: n_distinct_umi}}}``, with an entry
        only for barcodes holding at least one such molecule.
    """
    if min_reads < 1:
        raise ValueError(f"min_reads must be >= 1, got {min_reads}")
    wanted = frozenset(genes)
    if raw is None:
        raw = load_raw(path)
    out: Dict[str, Dict[float, Dict[str, int]]] = {}
    for sample_id, thresh_map in raw.items():
        out_sample: Dict[float, Dict[str, int]] = {}
        for thresh, bc_map in thresh_map.items():
            out_bc: Dict[str, int] = {}
            for bc, gene_map in bc_map.items():
                seen = set()
                for gene, umi_counts in gene_map.items():
                    if gene in wanted and umi_counts:
                        seen.update(u for u, c in umi_counts.items()
                                    if c >= min_reads)
                if seen:
                    out_bc[bc] = len(seen)
            out_sample[thresh] = out_bc
        out[sample_id] = out_sample
    return out
