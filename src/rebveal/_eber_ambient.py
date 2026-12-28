"""Ambient context for the `eber_candidate` tier: EBER in empty droplets.

The header of `ebv_positive_cells.csv` sets the candidate count beside the
share of empty droplets that hold a screened EBER molecule. That share is only
worth printing when the droplets really are empty, so the rule is strict and
per sample:

* the barcode is in the depth table, the metadata does not call it a cell,
  and it is not excluded;
* its depth is at least `MIN_EMPTY_DEPTH` UMIs and at most
  `MAX_DEPTH_FRACTION` of the 1st percentile of that sample's annotated
  cells' depth. A barcode as deep as a cell is a cell the metadata left out
  (a QC drop), and it would carry real EBER;
* a sample with fewer than `MIN_EMPTY_DROPLETS` such barcodes contributes
  nothing.

The rate pools the samples that contribute, and the projection multiplies by
the B cells of those samples only. This is context for a reader. No call, no
test and no candidate depends on it.
"""
from __future__ import annotations

from typing import Any, Dict, Iterable, List, Mapping, Optional, Set, Tuple

import numpy as np

from rebveal._eber_candidates import EberMolecules

__all__ = ["MIN_EMPTY_DEPTH", "MAX_DEPTH_FRACTION", "MIN_EMPTY_DROPLETS",
           "CELL_DEPTH_PERCENTILE", "DEPTH_RULE", "empty_droplets",
           "ambient_context", "count_droplets_with_eber"]

MIN_EMPTY_DEPTH: float = 10.0
MAX_DEPTH_FRACTION: float = 0.1
CELL_DEPTH_PERCENTILE: float = 1.0
MIN_EMPTY_DROPLETS: int = 100
#: The rule in a few words, for the header line.
DEPTH_RULE: str = ("depth-table barcodes that are not cells, with 10 or more "
                   "UMIs and at most a tenth of the depth of that sample's "
                   "shallowest 1% of cells")

_CellKey = Tuple[str, str]


def count_droplets_with_eber(keys: Iterable[_CellKey],
                             found: Mapping[Tuple[str, Any, str], EberMolecules],
                             thresholds: Mapping[str, Any]) -> int:
    """How many of `keys` hold at least 1 screen-passing EBER molecule.

    Args:
        keys: `(sample, barcode)` pairs, for instance the empty droplets.
        found: The output of :func:`collect_eber_molecules`.
        thresholds: Each sample's threshold in use.
    """
    n = 0
    for sample, barcode in keys:
        hit = found.get((sample, thresholds.get(sample), barcode))
        n += bool(hit is not None and hit.n_pass >= 1)
    return n


def empty_droplets(sample: str, depth: Mapping[_CellKey, float],
                   cells: Set[_CellKey],
                   excluded: Iterable[_CellKey] = ()) -> List[_CellKey]:
    """The barcodes of one sample that count as empty droplets.

    Args:
        sample: The sample name.
        depth: `{(sample, barcode): UMIs}`, the depth table.
        cells: Every barcode the metadata calls a cell.
        excluded: Barcodes the metadata set aside.

    Returns:
        The qualifying `(sample, barcode)` keys, sorted. Empty when the sample
        has no annotated cell with a depth, since there is then no ceiling.
    """
    cell_depths = [d for k, d in depth.items() if k[0] == sample and k in cells]
    if not cell_depths:
        return []
    ceiling = MAX_DEPTH_FRACTION * float(
        np.percentile(cell_depths, CELL_DEPTH_PERCENTILE))
    skip = set(excluded)
    return sorted(k for k, d in depth.items()
                  if k[0] == sample and k not in cells and k not in skip
                  and MIN_EMPTY_DEPTH <= d <= ceiling)


def ambient_context(samples: Iterable[str], depth: Mapping[_CellKey, float],
                    cells: Set[_CellKey], excluded: Iterable[_CellKey],
                    b_cells: Iterable[_CellKey],
                    found: Mapping[Tuple[str, Any, str], EberMolecules],
                    thresholds: Mapping[str, Any]) -> Optional[Dict[str, Any]]:
    """Count EBER in empty droplets over the samples that have enough of them.

    Args:
        samples: The samples the tier ran on.
        depth: The depth table.
        cells: Every annotated cell.
        excluded: Barcodes the metadata set aside.
        b_cells: Every B cell of the run.
        found: The output of `collect_eber_molecules`.
        thresholds: Each sample's threshold in use.

    Returns:
        None when no sample contributes. Otherwise the pooled counts: empty
        droplets examined, how many hold a screened EBER molecule, the B
        cells of the contributing samples, the projection, and which samples
        contributed out of how many.
    """
    samples = sorted(set(samples))
    excluded = set(excluded)
    used: List[str] = []
    n = k = 0
    for sample in samples:
        droplets = empty_droplets(sample, depth, cells, excluded)
        if len(droplets) < MIN_EMPTY_DROPLETS:
            continue
        used.append(sample)
        n += len(droplets)
        k += count_droplets_with_eber(droplets, found, thresholds)
    if not used:
        return None
    n_b = sum(1 for key in b_cells if key[0] in used)
    return {
        "n_empty_droplets": n,
        "n_empty_droplets_with_eber": k,
        "n_b_cells": n_b,
        "expected_b_cells_with_eber": k / n * n_b,
        "samples": used,
        "n_samples_total": len(samples),
        "rule": DEPTH_RULE,
    }
