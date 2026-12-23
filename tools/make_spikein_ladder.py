"""Build an in-silico spike-in ladder with GROUND TRUTH labels.

WHY
---
Every sensitivity change made to this tool is scored on obligate positives --
LCLs, which are ~100% infected -- with no false-positive counterpart. That is
the exact failure mode this project has documented: a "+1568% EBV UMI"
improvement once standardised an alignment artifact, and one call set shrank
by more than half once its artifacts were removed. A recall number with no FPR beside it cannot
distinguish a real gain from a moved threshold.

There are only three genuine negatives in existence for this problem, and two of
them need new sequencing. The third is constructible today:

    a cell carrying ONLY ambient EBV is a true negative, by construction.

CONSTRUCTION
------------
Positives: the EBV gene profile of a real, strongly-infected cell, transplanted
onto a fresh barcode. Real reads, real UMI structure, real gene composition.

Negatives: the EBV gene profile of a real EMPTY DROPLET, transplanted onto a
barcode given cell-level host depth. Empty droplets contain only ambient RNA, so
such a barcode is a cell that has seen ambient and is not infected. It is drawn
from the same population the caller fits its null on, which is the point.

At spike = 0% every call is a false positive, and that is the FPR.
At spike > 0% recall and FPR are read off the same run.

WHAT THIS CANNOT DO
-------------------
It reuses profiles from ONE library, so it inherits that library's ambient
composition and cannot detect a bias shared by the whole run (e.g. a mismapping
artifact present in every barcode). A shuffled-EBV decoy contig, which needs
realignment, is the control that catches those. This is the cheap half.
"""

from __future__ import annotations

import argparse
import csv
import logging
import pickle
import random
from pathlib import Path
from typing import Dict, List, Set, Tuple

logger = logging.getLogger(__name__)

FORMAT_KEY = "__format_version__"


def load_pickle(path: Path) -> Tuple[dict, object]:
    with path.open("rb") as handle:
        data = pickle.load(handle)
    fmt = data.get(FORMAT_KEY)
    return data, fmt


def molecules(gene_map: Dict[str, Dict[str, int]], min_reads: int = 2) -> int:
    """UMIs with at least `min_reads` supporting reads."""
    return sum(
        1 for _g, umis in gene_map.items()
        for _u, reads in umis.items() if reads >= min_reads
    )


def build_ladder(
    per_threshold: dict,
    cell_barcodes: Set[str],
    depths: Dict[str, int],
    spike_fracs: List[float],
    n_cells: int,
    min_pos_molecules: int,
    seed: int,
) -> Tuple[dict, Dict[str, Dict[str, bool]], Dict[str, Dict[str, int]]]:
    """Return (pickle_payload, truth_by_sample, depth_by_sample)."""
    rng = random.Random(seed)
    thresholds = sorted(t for t in per_threshold if isinstance(t, float))
    top = max(thresholds)
    top_map = per_threshold[top]

    donors_pos = [
        bc for bc in top_map
        if bc in cell_barcodes and molecules(top_map[bc]) >= min_pos_molecules
    ]
    donors_neg = [bc for bc in top_map if bc not in cell_barcodes]
    if not donors_pos:
        raise ValueError(
            f"no cell carries >= {min_pos_molecules} molecules; nothing to spike"
        )
    if not donors_neg:
        raise ValueError("no empty droplets available to serve as true negatives")

    # Cell-level host depths, sampled from real cells so the negatives are not
    # trivially separable by depth alone.
    cell_depths = [depths[bc] for bc in cell_barcodes if depths.get(bc, 0) > 0]
    if not cell_depths:
        raise ValueError("no cell has a host depth; cannot build realistic barcodes")

    logger.info(
        "donor pools: %d positive cells (>=%d molecules), %d empty droplets",
        len(donors_pos), min_pos_molecules, len(donors_neg),
    )

    payload: dict = {}
    truth: Dict[str, Dict[str, bool]] = {}
    depth_out: Dict[str, Dict[str, int]] = {}

    for frac in spike_fracs:
        sample = f"SPIKE{frac:g}".replace(".", "p")
        n_pos = int(round(n_cells * frac))
        n_neg = n_cells - n_pos
        per_t: dict = {t: {} for t in thresholds}
        truth[sample] = {}
        depth_out[sample] = {}

        picks = (
            [(rng.choice(donors_pos), True) for _ in range(n_pos)]
            + [(rng.choice(donors_neg), False) for _ in range(n_neg)]
        )
        rng.shuffle(picks)

        for i, (donor, is_pos) in enumerate(picks):
            bc = f"{'P' if is_pos else 'N'}{i:07d}"
            for t in thresholds:
                src = per_threshold[t].get(donor)
                if src:
                    per_t[t][bc] = {g: dict(u) for g, u in src.items()}
            truth[sample][bc] = is_pos
            depth_out[sample][bc] = rng.choice(cell_depths)

        # Carry the real empty droplets through untouched: the caller needs
        # them for its ambient null, and reusing the genuine ones keeps the
        # null honest rather than synthesised.
        for bc in donors_neg:
            key = f"AMB_{bc}"
            for t in thresholds:
                src = per_threshold[t].get(bc)
                if src:
                    per_t[t][key] = {g: dict(u) for g, u in src.items()}
            depth_out[sample][key] = depths.get(bc, 0)

        payload[sample] = per_t
        logger.info("%s: %d positives / %d negatives / %d ambient barcodes",
                    sample, n_pos, n_neg, len(donors_neg))

    return payload, truth, depth_out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pickle", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True,
                        help="real metadata; its barcodes define what is a cell")
    parser.add_argument("--ncount", type=Path, required=True,
                        help="host depth for every barcode, cells and empties")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--spikes", type=float, nargs="+",
                        default=[0.0, 0.001, 0.01, 0.1])
    parser.add_argument("--n-cells", type=int, default=20000)
    parser.add_argument("--min-pos-molecules", type=int, default=5)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="  %(message)s")

    data, fmt = load_pickle(args.pickle)
    sample_key = [k for k in data if k != FORMAT_KEY][0]
    per_threshold = data[sample_key]

    cell_barcodes = {
        r["barcode"] for r in csv.DictReader(args.metadata.open())
    }
    depths: Dict[str, int] = {}
    for row in csv.DictReader(args.ncount.open()):
        bc = row["cell"].split("_", 1)[-1]
        try:
            depths[bc] = int(float(row.get("nCount_RNA") or 0))
        except ValueError:
            continue

    payload, truth, depth_out = build_ladder(
        per_threshold, cell_barcodes, depths, args.spikes,
        args.n_cells, args.min_pos_molecules, args.seed,
    )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_pkl = args.out_dir / "rebveal_cell_genes.pkl"
    # Only carry the version key if the source actually had one. Writing a
    # None under it makes every loader treat it as a sample and crash on
    # `NoneType has no attribute items`.
    if fmt is not None:
        payload[FORMAT_KEY] = fmt
    with out_pkl.open("wb") as handle:
        pickle.dump(payload, handle)

    with (args.out_dir / "rebveal_ncount.csv").open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["cell", "nCount_RNA"])
        for sample, d in depth_out.items():
            for bc, n in d.items():
                w.writerow([f"{sample}_{bc}", n])

    # Only the synthetic CELLS are annotated. The carried-through ambient
    # barcodes are deliberately absent, so the caller sees them as empty
    # droplets and can fit its null on them.
    with (args.out_dir / "rebveal_metadata.csv").open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["cell", "sample", "barcode", "is_b_cell", "celltype"])
        for sample, d in truth.items():
            for bc in d:
                w.writerow([f"{sample}_{bc}", sample, bc, "True", "B_cell"])

    with (args.out_dir / "truth.csv").open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["sample", "barcode", "is_positive"])
        for sample, d in truth.items():
            for bc, is_pos in sorted(d.items()):
                w.writerow([sample, bc, int(is_pos)])

    print(f"\nwrote ladder to {args.out_dir}")
    for sample, d in truth.items():
        n_pos = sum(d.values())
        print(f"  {sample}: {n_pos:,} true positives / {len(d):,} cells "
              f"({100 * n_pos / len(d):.2f}%)")


if __name__ == "__main__":
    main()
