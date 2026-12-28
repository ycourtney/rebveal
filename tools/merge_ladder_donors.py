"""Pool donor profiles from many libraries into one pickle for the spike-in ladder.

WHY
---
`make_spikein_ladder.py` draws its positives from cells carrying several viral
molecules and its negatives from empty droplets that carry one. A single
library rarely has enough of either: across 62 ANCA libraries the best one held
2 positive donors, and a recall curve by molecule load cannot be built from 2
profiles. Pooling gave 18 positive and 56 negative donors spanning 3 to 37
molecules, which is what made `docs/validation_results.md` possible.

Barcodes are prefixed with their library (`LIB~BARCODE`) so nothing collides.
The prefix uses `~` because rebveal's own cell IDs split on `_`.

WHAT THIS DOES NOT FIX
----------------------
Every profile still comes from one cohort run on one assay, so a bias shared by
every barcode of that cohort, such as a mismapping artifact, is invisible to any
ladder built from it. A scrambled-reference decoy is the control for that.

INPUT
-----
A directory holding one subdirectory per library, each with the files a
`rebveal call` run reads:

    <run-dir>/<library>/rebveal_cell_genes.pkl
    <run-dir>/<library>/rebveal_cell_genes.pkl.reference.json
    <run-dir>/<library>/rebveal_metadata.csv
    <run-dir>/<library>/rebveal_ncount.csv

Pass `--depths DIR` to add droplets that carry no viral molecule, as
`<DIR>/<library>.depths.tsv.gz`, two columns, barcode and host UMI count. They
widen the depth table the ladder samples cell depths from, and let the caller
see the ambient denominator. Without them the only droplets with a depth are
the ones that carry EBV.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import logging
import pickle
from pathlib import Path
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)

FORMAT_KEY = "__format_version__"
MERGED_SAMPLE = "DONORS"


def _sample_key(data: dict) -> str:
    """The one sample a per-library pickle holds."""
    keys = [k for k in data if k != FORMAT_KEY]
    if len(keys) != 1:
        raise ValueError(
            f"expected 1 sample in the pickle, found {len(keys)}: {keys}")
    return keys[0]


def merge(run_dir: Path, depths_dir: Optional[Path]) -> Tuple[
        dict, Optional[dict], List[Tuple[str, str]], List[Tuple[str, str]]]:
    """Pool every library under `run_dir`.

    Args:
        run_dir: Directory of per-library `rebveal call` inputs.
        depths_dir: Optional directory of `<library>.depths.tsv.gz`.

    Returns:
        `(per_threshold, sidecar, cells, depths)`. `sidecar` is None when no
        library carried one.

    Raises:
        ValueError: Libraries disagree on `read_support_unit`, so their counts
            mean different things. Rebuild them under one version instead.
    """
    merged: Dict[float, Dict[str, dict]] = {}
    sidecar: Optional[dict] = None
    side_libs: Dict[str, dict] = {}
    units: Dict[str, str] = {}
    cells: List[Tuple[str, str]] = []
    depths: List[Tuple[str, str]] = []
    n = 0

    for lib_dir in sorted(p for p in run_dir.iterdir() if p.is_dir()):
        lib = lib_dir.name
        pkl = lib_dir / "rebveal_cell_genes.pkl"
        if not pkl.exists():
            continue
        with pkl.open("rb") as handle:
            data = pickle.load(handle)
        key = _sample_key(data)
        for thr, bcmap in data[key].items():
            if not isinstance(thr, float):
                continue
            tgt = merged.setdefault(thr, {})
            for bc, genes in bcmap.items():
                tgt[f"{lib}~{bc}"] = {g: dict(u) for g, u in genes.items()}

        side_path = pkl.with_name(pkl.name + ".reference.json")
        if side_path.exists():
            side = json.loads(side_path.read_text())
            units[lib] = side.get("read_support_unit")
            side_libs.update(side.get("libraries") or {})
            if sidecar is None:
                sidecar = side

        # The metadata is the authority on what is a cell.
        meta = lib_dir / "rebveal_metadata.csv"
        if meta.exists():
            with meta.open(newline="") as handle:
                for row in csv.DictReader(handle):
                    cid = row.get("cell") or row.get("barcode") or ""
                    bc = row.get("barcode") or (
                        cid.split("_", 1)[1] if "_" in cid else cid)
                    cells.append((f"{lib}~{bc}", row.get("is_b_cell", "")))

        seen = set()
        nc = lib_dir / "rebveal_ncount.csv"
        if nc.exists():
            with nc.open(newline="") as handle:
                for row in csv.DictReader(handle):
                    bc = row["barcode"]
                    depths.append((f"{lib}~{bc}", row["nCount_RNA"]))
                    seen.add(bc)

        if depths_dir is not None:
            dp = depths_dir / f"{lib}.depths.tsv.gz"
            if dp.exists():
                with gzip.open(dp, "rt") as handle:
                    for line in handle:
                        bc, host = line.rstrip("\n").split("\t")
                        if bc not in seen:
                            depths.append((f"{lib}~{bc}", host))
        n += 1

    distinct = {u for u in units.values() if u}
    if len(distinct) > 1:
        raise ValueError(
            "libraries disagree on read_support_unit "
            f"({sorted(distinct)}), so their counts mean different things and "
            "cannot be pooled. Rebuild them all under one version.")
    if sidecar is not None:
        sidecar["libraries"] = side_libs
    logger.info("merged %d libraries, read_support_unit=%s", n,
                next(iter(distinct), "unknown"))
    return merged, sidecar, cells, depths


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True,
                        help="directory of per-library rebveal call inputs")
    parser.add_argument("--depths", type=Path, default=None,
                        help="directory of <library>.depths.tsv.gz, to add "
                             "droplets carrying no viral molecule")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--log-level", default="INFO")
    args = parser.parse_args()
    logging.basicConfig(level=args.log_level, format="  %(message)s")

    merged, sidecar, cells, depths = merge(args.run_dir, args.depths)
    if not merged:
        raise SystemExit(f"no per-library pickle found under {args.run_dir}")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_pkl = args.out_dir / "donors.pkl"
    with out_pkl.open("wb") as handle:
        pickle.dump({MERGED_SAMPLE: merged}, handle)
    if sidecar is not None:
        out_pkl.with_name(out_pkl.name + ".reference.json").write_text(
            json.dumps(sidecar, indent=1))

    # make_spikein_ladder.py reads a `barcode` column from --metadata and a
    # `cell` column from --ncount.
    with (args.out_dir / "donor_metadata.csv").open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["barcode", "is_b_cell"])
        w.writerows(cells)
    with (args.out_dir / "donor_ncount.csv").open("w", newline="") as handle:
        w = csv.writer(handle)
        w.writerow(["cell", "nCount_RNA"])
        w.writerows(depths)

    top = max(merged)
    print(f"\nwrote donors to {args.out_dir}")
    print(f"  barcodes at top threshold {top}: {len(merged[top]):,}")
    print(f"  cells: {len(cells):,}   depth rows: {len(depths):,}")
    if sidecar is None:
        print("  WARNING: no library carried a .reference.json sidecar, so the "
              "ladder will have none and the caller will refuse read support")


if __name__ == "__main__":
    main()
