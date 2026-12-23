#!/usr/bin/env python3
"""Generate `examples/mini/`: a fully synthetic mini cohort for exercising
the rebveal build -> annotate -> call chain without STAR, samtools, or
Cell Ranger.

Mirrors the fixture in `tests/test_examples.py`: one strong Latency-III
B cell (barcode `AAAC`) plus 200 background cells.

Writes:
    examples/mini/solo/
        features.tsv.gz, barcodes.tsv.gz, matrix.mtx
        -- a STARsolo `Solo.out/GeneFull_ExonOverIntron/raw`-equivalent
           EBV count matrix (4 latency genes x 201 cells). Input to
           `rebveal build-counts`.
    examples/mini/filtered/
        features.tsv.gz, barcodes.tsv.gz, matrix.mtx.gz
        -- a CellRanger `filtered_feature_bc_matrix`-equivalent HOST
           matrix (B/T marker genes x 201 cells). Input to
           `rebveal annotate-cells`.
    examples/mini/mini.yaml
        -- the calling config consumed by `rebveal call --config`.

Run:
    python examples/make_mini.py            # rewrites examples/mini/ in place
    python examples/make_mini.py --out DIR  # writes DIR/{solo,filtered,mini.yaml}

The output is byte-for-byte reproducible: the gzip members carry no timestamp
and no file name, so regenerating over the checked-in copy leaves git clean.

See `examples/README.md` for the full command sequence this feeds into.
"""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path
from typing import List, Optional, Sequence

import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
MINI = HERE / "mini"

# Same barcode universe as tests/test_examples.py: one named cell + 200
# background cells (empty-droplet / non-B stand-ins for the ambient model).
BARCODES = ["AAAC-1"] + [f"BC{i:03d}-1" for i in range(200)]

EBV_GENES = ["EBER1", "EBER2", "LMP1", "LMP2A"]
HOST_GENES = ["CD19", "CD79A", "CD3D", "CD3E"]  # 2 B markers, 2 T markers


def _write_gz(path: Path, payload: bytes) -> None:
    """Write `payload` gzipped, with nothing in the header that varies.

    `gzip.open` stamps the current time and the file name into the member
    header, so two runs produced different bytes for identical content and
    every regeneration showed up as a modified tracked file.
    """
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            gz.write(payload)


def _write_matrix(out_dir: Path, genes: List[str], dense: List[List[int]],
                  gzip_matrix: bool) -> None:
    """Write features, barcodes and the Matrix Market file into `out_dir`."""
    out_dir.mkdir(parents=True, exist_ok=True)
    _write_gz(out_dir / "features.tsv.gz",
              "".join(f"E_{g}\t{g}\tGene Expression\n" for g in genes).encode())
    _write_gz(out_dir / "barcodes.tsv.gz",
              "".join(b + "\n" for b in BARCODES).encode())
    # Name the .mtx target explicitly. scipy < 1.13 appended ".mtx" to a
    # target with no extension; modern scipy writes exactly the name given, so
    # `mmwrite(dir / "matrix")` produced a file called `matrix` and the gzip
    # step below then failed on the missing `matrix.mtx`.
    raw = out_dir / "matrix.mtx"
    mmwrite(str(raw), csc_matrix(np.array(dense)))
    if gzip_matrix:
        _write_gz(out_dir / "matrix.mtx.gz", raw.read_bytes())
        raw.unlink()


def make_solo(out: Path = MINI) -> None:
    """Solo.out-equivalent EBV matrix: AAAC gets a strong Latency-III profile."""
    dense = np.zeros((len(EBV_GENES), len(BARCODES)), dtype=int)
    dense[:, 0] = [9, 9, 9, 9]  # AAAC: EBER1/EBER2/LMP1/LMP2A all present
    _write_matrix(out / "solo", EBV_GENES, dense.tolist(), gzip_matrix=False)


def make_filtered(out: Path = MINI) -> None:
    """filtered_feature_bc_matrix-equivalent HOST matrix for annotate-cells.

    AAAC carries a strong CD19/CD79A (B marker) signal so the marker
    classifier in `rebveal._annotate_cells` calls it a B cell. The
    background cells carry a weak CD3 (T marker) signal so they're
    classified non-B -- the false-positive reference set the caller's
    ambient model needs.
    """
    dense = np.zeros((len(HOST_GENES), len(BARCODES)), dtype=int)
    dense[0:2, 0] = [20, 15]  # AAAC: CD19=20, CD79A=15
    dense[2, 1:] = 3  # background: CD3D=3 (non-B)
    _write_matrix(out / "filtered", HOST_GENES, dense.tolist(), gzip_matrix=True)


def make_config(out: Path = MINI) -> None:
    """Calling config for `rebveal call --config examples/mini/mini.yaml`.

    `output_dir: results` resolves relative to this file's directory (see
    `rebveal._call_internal`'s config-mode path resolution), so
    `rebveal build-counts` / `rebveal annotate-cells` should write into
    `examples/mini/results/` -- see `examples/README.md`.
    """
    cfg = """\
# Calling config for the mini example. Points `rebveal call` at the
# rebveal_cell_genes.pkl / rebveal_ncount.csv / rebveal_metadata.csv that
# `rebveal build-counts` + `rebveal annotate-cells` write into output_dir
# (see examples/README.md for the full command sequence).
samples:
  - name: "S1"

output_dir: "results"

pipeline:
  fdr_t3: 0.01
  fdr_t4: 0.01
  paired: false

latency_genes: [EBER1, EBER2, LMP1, LMP2A]
lytic_genes: [BZLF1]
"""
    out.mkdir(parents=True, exist_ok=True)
    (out / "mini.yaml").write_text(cfg)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Write the mini cohort, by default over the checked-in `examples/mini/`."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--out", type=Path, default=MINI,
                        help="directory to write into (default: examples/mini)")
    out = parser.parse_args(argv).out
    make_solo(out)
    make_filtered(out)
    make_config(out)
    print(f"Wrote {out / 'solo'}/, {out / 'filtered'}/, {out / 'mini.yaml'}")


if __name__ == "__main__":
    main()
