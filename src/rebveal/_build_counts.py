"""Build a format-2 count pickle from a STARsolo Solo.out matrix.

This is the ENRICHED substrate: STARsolo GeneFull counts the whole gene body
(expression-dominated), which separates real EBV+ cells from ambient far
better than the amplicon-window BAM rescue (validated on an amplicon-enriched library: matrix build
reproduces the reference calls; amplicon build under-counts). STARsolo already
UMI-collapses, so per (barcode, gene) we have a UMI count; we materialize a
synthetic per-UMI dict of that cardinality so the format-2 caller path
(_pickle_compat, which does len(umi_dict)) recovers the count.
"""
from __future__ import annotations
import gzip, os, pickle
from pathlib import Path
from typing import Dict, List, Tuple
from scipy.io import mmread


def _open(p: str):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def _find(solo_dir: str, base: str) -> str:
    for ext in (".gz", ""):
        p = os.path.join(solo_dir, base + ext)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(f"Missing {base}[.gz] in {solo_dir}")


def read_solo_matrix(solo_dir: str):
    """Return (matrix csc [genes x cells], barcodes, gene_names)."""
    mat = mmread(_find(solo_dir, "matrix.mtx")).tocsc()
    with _open(_find(solo_dir, "barcodes.tsv")) as f:
        barcodes = [l.strip() for l in f]
    genes = []
    with _open(_find(solo_dir, "features.tsv")) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            genes.append(parts[1] if len(parts) > 1 else parts[0])
    return mat, barcodes, genes


def _norm(bc: str) -> str:
    return bc[:-2] if bc.endswith("-1") else bc


def build_counts(samples: List[Tuple[str, str]], out_path: str) -> Dict:
    """Build a format-2 pickle {sample: {0.1: {bc: {gene: {umi: 1}}}}}.

    Walks the CSC structure directly (`indptr`/`indices`/`data`) instead of
    `mat.getcol(j)` + `col.nonzero()` + per-element `col[idx, 0]` indexing --
    each of those re-slices/re-derives the column from scratch, which is
    quadratic-ish over a wide matrix. Column j's nonzero rows/values are
    exactly `indices[indptr[j]:indptr[j+1]]` / `data[indptr[j]:indptr[j+1]]`.
    """
    out: Dict = {}
    for sample_id, solo_dir in samples:
        mat, barcodes, genes = read_solo_matrix(solo_dir)
        indptr, indices, data = mat.indptr, mat.indices, mat.data
        sample_data: Dict = {}
        for j, raw_bc in enumerate(barcodes):
            start, end = indptr[j], indptr[j + 1]
            if start == end:
                continue
            bc = _norm(raw_bc)
            gene_map = {}
            for idx, count in zip(indices[start:end], data[start:end]):
                count = int(count)
                if count > 0:
                    gene_map[genes[idx]] = {f"u{i}": 1 for i in range(count)}
            if gene_map:
                sample_data[bc] = gene_map
        out[sample_id] = {0.1: sample_data}
    with open(out_path, "wb") as f:
        pickle.dump(out, f, protocol=4)
    return out
