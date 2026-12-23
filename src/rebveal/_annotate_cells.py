#!/usr/bin/env python3
"""
Marker-based cell type annotation from CellRanger filtered matrix.
Writes ncount.csv and metadata.csv for use with v10.
"""
import os, sys, csv, gzip
from scipy.io import mmread
import numpy as np

# Marker gene panels
B_MARKERS = ["MS4A1", "CD19", "CD79A", "CD79B", "BANK1", "HLA-DRA", "CD22"]

#: Antibody-secreting cells (plasmablasts / plasma cells) as their OWN panel.
#: They down-regulate essentially every B_MARKER above -- MS4A1, CD19, CD22 and
#: HLA-DRA all fall off during terminal differentiation -- so a classifier
#: scored on B_MARKERS alone calls them T/NK/Mono/Unknown by whichever
#: background marker happens to win. For a study whose central finding is EBV
#: enrichment in the ASC compartment, that puts the signal cells in the null.
#: CD79A is deliberately shared with B_MARKERS (it persists in plasma cells).
PLASMA_MARKERS = ["MZB1", "XBP1", "SDC1", "JCHAIN", "PRDM1", "DERL3",
                  "TNFRSF17", "CD38", "CD79A"]
T_MARKERS = ["CD3D", "CD3E", "CD3G", "TRAC", "TRBC1", "TRBC2", "CD8A", "CD4", "CD8B"]
NK_MARKERS = ["NKG7", "KLRD1", "KLRF1", "GNLY", "NCAM1"]
MONO_MARKERS = ["CD14", "LYZ", "S100A8", "S100A9", "FCGR3A"]

#: cell_type value(s) the marker classifier assigns to the B lineage. Plasma
#: cells ARE B lineage for every rate rebveal reports (`is_b_cell` is the
#: denominator), which is why "Plasma" belongs here and not in an "other"
#: bucket.
B_LINEAGE = {"B", "Plasma"}

def _resolve_matrix_file(filtered_dir, base):
    """Path to `base` in a matrix dir, gzipped or not.

    CellRanger writes `features.tsv.gz`; STARsolo writes `features.tsv`.
    rebveal's OWN aligner emits the STARsolo form, so hardcoding `.gz` meant
    `annotate-cells` could not read `rebveal align`'s output. `_capture_mode`
    and `_run` already accept both spellings.

    Raises:
        FileNotFoundError: naming both candidates, so the message says what was
            looked for rather than only the last thing tried.
    """
    cands = [os.path.join(filtered_dir, base + ".gz"),
             os.path.join(filtered_dir, base)]
    for c in cands:
        if os.path.exists(c):
            return c
    raise FileNotFoundError(
        f"no {base} in {filtered_dir} (tried {', '.join(os.path.basename(c) for c in cands)})")


def _open_text(path):
    """Open a matrix sidecar as text, gzipped or plain."""
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def annotate_sample(sample_name, filtered_dir, out_ncount, out_metadata, append=False):
    """Read CellRanger filtered matrix, classify cells, write to CSVs."""
    # Read features
    features_path = _resolve_matrix_file(filtered_dir, "features.tsv")
    with _open_text(features_path) as f:
        features = []
        for line in f:
            parts = line.strip().split("\t")
            features.append(parts[1] if len(parts) > 1 else parts[0])
    
    # Gene indices for markers
    gene_idx = {g: i for i, g in enumerate(features)}
    b_idx = [gene_idx[g] for g in B_MARKERS if g in gene_idx]
    plasma_idx = [gene_idx[g] for g in PLASMA_MARKERS if g in gene_idx]
    t_idx = [gene_idx[g] for g in T_MARKERS if g in gene_idx]
    nk_idx = [gene_idx[g] for g in NK_MARKERS if g in gene_idx]
    mono_idx = [gene_idx[g] for g in MONO_MARKERS if g in gene_idx]
    print(f"  Markers found: B={len(b_idx)} Plasma={len(plasma_idx)} "
          f"T={len(t_idx)} NK={len(nk_idx)} Mono={len(mono_idx)}", flush=True)
    
    # Read barcodes
    barcodes_path = _resolve_matrix_file(filtered_dir, "barcodes.tsv")
    with _open_text(barcodes_path) as f:
        barcodes = [l.strip() for l in f]
    
    # Read matrix (features x cells)
    matrix_path = _resolve_matrix_file(filtered_dir, "matrix.mtx")
    mat = mmread(matrix_path).tocsc()
    print(f"  Matrix: {mat.shape[0]} genes x {mat.shape[1]} cells", flush=True)
    
    # Write ncount + metadata
    mode = "a" if append else "w"
    with open(out_ncount, mode) as f_nc, open(out_metadata, mode) as f_md:
        if not append:
            f_nc.write("sample,barcode,nCount_RNA\n")
            f_md.write("cell,is_b_cell\n")
        
        for j in range(mat.shape[1]):
            bc = barcodes[j].replace("-1", "")
            col = mat.getcol(j)
            total = int(col.sum())
            
            # Compute marker scores (sum of marker gene counts)
            b_score = sum(int(col[i, 0]) for i in b_idx)
            plasma_score = sum(int(col[i, 0]) for i in plasma_idx)
            t_score = sum(int(col[i, 0]) for i in t_idx)
            nk_score = sum(int(col[i, 0]) for i in nk_idx)
            mono_score = sum(int(col[i, 0]) for i in mono_idx)

            # Classify. "Plasma" competes as its own type rather than being
            # folded into B_MARKERS: an ASC's MZB1/JCHAIN counts dwarf every
            # other panel, so merging the panels would let one plasma cell's
            # magnitude swamp the B-vs-T comparison for genuine B cells too.
            scores = {"B": b_score, "Plasma": plasma_score,
                      "T": t_score, "NK": nk_score, "Mono": mono_score}
            top = max(scores.items(), key=lambda x: x[1])
            if top[1] == 0:
                cell_type = "Unknown"
            else:
                cell_type = top[0]

            is_b = "TRUE" if cell_type in B_LINEAGE else "FALSE"
            f_nc.write(f"{sample_name},{bc},{total}\n")
            f_md.write(f"{sample_name}_{bc},{is_b}\n")
    
    print(f"  Wrote {mat.shape[1]} cells for {sample_name}", flush=True)
    return mat.shape[1]

def main():
    if len(sys.argv) < 4:
        print("Usage: annotate_cells_marker.py <cohort> <sample1,path1> [sample2,path2] ...")
        sys.exit(1)
    
    cohort = sys.argv[1]
    BASE = os.environ.get('EBV_BASE', './data/ebv')
    out_ncount = f"{BASE}/{cohort}_ncount.csv"
    out_metadata = f"{BASE}/{cohort}_metadata.csv"
    
    first = True
    total = 0
    for spec in sys.argv[2:]:
        sample_name, path = spec.split(",", 1)
        print(f"\n=== {sample_name} ===")
        if os.path.isdir(path):
            n = annotate_sample(sample_name, path, out_ncount, out_metadata, append=not first)
            first = False
            total += n
        else:
            print(f"  SKIP: {path} not a dir")
    
    print(f"\nTotal cells: {total}")
    print(f"Wrote: {out_ncount}")
    print(f"Wrote: {out_metadata}")

if __name__ == "__main__":
    main()
