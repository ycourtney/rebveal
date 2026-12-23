import gzip, csv, pathlib
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csc_matrix
from rebveal._annotate_cells import annotate_sample

def _write_cr(dir, genes, barcodes, dense):
    dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(dir/"features.tsv.gz","wt") as f:
        for g in genes: f.write(f"ENSG_{g}\t{g}\tGene Expression\n")
    with gzip.open(dir/"barcodes.tsv.gz","wt") as f:
        for b in barcodes: f.write(b+"\n")
    # Full filename required: scipy>=1.12's mmwrite no longer auto-appends
    # `.mtx` to a bare path -- pass "matrix.mtx" explicitly.
    mmwrite(str(dir/"matrix.mtx"), csc_matrix(np.array(dense)))
    # annotate_sample() reads matrix.mtx.gz specifically -- gzip it up.
    import os, gzip as gz, shutil
    with open(dir/"matrix.mtx","rb") as s, gz.open(dir/"matrix.mtx.gz","wb") as d: shutil.copyfileobj(s,d)
    os.remove(dir/"matrix.mtx")

def test_annotate_emits_cell_is_b_cell(tmp_path):
    cr = tmp_path/"filtered_feature_bc_matrix"
    # cell1 = B (MS4A1 high), cell2 = T (CD3D high)
    _write_cr(cr, ["MS4A1","CD79A","CD3D","CD3E"], ["AAAC-1","CCCG-1"],
              [[10,0],[8,0],[0,9],[0,7]])
    nc = tmp_path/"nc.csv"; md = tmp_path/"md.csv"
    annotate_sample("S1", str(cr), str(nc), str(md))
    rows = list(csv.DictReader(open(md)))
    assert set(rows[0].keys()) == {"cell","is_b_cell"}
    byc = {r["cell"]: r["is_b_cell"] for r in rows}
    assert byc["S1_AAAC"] == "TRUE"
    assert byc["S1_CCCG"] == "FALSE"
    ncr = list(csv.DictReader(open(nc)))
    assert set(ncr[0].keys()) == {"sample","barcode","nCount_RNA"}
