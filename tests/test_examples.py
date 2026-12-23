import gzip, subprocess, sys, pathlib
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csc_matrix
from rebveal._build_counts import build_counts

def _solo(dir, genes, barcodes, dense):
    dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(dir/"features.tsv.gz","wt") as f:
        for g in genes: f.write(f"E_{g}\t{g}\tGene Expression\n")
    with gzip.open(dir/"barcodes.tsv.gz","wt") as f:
        for b in barcodes: f.write(b+"\n")
    # Full filename required: scipy>=1.12's mmwrite no longer auto-appends
    # `.mtx` to a bare path, so this must not be `str(dir/"matrix")`.
    mmwrite(str(dir/"matrix.mtx"), csc_matrix(np.array(dense)))

def test_mini_build_to_call(tmp_path):
    D = tmp_path/"out"; D.mkdir()
    solo = tmp_path/"raw"
    # one strong latency-III B cell + background
    genes = ["EBER1","EBER2","LMP1","LMP2A"]
    bcs = ["AAAC-1"] + [f"BC{i:03d}-1" for i in range(200)]
    dense = np.zeros((4, len(bcs)), int); dense[:,0] = [9,9,9,9]  # AAAC latency-III
    _solo(solo, genes, bcs, dense.tolist())
    build_counts([("S1", str(solo))], str(D/"rebveal_cell_genes.pkl"))
    with open(D/"rebveal_ncount.csv","w") as f:
        f.write("sample,barcode,nCount_RNA\n"+ "".join(f"S1,{b[:-2]},5000\n" for b in bcs))
    with open(D/"rebveal_metadata.csv","w") as f:
        f.write("cell,is_b_cell\n"+ "".join(f"S1_{b[:-2]},TRUE\n" for b in bcs))
    cfg = D/"config.yaml"
    cfg.write_text(f'samples:\n  - name: "S1"\noutput_dir: "{D}"\n'
                   'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, min_latency_umi: 2, restrict_to_bcells: true, paired: false}\n'
                   'latency_genes: [EBER1, EBER2, LMP1, LMP2A]\nlytic_genes: [BZLF1]\n')
    import rebveal
    call_py = pathlib.Path(rebveal.__file__).parent/"_call_internal.py"
    r = subprocess.run([sys.executable,str(call_py),"--config",str(cfg)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert (D/"summary.json").exists()
