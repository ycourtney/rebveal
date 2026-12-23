import gzip, pickle, pathlib
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csc_matrix
from rebveal._build_counts import read_solo_matrix, build_counts
from rebveal._pickle_compat import load_pickle

def _write_solo(dir, genes, barcodes, dense):
    dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(dir/"features.tsv.gz","wt") as f:
        for g in genes: f.write(f"ENSG_{g}\t{g}\tGene Expression\n")
    with gzip.open(dir/"barcodes.tsv.gz","wt") as f:
        for b in barcodes: f.write(b+"\n")
    mmwrite(str(dir/"matrix.mtx"), csc_matrix(np.array(dense)))
    # STARsolo ships matrix.mtx (not gz); mmwrite adds .mtx
    import os
    if (dir/"matrix.mtx.mtx").exists(): os.rename(dir/"matrix.mtx.mtx", dir/"matrix.mtx")

def test_build_counts_emits_format2_readable_by_compat(tmp_path):
    solo = tmp_path/"S1"/"Solo.out"/"GeneFull_ExonOverIntron"/"raw"
    # genes x cells: LMP1 has 3 UMIs in cell AAAC, EBER1 has 2 in CCCG
    _write_solo(solo, ["LMP1","EBER1"], ["AAAC-1","CCCG-1"], [[3,0],[0,2]])
    out = tmp_path/"counts.pkl"
    d = build_counts([("S1", str(solo))], str(out))
    # format-2 structure
    assert set(d) == {"S1"}
    bc = d["S1"][0.1]
    assert bc["AAAC"]["LMP1"] == {"u0":1,"u1":1,"u2":1}
    assert bc["CCCG"]["EBER1"] == {"u0":1,"u1":1}
    # _pickle_compat collapses to counts without error (the format-2 requirement)
    compat = load_pickle(out)
    assert compat["S1"][0.1]["AAAC"]["LMP1"] == 3
    assert compat["S1"][0.1]["CCCG"]["EBER1"] == 2

def test_build_counts_strips_suffix_and_drops_zeros(tmp_path):
    solo = tmp_path/"S2"/"raw"
    _write_solo(solo, ["LMP1"], ["GGGG-1"], [[0]])
    d = build_counts([("S2", str(solo))], str(tmp_path/"c2.pkl"))
    assert d["S2"][0.1].get("GGGG", {}) == {}   # zero-count cell has no genes


from click.testing import CliRunner
from rebveal import cli

def test_cli_build_counts_help_lists_flags():
    r = CliRunner().invoke(cli.main, ["build-counts", "--help"])
    assert r.exit_code == 0
    for flag in ("--solo-dir", "--sample-id", "--out", "--manifest"):
        assert flag in r.output

def test_cli_build_counts_runs(tmp_path, monkeypatch):
    solo = tmp_path/"S1"/"raw"
    _write_solo(solo, ["LMP1"], ["AAAC-1"], [[3]])
    out = tmp_path/"c.pkl"
    r = CliRunner().invoke(cli.main, ["build-counts","--solo-dir",str(solo),"--sample-id","S1","--out",str(out)])
    assert r.exit_code == 0, r.output
    assert out.exists()

def test_cli_build_counts_manifest_tsv(tmp_path):
    solo = tmp_path/"S1"/"raw"
    _write_solo(solo, ["LMP1"], ["AAAC-1"], [[3]])
    manifest = tmp_path/"manifest.tsv"
    manifest.write_text(f"sample_id\tsolo_dir\nS1\t{solo}\n")
    out = tmp_path/"c.pkl"
    r = CliRunner().invoke(cli.main, ["build-counts","--manifest",str(manifest),"--out",str(out)])
    assert r.exit_code == 0, r.output
    assert out.exists()
    compat = load_pickle(out)
    assert "S1" in compat

def test_cli_build_counts_manifest_missing_column(tmp_path):
    manifest = tmp_path/"manifest.tsv"
    manifest.write_text("sample_id\tpath\nS1\tsomewhere\n")
    out = tmp_path/"c.pkl"
    r = CliRunner().invoke(cli.main, ["build-counts","--manifest",str(manifest),"--out",str(out)])
    assert r.exit_code != 0
    assert "solo_dir" in r.output
