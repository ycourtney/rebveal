"""Tests for the `capture_mode` config key and hyb (TWIST) routing.

Covers three things:
  1. Regression: `capture_mode: standard` (or omitted) runs the legacy
     pipeline unchanged -- standard reference + `_call_internal` caller.
  2. Routing: `capture_mode: hyb` selects the NC_007605 reference and the
     two-tier caller, and the combined `positive_cells.csv` carries a
     `confidence` column with BOTH tiers represented.
  3. Config defaulting/validation of the new key.

STAR-dependent stages (`_extract`, `_align*`) are stubbed; the two tier
functions are driven with small synthetic inputs (the real, pure
`call_counts_over_null` plus a synthetic splice dict).
"""
import csv
import gzip

import pytest

import rebveal._run as R
from rebveal._run import load_run_config, run_pipeline


# --------------------------------------------------------------------------
# 1. Regression: standard path is byte-identical whether or not the key is set
# --------------------------------------------------------------------------
def _stub_standard_stages(monkeypatch):
    calls = []
    monkeypatch.setattr(R, "_extract", lambda *a, **k: calls.append("extract"))
    monkeypatch.setattr(R, "_align", lambda *a, **k: calls.append("align"))
    monkeypatch.setattr(R, "_align_hyb", lambda *a, **k: calls.append("align_hyb"))
    monkeypatch.setattr(R, "_build", lambda *a, **k: calls.append("build"))
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: calls.append("annotate"))
    monkeypatch.setattr(R, "_call", lambda *a, **k: calls.append("call"))
    monkeypatch.setattr(R, "_capture_call",
                        lambda *a, **k: calls.append("capture_call") or ({}, {}))
    return calls


def _write_fq_gz(path):
    """A real, non-empty gzipped FASTQ record (an EMPTY gzip is a valid
    ~20-byte file, which is why the skip-checks decompress instead of
    stat-ing)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as f:
        f.write("@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n")


def _write_solo_matrix(raw_dir):
    """A complete STARsolo raw matrix directory (all three files, non-empty)."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    (raw_dir / "barcodes.tsv").write_text("AAAA-1\n")
    (raw_dir / "features.tsv").write_text("E_G1\tG1\tGene Expression\n")
    (raw_dir / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 1\n")


def _write_empty_ebv_bam(path):
    """Write a VALID, header-only, coordinate-sorted BAM at `path`.

    The align skip-check only needs the file to exist and be non-empty, but
    the splice-scan stage downstream opens it with pysam for real -- so a
    placeholder byte string makes these tests fail with a SamtoolsError
    instead of exercising the skip logic. This models what a real `align`
    leaves behind for a sample with no EBV reads.
    """
    import pysam
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "NC_007605.1", "LN": 171823}]}
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass


def _prebuilt_standard_out(tmp_path):
    """A cfg + fully-populated out dir so every standard upstream stage skips
    and only the (stubbed) `_call` stage would run."""
    import pickle
    out = tmp_path / "out"; (out / "S1").mkdir(parents=True)
    # current `extract` CLI contract writes {name}_R1.fq.gz (barcode) +
    # {name}_cdna.fq.gz (cDNA), not the old {name}_unmapped_R1/_R2.fq.gz.
    # These must be REAL, non-empty gzips and a COMPLETE STARsolo matrix: the
    # skip-checks validate content, not path, because an existing directory
    # and a 20-byte empty gzip are exactly what a crashed stage leaves behind.
    # And "fully-populated" means the FILES the next stages read, not just the
    # `raw/` directory: the align skip-check ALSO requires `ebv_only.bam`,
    # because a run killed between Solo counting and the EBV-subset step
    # leaves a complete-looking matrix next to no BAM.
    _write_fq_gz(out / "S1" / "S1_R1.fq.gz")
    _write_fq_gz(out / "S1" / "S1_cdna.fq.gz")
    _write_solo_matrix(out / "S1" / "star" / "Solo.out" / "GeneFull_ExonOverIntron" / "raw")
    _write_empty_ebv_bam(out / "S1" / "star" / "ebv_only.bam")
    pickle.dump({"S1": {}}, open(out / "rebveal_cell_genes.pkl", "wb"), protocol=4)
    (out / "rebveal_ncount.csv").write_text("sample,barcode,nCount_RNA\nS1,AAAA,100\n")
    (out / "rebveal_metadata.csv").write_text("cell,is_b_cell\nS1_AAAA,TRUE\n")
    cfg = {"output_dir": str(out), "enriched": True, "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01}}
    return cfg


def test_capture_mode_absent_runs_standard(tmp_path, monkeypatch):
    calls = _stub_standard_stages(monkeypatch)
    cfg = _prebuilt_standard_out(tmp_path)  # NO capture_mode key at all
    run_pipeline(cfg, force=False)
    # Standard caller ran; hyb path never touched.
    assert calls == ["call"]


def test_capture_mode_standard_runs_standard(tmp_path, monkeypatch):
    calls = _stub_standard_stages(monkeypatch)
    cfg = _prebuilt_standard_out(tmp_path)
    cfg["capture_mode"] = "standard"  # explicit standard == absent
    run_pipeline(cfg, force=False)
    assert calls == ["call"]
    assert "capture_call" not in calls and "align_hyb" not in calls


def test_load_run_config_defaults_capture_mode_standard(tmp_path):
    cfg = tmp_path / "study.yaml"
    cfg.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\n'
                   'whitelist: "%s/wl.txt"\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path, tmp_path))
    c = load_run_config(str(cfg))
    assert c["capture_mode"] == "standard"


def test_load_run_config_rejects_bad_capture_mode(tmp_path):
    cfg = tmp_path / "study.yaml"
    cfg.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\n'
                   'whitelist: "%s/wl.txt"\ncapture_mode: bogus\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path, tmp_path))
    with pytest.raises(ValueError, match="capture_mode"):
        load_run_config(str(cfg))


# --------------------------------------------------------------------------
# 2. Routing: hyb selects NC_007605 reference + two-tier caller
# --------------------------------------------------------------------------
def _write_barcodes(filtered_dir, barcodes):
    filtered_dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(filtered_dir / "barcodes.tsv.gz", "wt") as f:
        for b in barcodes:
            f.write(b + "\n")


def test_capture_mode_hyb_routes_two_tier(tmp_path, monkeypatch):
    """hyb mode: NC_007605 reference selected, two-tier caller runs, combined
    output has a `confidence` column with both tiers represented."""
    from rebveal._capture_counts import call_counts_over_null

    # CellRanger cell whitelist for the sample.
    cr = tmp_path / "S1"
    _write_barcodes(cr / "filtered_feature_bc_matrix", ["CELL_A", "CELL_B", "CELL_C"])

    seen = {}

    # Real STAR is unavailable: stub extract + hyb align.
    monkeypatch.setattr(R, "_extract", lambda *a, **k: None)

    def fake_align_hyb(r1, r2, star_index, whitelist, out_dir, umi_len=12, **kwargs):
        import os
        os.makedirs(out_dir, exist_ok=True)
        # Mirrors the REAL `align` stage's final hyb-path output (see
        # cli.py's `align` command): STAR's own sorted `Aligned.sortedByCoord.out.bam`
        # is subset+sorted into `ebv_only.bam` and then deleted -- only
        # `ebv_only.bam` survives, which is what `_run_capture_pipeline`
        # now points `_capture_call` at.
        open(os.path.join(out_dir, "ebv_only.bam"), "wb").close()

    monkeypatch.setattr(R, "_align_hyb", fake_align_hyb)

    # Standard caller must never fire in hyb mode.
    monkeypatch.setattr(R, "_call",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("standard _call in hyb")))

    # Drive both tiers with small synthetic inputs. `call_counts_over_null`
    # runs for real on synthetic counts; `call_splice_certain` /
    # `count_unique_ebv_umis` are stubbed (they need a real BAM) but we record
    # the reference paths they were handed to prove NC_007605 selection.
    def fake_capture_call(sample, bam_path, cell_barcodes, fdr, ncount=None):
        # `ncount` is the per-cell host depth. The orchestrator must always pass
        # it as a keyword, even when it resolves to None: without it
        # `call_counts_over_null` falls back to a flat null and calls deep
        # ambient cells (see test_hyb_null_depth.py). This fixture writes only
        # barcodes.tsv and no matrix, so None here is the CORRECT value and the
        # graceful-degradation branch is what runs.
        seen["ncount_passed"] = True
        seen["ncount"] = ncount
        from rebveal import _capture_mode as CM
        seen["catalog"] = str(CM.HYB_CATALOG)
        seen["gtf"] = str(CM.HYB_GTF)
        seen["fasta"] = str(CM.HYB_FASTA)
        seen["bam_path"] = bam_path
        seen["cell_barcodes"] = set(cell_barcodes)
        # Splice tier: CELL_A is splice-certain (catalog junction hit).
        splice_cells = {f"{sample}_CELL_A": [
            {"name": "LMP2A_intron1", "gene": "LMP2A", "program": "latency",
             "strand": "+", "reads": 4}]}
        # Count tier: run the REAL pure caller. CELL_B is a clear count-only
        # positive over a near-zero empty-droplet null; CELL_A also counts but
        # splice wins its label.
        cell_umi = {f"{sample}_CELL_A": 30, f"{sample}_CELL_B": 25,
                    f"{sample}_CELL_C": 0}
        empty_umi = [0, 0, 0, 1, 0, 0, 0, 0]
        count_cells = call_counts_over_null(cell_umi, empty_umi, fdr=0.01)
        return splice_cells, count_cells

    monkeypatch.setattr(R, "_capture_call", fake_capture_call)

    out = tmp_path / "out"
    cfg = {"output_dir": str(out), "capture_mode": "hyb",
           "star_index": "idx", "whitelist": "wl",
           "samples": [{"name": "S1", "cellranger_dir": str(cr)}],
           "pipeline": {"fdr_t3": 0.01}}

    run_pipeline(cfg, force=False)

    # --- Reference selection: NC_007605 files were the ones handed to the tiers.
    # The wiring the flat-null defect was: _capture_call never forwarded depth.
    assert seen["ncount_passed"], "_capture_call was called without ncount="

    assert seen["catalog"].endswith("ebv_nc007605_splice_catalog.yaml")
    assert seen["gtf"].endswith("ebv_nc007605.gtf")
    assert seen["fasta"].endswith("NC_007605.fna")
    assert seen["cell_barcodes"] == {"CELL_A", "CELL_B", "CELL_C"}
    # `_capture_call` must be handed the small, pre-filtered `ebv_only.bam`
    # (see cli.py's `align`) -- NOT the old `Aligned.sortedByCoord.out.bam`,
    # which `align` no longer even produces (deep-library scalability fix:
    # the full BAM is never coordinate-sorted).
    assert seen["bam_path"].endswith("ebv_only.bam")

    # --- Combined output: confidence column with BOTH tiers present.
    pc = out / "positive_cells.csv"
    assert pc.exists()
    with open(pc) as f:
        rows = list(csv.DictReader(f))
    assert "confidence" in rows[0]
    assert "matched_junctions" in rows[0]
    by_cell = {r["cell"]: r for r in rows}
    assert by_cell["S1_CELL_A"]["confidence"] == "splice_certain"
    assert "LMP2A_intron1" in by_cell["S1_CELL_A"]["matched_junctions"]
    assert by_cell["S1_CELL_B"]["confidence"] == "count_only"
    confidences = {r["confidence"] for r in rows}
    assert confidences == {"splice_certain", "count_only"}

    # --- summary.json records the hyb reference.
    import json
    summary = json.load(open(out / "summary.json"))
    assert summary["reference"] == "NC_007605"
    assert summary["n_splice_certain"] >= 1 and summary["n_count_only"] >= 1


def test_combine_tiers_splice_wins_and_attaches_stats():
    """Unit: a cell in both tiers is labeled splice_certain but keeps its
    count stats; a count-only cell has empty matched_junctions."""
    from rebveal._capture_mode import combine_tiers
    splice = {"S1_A": [{"name": "EBER_j", "reads": 3}]}
    counts = {"S1_A": {"umi": 12, "expected_null": 0.5, "pval": 1e-6, "fdr": 1e-5},
              "S1_B": {"umi": 8, "expected_null": 0.5, "pval": 1e-4, "fdr": 1e-3}}
    rows = combine_tiers(splice, counts)
    by = {r["cell"]: r for r in rows}
    assert by["S1_A"]["confidence"] == "splice_certain"
    assert by["S1_A"]["umi"] == 12  # count stats still attached
    assert "EBER_j" in by["S1_A"]["matched_junctions"]
    assert by["S1_B"]["confidence"] == "count_only"
    assert by["S1_B"]["matched_junctions"] == ""
    # splice_certain sorts first
    assert rows[0]["confidence"] == "splice_certain"


def test_align_hyb_applies_star_overrides():
    """The hyb align preset replaces the standard splice params in place."""
    from rebveal.cli import _apply_star_overrides
    from rebveal._capture_mode import HYB_STAR_OVERRIDES
    base = ["STAR", "--outFilterScoreMinOverLread", "0.1", "--runThreadN", "8"]
    out = _apply_star_overrides(base, HYB_STAR_OVERRIDES)
    i = out.index("--outFilterScoreMinOverLread")
    assert out[i + 1] == "0.3"  # replaced, not duplicated
    assert out.count("--outFilterScoreMinOverLread") == 1
    assert "--alignIntronMax" in out  # appended flag not in base
