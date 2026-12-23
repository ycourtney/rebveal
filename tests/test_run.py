import pytest
import subprocess, sys, pathlib, pickle, csv


def test_call_internal_config_fallback_matches_run_default_latency_genes():
    """FIX (latency-gene default mismatch): `_call_internal.py`'s config-mode
    fallback `latency_genes` list (used whenever a `rebveal call --config`
    YAML doesn't set `latency_genes` explicitly) must stay in sync with
    `_run.py`'s `_DEF_LATENCY` (what `rebveal run` itself defaults to).
    Previously the two were independently hand-maintained copies that had
    drifted: `_call_internal.py`'s copy omitted EBNA1, so a bare
    `rebveal call --config` silently dropped EBNA1 and never engaged the
    Task-3.1 EBNA1-alone logic.
    """
    import rebveal._call_internal as call_internal
    import rebveal._run as R

    assert "EBNA1" in R._DEF_LATENCY
    assert "EBNA1" in call_internal._DEFAULT_CONFIG_LATENCY_GENES
    assert call_internal._DEFAULT_CONFIG_LATENCY_GENES == R._DEF_LATENCY


def test_call_config_contract_paths(tmp_path):
    # Build minimal inputs and confirm the caller reads the documented file names.
    D = tmp_path/"out"; D.mkdir()
    # format-2 pickle with one clear B cell latency signal
    pkl = {"S1": {0.1: {"AAAC": {"EBER1": {"u%d"%i:1 for i in range(8)},
                                  "LMP1": {"u%d"%i:1 for i in range(8)}}}}}
    pickle.dump(pkl, open(D/"rebveal_cell_genes.pkl","wb"), protocol=4)
    with open(D/"rebveal_ncount.csv","w") as f:
        f.write("sample,barcode,nCount_RNA\nS1,AAAC,5000\n")
    with open(D/"rebveal_metadata.csv","w") as f:
        f.write("cell,is_b_cell\nS1_AAAC,TRUE\n")
    cfg = D/"config.yaml"
    cfg.write_text(f'samples:\n  - name: "S1"\noutput_dir: "{D}"\n'
                   'pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, min_latency_umi: 2, restrict_to_bcells: true, paired: false}\n'
                   'latency_genes: [EBER1, LMP1]\nlytic_genes: [BZLF1]\n')
    import rebveal, os
    call_py = pathlib.Path(rebveal.__file__).parent/"_call_internal.py"
    r = subprocess.run([sys.executable, str(call_py), "--config", str(cfg)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert (D/"summary.json").exists()


from rebveal._run import load_run_config, run_pipeline
def test_load_run_config_defaults(tmp_path):
    cfg = tmp_path/"study.yaml"
    cfg.write_text('gex_absent_ack: true\nlibrary_prep: v1\noutput_dir: "%s/out"\n'
                   'star_index: "%s/idx"\nwhitelist: "%s/wl.txt"\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path, tmp_path))
    c = load_run_config(str(cfg))
    assert c["enriched"] is True
    assert c["samples"][0]["name"] == "S1"
    assert c["pipeline"]["fdr_t3"] == 0.01  # defaulted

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


def test_run_skips_completed_stage(tmp_path, monkeypatch):
    # if a sample's outputs already exist for every stage, only the
    # always-run call stage should execute.
    import rebveal._run as R
    calls = []
    monkeypatch.setattr(R, "_extract", lambda *a, **k: calls.append("extract"))
    monkeypatch.setattr(R, "_align", lambda *a, **k: calls.append("align"))
    monkeypatch.setattr(R, "_build", lambda *a, **k: calls.append("build"))
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: calls.append("annotate"))
    monkeypatch.setattr(R, "_call", lambda *a, **k: calls.append("call"))
    # craft a cfg whose per-sample outputs all already exist -> only call runs
    out = tmp_path/"out"; (out/"S1").mkdir(parents=True)
    # extract/align skip-check reads the SAMPLE-PREFIXED filenames the real
    # `rebveal extract SAMPLE --r1 --r2 --out-dir` CLI writes -- barcode read
    # `{name}_R1.fq.gz` + cDNA read `{name}_cdna.fq.gz` -- not the old
    # `_unmapped_R1/_R2.fq.gz` names a stale (pre-Task-1.2) fixture would
    # pre-create.
    # These must be REAL, non-empty gzips and a COMPLETE STARsolo matrix. The
    # skip-checks validate CONTENT, not path: an existing directory and a
    # 20-byte empty gzip are exactly what a stage that crashed after creating
    # its outputs leaves behind, and skipping on those is how a dead STAR run
    # turns into a permanent, silent zero.
    #
    # `ebv_only.bam` is required too, for a SECOND failure of the same class:
    # a run killed between Solo counting and the EBV-subset step (disk quota,
    # wall clock) leaves a complete-looking `raw/` next to no BAM. Align was
    # then skipped on the rerun, splice-scan wrote 0 rows off the missing BAM
    # and build-pickle died on a truncated one. Either fixture alone fails the
    # other half of the merged skip-check.
    import gzip as _gzip
    for fq in ("S1_R1.fq.gz", "S1_cdna.fq.gz"):
        with _gzip.open(out/"S1"/fq, "wt") as f:
            f.write("@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n")
    raw = out/"S1"/"star"/"Solo.out"/"GeneFull_ExonOverIntron"/"raw"
    raw.mkdir(parents=True)
    (raw/"barcodes.tsv").write_text("AAAA-1\n")
    (raw/"features.tsv").write_text("E_G1\tG1\tGene Expression\n")
    (raw/"matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 1\n")
    _write_empty_ebv_bam(out/"S1"/"star"/"ebv_only.bam")
    # build/annotate skip-checks require the merged outputs to actually
    # COVER every sample name in cfg["samples"], not just exist.
    pickle.dump({"S1": {}}, open(out/"rebveal_cell_genes.pkl", "wb"), protocol=4)
    (out/"rebveal_ncount.csv").write_text("sample,barcode,nCount_RNA\nS1,AAAA,100\n")
    (out/"rebveal_metadata.csv").write_text("cell,is_b_cell\nS1_AAAA,TRUE\n")
    cfg = {"output_dir": str(out), "enriched": True, "star_index":"x",
           "samples":[{"name":"S1","cellranger_dir":str(tmp_path/"S1")}],
           "pipeline":{"fdr_t3":0.01}}
    run_pipeline(cfg, force=False)
    assert calls == ["call"]  # every upstream stage skipped when outputs already cover S1


def test_run_metadata_override_still_produces_ncount(tmp_path, monkeypatch):
    # Fix 2: even when cfg["metadata"] is set, the caller opens
    # rebveal_ncount.csv unconditionally, so annotate must still run to
    # produce it -- the user's metadata.csv should win afterward.
    import rebveal._run as R

    def fake_annotate(sample_id, filtered_dir, nc, md, append):
        mode = "a" if append else "w"
        with open(nc, mode) as f:
            if not append:
                f.write("sample,barcode,nCount_RNA\n")
            f.write(f"{sample_id},AAAA,1234\n")
        with open(md, mode) as f:
            if not append:
                f.write("cell,is_b_cell\n")
            f.write(f"{sample_id}_AAAA,TRUE\n")

    monkeypatch.setattr(R, "_extract", lambda *a, **k: None)
    monkeypatch.setattr(R, "_align", lambda *a, **k: None)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", fake_annotate)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    out = tmp_path/"out"
    user_md = tmp_path/"my_metadata.csv"
    user_md.write_text("cell,is_b_cell,custom_label\nS1_AAAA,TRUE,mine\n")
    cfg = {"output_dir": str(out), "enriched": True, "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path/"S1")}],
           "pipeline": {"fdr_t3": 0.01}, "metadata": str(user_md)}

    run_pipeline(cfg, force=False)

    nc_path = out/"rebveal_ncount.csv"
    md_path = out/"rebveal_metadata.csv"
    assert nc_path.exists() and nc_path.stat().st_size > 0
    assert md_path.read_text() == user_md.read_text()  # user labels win


def test_build_routes_by_enriched(tmp_path, monkeypatch):
    # Fix 3: enriched=True must route through build_counts (matrix-based);
    # enriched=False must route through build_cohort_pickle (BAM-based).
    import rebveal._run as R
    calls = []
    monkeypatch.setattr("rebveal._build_counts.build_counts",
                        lambda samples, out: calls.append(("counts", samples, out)))
    monkeypatch.setattr("rebveal._build_pickle.build_cohort_pickle",
                        lambda samples, intervals, out_path, **kw: calls.append(("pickle", samples, out_path)))

    samples = [("S1", str(tmp_path/"solo_or_bam"))]
    out = str(tmp_path/"out.pkl")

    R._build(samples, out, True)
    assert calls[-1][0] == "counts"

    R._build(samples, out, False)
    assert calls[-1][0] == "pickle"


def test_run_pipeline_standard_build_uses_ebv_only_bam(tmp_path, monkeypatch):
    """Standard (non-enriched) path, deep-library scalability fix: the
    Stage-3 build call must be fed each sample's `ebv_only.bam` -- NOT the
    old `Aligned.sortedByCoord.out.bam`. `align` (cli.py) no longer
    coordinate-sorts the full host+EBV BAM (that's the actual fix for deep
    libraries: STAR writes `Aligned.sortedByCoord.out.bam`, then only the
    tiny EBV-subset gets sorted into `ebv_only.bam`); `_build_pickle.
    count_bam`'s own contig guard only ever counts EBV-contig reads anyway,
    so pointing the build stage at the small, pre-filtered BAM is
    behavior-preserving for EBV counts and vastly cheaper."""
    import rebveal._run as R

    build_calls = []

    def fake_align(r1, r2, star_index, whitelist, out_dir, umi_len=12, **kwargs):
        import os
        solo = os.path.join(out_dir, "Solo.out", "GeneFull_ExonOverIntron", "raw")
        os.makedirs(solo, exist_ok=True)
        # Mirrors the REAL `align` stage: only `ebv_only.bam` survives (the
        # big `Aligned.sortedByCoord.out.bam` is deleted -- see cli.py).
        open(os.path.join(out_dir, "ebv_only.bam"), "wb").close()

    monkeypatch.setattr(R, "_extract", lambda *a, **k: None)
    monkeypatch.setattr(R, "_align", fake_align)
    monkeypatch.setattr(R, "_splice_scan", lambda *a, **k: None)
    monkeypatch.setattr(
        R, "_build",
        # `**kwargs` is load-bearing: `_build` gained `gtf=` and `ebv_contigs=`
        # (the star_RESCUE contig-allowlist fix), both passed by keyword. A
        # rigid three-arg stub raises TypeError against correct code, and this
        # line sits outside every merge conflict so git surfaces nothing.
        lambda samples, out, enriched, **kwargs: build_calls.append((samples, out, enriched)),
    )
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    cr_dir = tmp_path / "cellranger" / "S1"
    cr_dir.mkdir(parents=True)

    cfg = {
        "output_dir": str(tmp_path / "out"),
        "star_index": "idx",
        "whitelist": "wl",
        "samples": [{"name": "S1", "cellranger_dir": str(cr_dir)}],
        "pipeline": {"fdr_t3": 0.01},
    }

    R.run_pipeline(cfg, force=False)

    assert len(build_calls) == 1
    samples, out, enriched = build_calls[0]
    assert enriched is False
    assert len(samples) == 1
    name, bam_path = samples[0]
    assert name == "S1"
    assert bam_path.endswith("ebv_only.bam")
    assert "Aligned.sortedByCoord.out.bam" not in bam_path


def test_build_index_help():
    from click.testing import CliRunner
    from rebveal import cli
    r = CliRunner().invoke(cli.main, ["build-index", "--help"])
    assert r.exit_code == 0
    assert "--fasta" in r.output and "--out" in r.output


def _write_solo(d, genes, barcodes, dense):
    import gzip
    import numpy as np
    from scipy.io import mmwrite
    from scipy.sparse import csc_matrix
    d.mkdir(parents=True, exist_ok=True)
    with gzip.open(d / "features.tsv.gz", "wt") as f:
        for g in genes:
            f.write(f"E_{g}\t{g}\tGene Expression\n")
    with gzip.open(d / "barcodes.tsv.gz", "wt") as f:
        for b in barcodes:
            f.write(b + "\n")
    # Pass the full filename: scipy>=1.12's mmwrite no longer auto-appends
    # `.mtx` when given a path without one, so `str(d / "matrix")` would
    # silently write a file literally named `matrix` (no `matrix.mtx[.gz]`
    # ever exists for `_find()`/`read_solo_matrix()` to pick up).
    mmwrite(str(d / "matrix.mtx"), csc_matrix(np.array(dense)))


def _write_filtered(d, genes, barcodes, dense):
    import gzip
    import io
    import numpy as np
    from scipy.io import mmwrite
    from scipy.sparse import csc_matrix
    d.mkdir(parents=True, exist_ok=True)
    with gzip.open(d / "features.tsv.gz", "wt") as f:
        for g in genes:
            f.write(f"E_{g}\t{g}\tGene Expression\n")
    with gzip.open(d / "barcodes.tsv.gz", "wt") as f:
        for b in barcodes:
            f.write(b + "\n")
    buf = io.BytesIO()
    mmwrite(buf, csc_matrix(np.array(dense)))
    with gzip.open(d / "matrix.mtx.gz", "wb") as f:
        f.write(buf.getvalue())


def test_run_pipeline_relative_output_dir_end_to_end(tmp_path, monkeypatch):
    """FIX 1: a RELATIVE `output_dir` must not double.

    `_call_internal.py` re-resolves a relative `output_dir` (read back out of
    the `call_config.yaml` `run_pipeline` writes) against the config file's
    OWN directory -- which already lives inside `output_dir`. If
    `run_pipeline` doesn't absolutize `output_dir` up front, that produces
    `results/x/results/x` and the real `_call` stage 404s. This test lets
    `_build`/`_annotate`/`_call` run for real (only `_extract`/`_align` are
    stubbed, since those shell out to samtools/STAR) on a tiny synthetic
    STARsolo matrix + CellRanger filtered matrix, with a RELATIVE
    `output_dir`, and asserts the real pipeline produces `summary.json` at
    the resolved absolute path -- not a doubled one.
    """
    import rebveal._run as R

    cr_dir = tmp_path / "cellranger" / "S1"
    _write_filtered(cr_dir / "filtered_feature_bc_matrix", ["MS4A1"], ["AAAC-1"], [[5000]])

    def fake_align(r1, r2, star_index, whitelist, out_dir, umi_len=12, **kwargs):
        solo = pathlib.Path(out_dir) / "Solo.out" / "GeneFull_ExonOverIntron" / "raw"
        # one clear latency-signal B cell, same barcode as the filtered matrix
        _write_solo(solo, ["EBER1", "LMP1"], ["AAAC-1"], [[9], [9]])

    monkeypatch.setattr(R, "_extract", lambda *a, **k: None)
    monkeypatch.setattr(R, "_align", fake_align)
    monkeypatch.chdir(tmp_path)

    cfg = {
        "output_dir": "results/x",  # RELATIVE -- the crux of the bug
        "enriched": True,
        "star_index": "unused",
        "whitelist": "unused",
        "samples": [{"name": "S1", "cellranger_dir": str(cr_dir)}],
        "pipeline": {"fdr_t3": 0.01, "fdr_t4": 0.01, "min_latency_umi": 2,
                     "restrict_to_bcells": True, "paired": False},
        "latency_genes": ["EBER1", "LMP1"],
        "lytic_genes": ["BZLF1"],
    }

    R.run_pipeline(cfg, force=False)

    resolved_out = tmp_path / "results" / "x"
    assert (resolved_out / "summary.json").exists()
    assert not (resolved_out / "results").exists()  # no doubled path


def test_load_run_config_defaults_umi_len_to_12(tmp_path):
    """Top-level `umi_len` (10x chemistry: 10 for 5' v2, 12 for 5' v3)
    defaults to 12 -- unspecified configs must keep the current v3
    behavior unchanged."""
    cfg = tmp_path / "study.yaml"
    cfg.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\nwhitelist: "%s/wl.txt"\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path, tmp_path))
    c = load_run_config(str(cfg))
    assert c["umi_len"] == 12


def test_load_run_config_honors_explicit_umi_len(tmp_path):
    """A study.yaml requesting 10x 5' v2 chemistry (umi_len: 10) must not be
    silently overwritten back to the v3 default."""
    cfg = tmp_path / "study.yaml"
    cfg.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\nwhitelist: "%s/wl.txt"\n'
                   'umi_len: 10\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path, tmp_path))
    c = load_run_config(str(cfg))
    assert c["umi_len"] == 10


def test_run_pipeline_threads_umi_len_into_extract_and_align(tmp_path, monkeypatch):
    """`run_pipeline` must thread `cfg["umi_len"]` (10x 5' v2 chemistry: 10)
    into BOTH the extract stage (drives the offset math in
    `rebveal._extract.extract_reads`) and the align stage (must set
    STARsolo's `--soloUMIlen` to the SAME value) -- if the two disagree, a
    v2 barcode FASTQ (26bp) gets read with a v3-shaped 28bp window and every
    v2 UMI silently zeros out.

    Monkeypatches `subprocess.run` one level below the CLI (same technique
    as `test_run_pipeline_extract_align_use_current_cli_contract`) so the
    REAL `_extract`/`_align` wrapper functions in `_run.py` build their
    argv for real.
    """
    import rebveal._run as R

    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    cr_dir = tmp_path / "cellranger" / "S1"
    cr_dir.mkdir(parents=True)
    raw_r1 = tmp_path / "S1_raw_R1.fastq.gz"; raw_r1.write_text("x")
    raw_r2 = tmp_path / "S1_raw_R2.fastq.gz"; raw_r2.write_text("x")

    cfg = {
        "output_dir": str(tmp_path / "out"),
        "enriched": True,
        "star_index": "idx",
        "whitelist": "wl",
        "umi_len": 10,  # 10x 5' v2 chemistry
        "samples": [{"name": "S1", "cellranger_dir": str(cr_dir),
                     "r1": str(raw_r1), "r2": str(raw_r2)}],
        "pipeline": {"fdr_t3": 0.01},
    }

    R.run_pipeline(cfg, force=False)

    assert len(calls) == 2
    extract_cmd, align_cmd = calls[0], calls[1]

    assert "--umi-len" in extract_cmd
    assert extract_cmd[extract_cmd.index("--umi-len") + 1] == "10"

    assert "--umi-len" in align_cmd
    assert align_cmd[align_cmd.index("--umi-len") + 1] == "10"


def test_run_pipeline_umi_len_default_unchanged(tmp_path, monkeypatch):
    """A cfg with no `umi_len` key (as every pre-existing config would be)
    must still thread the v3 default (12) into extract/align explicitly,
    not silently fall back to align's own auto-detect path."""
    import rebveal._run as R

    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    cr_dir = tmp_path / "cellranger" / "S1"
    cr_dir.mkdir(parents=True)
    raw_r1 = tmp_path / "S1_raw_R1.fastq.gz"; raw_r1.write_text("x")
    raw_r2 = tmp_path / "S1_raw_R2.fastq.gz"; raw_r2.write_text("x")

    cfg = {
        "output_dir": str(tmp_path / "out"),
        "enriched": True,
        "star_index": "idx",
        "whitelist": "wl",
        "samples": [{"name": "S1", "cellranger_dir": str(cr_dir),
                     "r1": str(raw_r1), "r2": str(raw_r2)}],
        "pipeline": {"fdr_t3": 0.01},
    }

    R.run_pipeline(cfg, force=False)

    extract_cmd, align_cmd = calls[0], calls[1]
    assert extract_cmd[extract_cmd.index("--umi-len") + 1] == "12"
    assert align_cmd[align_cmd.index("--umi-len") + 1] == "12"


def test_load_run_config_defaults_limit_bam_sort_ram_and_bins(tmp_path):
    """Unspecified `limit_bam_sort_ram`/`bam_sorting_bins` must default to
    the historical 24 GB STAR value and the new 100-bin default (matching
    `align`'s own CLI defaults in cli.py), so an unset study.yaml keeps
    current behavior exactly."""
    cfg = tmp_path / "study.yaml"
    cfg.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\nwhitelist: "%s/wl.txt"\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path, tmp_path))
    c = load_run_config(str(cfg))
    assert c["limit_bam_sort_ram"] == 24000000000
    assert c["bam_sorting_bins"] == 100


def test_load_run_config_honors_explicit_limit_bam_sort_ram(tmp_path):
    """A study.yaml requesting more BAM-sort RAM for a deep library must not
    be silently overwritten back to the 24 GB default -- this is the actual
    fix for STAR fatal error 102 on deep libraries."""
    cfg = tmp_path / "study.yaml"
    cfg.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\nwhitelist: "%s/wl.txt"\n'
                   'limit_bam_sort_ram: 60000000000\nbam_sorting_bins: 200\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path, tmp_path))
    c = load_run_config(str(cfg))
    assert c["limit_bam_sort_ram"] == 60000000000
    assert c["bam_sorting_bins"] == 200


def test_run_pipeline_threads_limit_bam_sort_ram_into_align_standard(tmp_path, monkeypatch):
    """`run_pipeline`'s STANDARD path must thread `cfg["limit_bam_sort_ram"]`/
    `cfg["bam_sorting_bins"]` into the composed `align` CLI invocation --
    the fix for STAR's fatal error 102 on deep libraries (a hardcoded 24 GB
    `--limitBAMsortRAM` doesn't scale: a real 682M-read-pair / 1.37B-record
    run needed ~25.77 GB and STAR died at the final BAM-sort step, after
    extract + mapping + Solo counting all succeeded).

    Monkeypatches `subprocess.run` one level below the CLI (same technique
    as `test_run_pipeline_threads_umi_len_into_extract_and_align`) so the
    REAL `_align` wrapper function in `_run.py` builds its argv for real.
    """
    import rebveal._run as R

    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    cr_dir = tmp_path / "cellranger" / "S1"
    cr_dir.mkdir(parents=True)
    raw_r1 = tmp_path / "S1_raw_R1.fastq.gz"; raw_r1.write_text("x")
    raw_r2 = tmp_path / "S1_raw_R2.fastq.gz"; raw_r2.write_text("x")

    cfg = {
        "output_dir": str(tmp_path / "out"),
        "enriched": True,
        "star_index": "idx",
        "whitelist": "wl",
        "limit_bam_sort_ram": 60000000000,
        "bam_sorting_bins": 200,
        "samples": [{"name": "S1", "cellranger_dir": str(cr_dir),
                     "r1": str(raw_r1), "r2": str(raw_r2)}],
        "pipeline": {"fdr_t3": 0.01},
    }

    R.run_pipeline(cfg, force=False)

    align_cmd = calls[1]
    assert align_cmd[align_cmd.index("--limit-bam-sort-ram") + 1] == "60000000000"
    assert align_cmd[align_cmd.index("--bam-sorting-bins") + 1] == "200"


def test_run_pipeline_limit_bam_sort_ram_default_unchanged(tmp_path, monkeypatch):
    """A cfg with no `limit_bam_sort_ram`/`bam_sorting_bins` keys (as every
    pre-existing config would be) must still thread the historical 24 GB /
    100-bin defaults into `align` explicitly -- not silently fall back to
    align's own CLI defaults (same rationale as the umi_len default test)."""
    import rebveal._run as R

    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    cr_dir = tmp_path / "cellranger" / "S1"
    cr_dir.mkdir(parents=True)
    raw_r1 = tmp_path / "S1_raw_R1.fastq.gz"; raw_r1.write_text("x")
    raw_r2 = tmp_path / "S1_raw_R2.fastq.gz"; raw_r2.write_text("x")

    cfg = {
        "output_dir": str(tmp_path / "out"),
        "enriched": True,
        "star_index": "idx",
        "whitelist": "wl",
        "samples": [{"name": "S1", "cellranger_dir": str(cr_dir),
                     "r1": str(raw_r1), "r2": str(raw_r2)}],
        "pipeline": {"fdr_t3": 0.01},
    }

    R.run_pipeline(cfg, force=False)

    align_cmd = calls[1]
    assert align_cmd[align_cmd.index("--limit-bam-sort-ram") + 1] == "24000000000"
    assert align_cmd[align_cmd.index("--bam-sorting-bins") + 1] == "100"


def test_run_pipeline_threads_limit_bam_sort_ram_into_align_hyb(tmp_path, monkeypatch):
    """The HYB (TWIST capture) path must thread `cfg["limit_bam_sort_ram"]`/
    `cfg["bam_sorting_bins"]` into its `align --capture-mode hyb` CLI
    invocation too -- both align paths (`_align` and `_align_hyb`) shell out
    to the same `align` command, so both must forward these knobs or the
    hyb path stays stuck on the hardcoded 24 GB default forever.

    Monkeypatches `subprocess.run` one level below the CLI so the REAL
    `_extract`/`_align_hyb` wrapper functions build their argv for real;
    `_capture_call` (the two-tier caller, needs a real BAM) is stubbed.
    """
    import gzip
    import rebveal._run as R

    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    monkeypatch.setattr(R, "_capture_call", lambda *a, **k: ({}, {}))

    cr_dir = tmp_path / "cellranger" / "S1"
    filtered = cr_dir / "filtered_feature_bc_matrix"
    filtered.mkdir(parents=True)
    with gzip.open(filtered / "barcodes.tsv.gz", "wt") as f:
        f.write("AAAA-1\n")
    raw_r1 = tmp_path / "S1_raw_R1.fastq.gz"; raw_r1.write_text("x")
    raw_r2 = tmp_path / "S1_raw_R2.fastq.gz"; raw_r2.write_text("x")

    cfg = {
        "output_dir": str(tmp_path / "out"),
        "capture_mode": "hyb",
        "star_index": "idx",
        "whitelist": "wl",
        "limit_bam_sort_ram": 60000000000,
        "bam_sorting_bins": 200,
        "samples": [{"name": "S1", "cellranger_dir": str(cr_dir),
                     "r1": str(raw_r1), "r2": str(raw_r2)}],
        "pipeline": {"fdr_t3": 0.01},
    }

    R.run_pipeline(cfg, force=False)

    align_cmd = calls[1]
    assert "--capture-mode" in align_cmd  # sanity: this is the hyb align call
    assert align_cmd[align_cmd.index("--limit-bam-sort-ram") + 1] == "60000000000"
    assert align_cmd[align_cmd.index("--bam-sorting-bins") + 1] == "200"


def test_load_run_config_requires_star_index(tmp_path):
    cfg = tmp_path / "study.yaml"
    cfg.write_text('library_prep: none\noutput_dir: "%s/out"\nwhitelist: "%s/wl.txt"\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path))
    import pytest
    with pytest.raises(ValueError, match="star_index"):
        load_run_config(str(cfg))


def test_load_run_config_requires_whitelist(tmp_path):
    cfg = tmp_path / "study.yaml"
    cfg.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\n'
                   'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                   % (tmp_path, tmp_path, tmp_path))
    import pytest
    with pytest.raises(ValueError, match="whitelist"):
        load_run_config(str(cfg))


def test_run_pipeline_extract_align_use_current_cli_contract(tmp_path, monkeypatch):
    """Wiring regression test (Task 1.3) for the Task 1.2 CLI-contract break:
    `_run.py` used to shell out to `extract --bam <possorted_genome_bam.bam>
    --sample <name>` -- BOTH flags deleted from the current `extract` CLI,
    which now takes SAMPLE as a positional argument and raw --r1/--r2
    sequencer FASTQs, no BAM at all (see tests/test_extract.py).

    Every OTHER `run_pipeline` test in this file monkeypatches `_extract`
    itself, which is exactly why that break was invisible end-to-end: a
    stubbed `_extract` never builds an argv, so a stale flag inside the
    real function never gets exercised. This test instead monkeypatches
    `subprocess.run` ONE LEVEL LOWER, so the REAL `_extract`/`_align`
    wrapper functions in `_run.py` build their command lines for real, and
    asserts the emitted argv matches the CURRENT CLI contract.
    """
    import rebveal._run as R

    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    # Only the stages downstream of extract/align are stubbed -- they need a
    # real STARsolo matrix on disk, which a faked subprocess.run never
    # produces. Extract and align themselves are NOT stubbed: that's the
    # whole point of this test.
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    cr_dir = tmp_path / "cellranger" / "S1"
    cr_dir.mkdir(parents=True)
    raw_r1 = tmp_path / "S1_raw_R1.fastq.gz"; raw_r1.write_text("x")
    raw_r2 = tmp_path / "S1_raw_R2.fastq.gz"; raw_r2.write_text("x")

    cfg = {
        "output_dir": str(tmp_path / "out"),
        "enriched": True,
        "star_index": "idx",
        "whitelist": "wl",
        "samples": [{"name": "S1", "cellranger_dir": str(cr_dir),
                     "r1": str(raw_r1), "r2": str(raw_r2)}],
        "pipeline": {"fdr_t3": 0.01},
    }

    R.run_pipeline(cfg, force=False)

    assert len(calls) == 2, "expected exactly one extract call + one align call"
    extract_cmd, align_cmd = calls[0], calls[1]

    # --- extract: positional SAMPLE, --r1/--r2 raw FASTQs, no --bam/--sample.
    assert "extract" in extract_cmd
    assert "--bam" not in extract_cmd
    assert "--sample" not in extract_cmd
    extract_idx = extract_cmd.index("extract")
    assert extract_cmd[extract_idx + 1] == "S1"  # positional sample
    assert "--r1" in extract_cmd and "--r2" in extract_cmd
    assert extract_cmd[extract_cmd.index("--r1") + 1] == str(raw_r1)
    assert extract_cmd[extract_cmd.index("--r2") + 1] == str(raw_r2)
    assert "--out-dir" in extract_cmd

    # --- align: must consume the file names THIS extract actually writes
    # ({name}_R1.fq.gz barcode + {name}_cdna.fq.gz cDNA), not the old
    # {name}_unmapped_R1/_R2.fq.gz names extract no longer produces.
    assert "align" in align_cmd
    assert "--r1" in align_cmd and "--r2" in align_cmd
    r1_arg = align_cmd[align_cmd.index("--r1") + 1]
    r2_arg = align_cmd[align_cmd.index("--r2") + 1]
    assert r1_arg.endswith("S1_R1.fq.gz")
    assert r2_arg.endswith("S1_cdna.fq.gz")


def test_run_pipeline_rejects_metadata_without_celltype_column(tmp_path):
    # FIX 3: a --metadata file with no recognized celltype column would
    # otherwise make `_call_internal.py` silently treat every cell as a B
    # cell (all_are_bcells=True) -- fail fast in run_pipeline instead.
    import pytest
    from rebveal._run import run_pipeline

    user_md = tmp_path / "my_metadata.csv"
    user_md.write_text("cell,custom_label\nS1_AAAA,mine\n")
    cfg = {"output_dir": str(tmp_path / "out"), "enriched": True, "star_index": "x",
           "whitelist": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01}, "metadata": str(user_md)}
    with pytest.raises(ValueError, match="celltype"):
        run_pipeline(cfg, force=False)


# ---------------------------------------------------------------------------
# library_prep: forced, explicit declaration of how the library was prepped
# ---------------------------------------------------------------------------
def _prep_cfg(tmp_path, body=""):
    """A minimal single-sample study for testing `library_prep` derivation.

    Carries `gex_absent_ack` because these tests are about the prep -> capture
    mode / panel / substrate mapping, NOT about cohort completeness. A cohort
    that genuinely declares only enrichment channels is refused by
    `_cohort_schema.assert_gex_present`, which is tested in its own file.
    """
    p = tmp_path / "study.yaml"
    p.write_text(
        f'gex_absent_ack: true\n'
        f'{body}output_dir: "{tmp_path}/out"\nstar_index: "{tmp_path}/idx"\n'
        f'whitelist: "{tmp_path}/wl.txt"\n'
        f'samples:\n  - {{name: S1, cellranger_dir: "{tmp_path}/S1"}}\n'
    )
    return str(p)


def test_library_prep_is_required(tmp_path):
    """rebveal cannot infer the prep from the FASTQs, and guessing produces a
    clean run with wrong numbers -- so a config without `library_prep` must
    stop rather than assume."""
    import pytest
    with pytest.raises(ValueError, match="library_prep"):
        load_run_config(_prep_cfg(tmp_path))


def test_library_prep_rejects_panels_that_never_existed(tmp_path):
    """v2.1 and v2.3 name no physical pool, so they are not offerable preps."""
    import pytest
    for bogus in ("v2.1", "v2.3", "v3", "twist2"):
        with pytest.raises(ValueError, match="not a recognised prep"):
            load_run_config(_prep_cfg(tmp_path, f"library_prep: {bogus}\n"))


def test_library_prep_derives_capture_mode_panel_and_default_substrate(tmp_path):
    from rebveal._run import LIBRARY_PREPS
    expected = {
        "none":  ("standard", None,   "bam"),
        "v1":    ("standard", "v1",   "matrix"),
        "v2":    ("standard", "v2",   "matrix"),
        "v2.2":  ("standard", "v2.2", "matrix"),
        # v2.2 minus its 5 lytic primers; counted off the BAM because these are
        # short amplicons and BAM counting does not depend on which GeneFull
        # variant the aligner emitted.
        "latency16": ("standard", "latency16", "bam"),
        "twist": ("hyb",      None,   "bam"),
    }
    assert set(expected) == set(LIBRARY_PREPS), "prep list changed -- update this test"
    for prep, (capture, panel, substrate) in expected.items():
        assert (LIBRARY_PREPS[prep]["capture_mode"], LIBRARY_PREPS[prep]["panel"],
                LIBRARY_PREPS[prep]["substrate"]) == (capture, panel, substrate), prep
    # The preps every install can run. The ones whose panel is distributed
    # separately are loaded in the next test.
    for prep in ("none", "v1", "twist"):
        capture, panel, substrate = expected[prep]
        cfg = load_run_config(_prep_cfg(tmp_path, f"library_prep: {prep}\n"))
        assert (cfg["capture_mode"], cfg["panel"], cfg["count_substrate"]) == (
            capture, panel, substrate), prep


@pytest.mark.requires_private_panels
@pytest.mark.parametrize("prep,expected", [
    ("v2", ("standard", "v2", "matrix")),
    ("v2.2", ("standard", "v2.2", "matrix")),
    ("latency16", ("standard", "latency16", "bam")),
])
def test_separately_distributed_preps_load_when_their_panels_are_installed(
        tmp_path, prep, expected):
    cfg = load_run_config(_prep_cfg(tmp_path, f"library_prep: {prep}\n"))
    assert (cfg["capture_mode"], cfg["panel"], cfg["count_substrate"]) == expected


def test_substrate_is_decoupled_from_prep(tmp_path):
    """`library_prep` describes the TUBE; `count_substrate` describes how reads
    are counted. They are different axes: the Younis SLE arm (SLE4) is
    v1-primer-enriched in the tube and deliberately counted off the BAM.
    Collapsing them would silently move that analysis to the matrix path and
    change a published biological-validation result."""
    cfg = load_run_config(
        _prep_cfg(tmp_path, "library_prep: v1\ncount_substrate: bam\n"))
    assert cfg["panel"] == "v1"          # tube: v1-enriched
    assert cfg["count_substrate"] == "bam"
    assert cfg["enriched"] is False      # BAM path preserved

    # and the converse: an unenriched library counted off the matrix
    cfg = load_run_config(
        _prep_cfg(tmp_path, "library_prep: none\ncount_substrate: matrix\n"))
    assert cfg["panel"] is None and cfg["enriched"] is True


def test_bogus_substrate_is_rejected(tmp_path):
    import pytest
    with pytest.raises(ValueError, match="count_substrate"):
        load_run_config(_prep_cfg(tmp_path, "library_prep: v2\ncount_substrate: pickle\n"))


def test_contradicting_capture_mode_is_an_error(tmp_path):
    """capture_mode IS the same axis as the prep (it selects the alignment and
    caller path), so a contradiction there is always wrong."""
    import pytest
    with pytest.raises(ValueError, match="capture_mode"):
        load_run_config(_prep_cfg(tmp_path, "library_prep: none\ncapture_mode: hyb\n"))
    cfg = load_run_config(_prep_cfg(tmp_path, "library_prep: twist\ncapture_mode: hyb\n"))
    assert cfg["capture_mode"] == "hyb"  # agreeing is redundant, not wrong


def test_legacy_enriched_key_points_at_count_substrate(tmp_path):
    """A legacy `enriched:` that disagrees with the prep's default substrate
    must not be silently reinterpreted -- it has to be restated in the new
    vocabulary, since that is precisely where a result would move."""
    import pytest
    with pytest.raises(ValueError, match="count_substrate"):
        load_run_config(_prep_cfg(tmp_path, "library_prep: v1\nenriched: false\n"))
    # agreeing legacy key still loads
    cfg = load_run_config(_prep_cfg(tmp_path, "library_prep: none\nenriched: false\n"))
    assert cfg["count_substrate"] == "bam"


@pytest.mark.requires_private_panels
def test_declaring_a_primer_prep_surfaces_that_panel_caveats(tmp_path):
    """Declaring `v2` should tell you, at declaration time, that v2's LMP2A
    oligo binds BNRF1 -- the moment someone could still pick v2.2 instead."""
    import warnings
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        load_run_config(_prep_cfg(tmp_path, "library_prep: v2\n"))
    assert any("BNRF1" in str(w.message) for w in caught)
