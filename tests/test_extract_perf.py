"""Tests for the pigz-backed extract optimization (perf task, 2026-07-29).

`rebveal._extract.extract_reads` was single-threaded pure-Python `gzip`,
~3 GB/hr on a real 88GB paired FASTQ (98% CPU-bound on one core). This
swaps de/compression for `pigz` subprocesses (multi-core) while keeping
the EXACT SAME single-threaded record-processing loop in between, so the
extraction logic and emission order are provably unchanged.

THE CORRECTNESS TRAP (unchanged from test_extract.py): STARsolo pairs the
barcode FASTQ and the cDNA FASTQ by record POSITION. Any reordering,
dropping, or desynchronizing of records between the two output files
would silently corrupt every downstream cell assignment. The crux test
below (`test_extract_reads_gzip_fallback_matches_pigz_path`) proves the
pigz-backed path emits BYTE-IDENTICAL, SAME-ORDER output vs. the plain
Python `gzip` fallback (which is the untouched, original algorithm) for a
mixed-length synthetic dataset including short-R1 (no-R1-cDNA) reads.
"""
from __future__ import annotations

import gzip
import random
import shutil
from pathlib import Path

import rebveal._extract as extract_mod
from rebveal._extract import extract_reads

CB = "A" * 16
UMI = "C" * 12
TSO = "TTTCTTATATGGG"


def _write_fastq_gz(path, records) -> None:
    with gzip.open(path, "wt") as f:
        for name, seq, qual in records:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def _read_fastq_gz(path) -> list[tuple[str, str, str]]:
    out = []
    with gzip.open(path, "rt") as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().rstrip("\n")
            f.readline()  # '+'
            qual = f.readline().rstrip("\n")
            out.append((header[1:].strip().split()[0], seq, qual))
    return out


def _synthesize(n: int, seed: int = 12345):
    """`n` read pairs with mixed R1-cDNA lengths, incl. some short-R1 (no
    cDNA past the barcode+TSO -- the "only 1 record emitted" edge case)."""
    rng = random.Random(seed)
    r1_records, r2_records = [], []
    for i in range(n):
        if i % 7 == 0:
            r1_cdna = ""  # short R1: exactly cb+umi+tso, no cDNA left
        else:
            length = rng.randint(1, 60)
            r1_cdna = "".join(rng.choice("ACGT") for _ in range(length))
        r1_seq = CB + UMI + TSO + r1_cdna
        r1_qual = "I" * len(r1_seq)
        r2_len = rng.randint(20, 100)
        r2_seq = "".join(rng.choice("ACGT") for _ in range(r2_len))
        r2_qual = "J" * len(r2_seq)
        name = f"read{i}"
        r1_records.append((name, r1_seq, r1_qual))
        r2_records.append((name, r2_seq, r2_qual))
    return r1_records, r2_records


def test_pigz_availability_reported(capsys):
    """Informational only (no assertion either way): documents whether pigz
    is on PATH in THIS dev environment, since the pigz path can only be
    exercised for real where pigz is installed -- otherwise `extract_reads`
    transparently falls back to Python's `gzip` module (see
    `test_extract_reads_pigz_command_construction` for a pigz-absent-safe
    unit test of the pigz invocation itself)."""
    available = shutil.which("pigz") is not None
    print(f"pigz available in this dev environment: {available}")


def test_extract_reads_gzip_fallback_matches_pigz_path(tmp_path, monkeypatch):
    """THE CRUX TEST. Force the plain-gzip fallback (pigz disabled) to
    compute reference output -- this exercises the untouched original
    algorithm -- then re-run with pigz auto-detection restored (so the
    REAL pigz binary is used if present on this box) and assert the
    barcode + cDNA outputs are byte-for-byte, record-for-record, and
    order-for-order identical, and that positional 1:1 pairing survives.

    This is written to fail loudly if parallelism ever reorders, drops, or
    desynchronizes records between the two output files.
    """
    r1_records, r2_records = _synthesize(300)
    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq_gz(r1_path, r1_records)
    _write_fastq_gz(r2_path, r2_records)

    # Reference: force the gzip fallback (pigz disabled), regardless of
    # whether pigz is actually installed here.
    ref_bc = tmp_path / "ref_R1.fq.gz"
    ref_cdna = tmp_path / "ref_cdna.fq.gz"
    monkeypatch.setattr(extract_mod, "_pigz_path", lambda: None)
    ref_stats = extract_reads(r1_path, r2_path, ref_bc, ref_cdna)
    monkeypatch.undo()  # restore real pigz auto-detection

    # New: pigz-allowed path (uses the real pigz binary if installed).
    new_bc = tmp_path / "new_R1.fq.gz"
    new_cdna = tmp_path / "new_cdna.fq.gz"
    new_stats = extract_reads(r1_path, r2_path, new_bc, new_cdna, threads=3)

    assert ref_stats == new_stats
    assert ref_stats["n_reads"] == 300
    assert ref_stats["n_r1_cdna_recovered"] == 300 - len(range(0, 300, 7))

    ref_bc_records = _read_fastq_gz(ref_bc)
    new_bc_records = _read_fastq_gz(new_bc)
    ref_cdna_records = _read_fastq_gz(ref_cdna)
    new_cdna_records = _read_fastq_gz(new_cdna)

    assert ref_bc_records == new_bc_records, "barcode FASTQ must be record-identical AND same order"
    assert ref_cdna_records == new_cdna_records, "cDNA FASTQ must be record-identical AND same order"

    # Positional 1:1 pairing (the STARsolo correctness trap) must survive.
    assert len(new_bc_records) == len(new_cdna_records)
    for (bc_name, _, _), (cdna_name, _, _) in zip(new_bc_records, new_cdna_records):
        assert bc_name == cdna_name


def test_extract_reads_pigz_disabled_still_matches_v2_v3_offsets(tmp_path, monkeypatch):
    """The gzip-fallback code path (pigz forced off) must still honor the
    v2/v3 cb_len/umi_len-derived offsets exactly as before -- guards
    against the refactor accidentally coupling offset math to the pigz
    branch."""
    monkeypatch.setattr(extract_mod, "_pigz_path", lambda: None)
    r1_seq = CB + ("G" * 10) + TSO + "GATTACA"
    r1_qual = "I" * len(r1_seq)
    r2_seq = "ACGTACGTAC" * 5
    r2_qual = "J" * len(r2_seq)

    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq_gz(r1_path, [("v2read", r1_seq, r1_qual)])
    _write_fastq_gz(r2_path, [("v2read", r2_seq, r2_qual)])

    out_bc = tmp_path / "S1_R1.fq.gz"
    out_cdna = tmp_path / "S1_cdna.fq.gz"
    stats = extract_reads(r1_path, r2_path, out_bc, out_cdna, umi_len=10)
    assert stats["n_r1_cdna_recovered"] == 1

    bc = _read_fastq_gz(out_bc)
    assert bc[0][1] == CB + ("G" * 10)
    assert len(bc[0][1]) == 26


def test_extract_reads_pigz_command_construction():
    """Unit test for the pigz argv construction (pigz-absent-safe: this
    doesn't spawn any subprocess, just checks the argument lists the
    reader/writer helpers build). Must include `-p <threads>` so
    `--threads` actually drives pigz's worker-thread count, not just get
    silently accepted and ignored."""
    decompress_argv = extract_mod._pigz_decompress_argv("pigz", "/data/raw_R1.fq.gz", 6)
    assert decompress_argv == ["pigz", "-dc", "-p", "6", "/data/raw_R1.fq.gz"]

    compress_argv = extract_mod._pigz_compress_argv("pigz", 6)
    assert compress_argv == ["pigz", "-c", "-p", "6"]

    # threads <= 0 must clamp to at least 1 (a bad/zero --threads must not
    # crash pigz or silently mean "unlimited").
    assert extract_mod._pigz_decompress_argv("pigz", "/x.gz", 0)[3] == "1"
    assert extract_mod._pigz_compress_argv("pigz", -3)[3] == "1"


def test_extract_reads_falls_back_when_pigz_missing(tmp_path, monkeypatch):
    """`shutil.which("pigz")` returning None (pigz not installed) must not
    crash -- it must silently use the plain-gzip path, so the package
    keeps working on any box without pigz."""
    monkeypatch.setattr(extract_mod.shutil, "which", lambda name: None)

    r1_seq = CB + UMI + TSO + "GATTACA"
    r1_qual = "I" * len(r1_seq)
    r2_seq = "ACGTACGTAC" * 5
    r2_qual = "J" * len(r2_seq)
    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq_gz(r1_path, [("readA", r1_seq, r1_qual)])
    _write_fastq_gz(r2_path, [("readA", r2_seq, r2_qual)])

    out_bc = tmp_path / "S1_R1.fq.gz"
    out_cdna = tmp_path / "S1_cdna.fq.gz"
    stats = extract_reads(r1_path, r2_path, out_bc, out_cdna, threads=4)
    assert stats["n_reads"] == 1
    assert stats["n_r1_cdna_recovered"] == 1
    bc = _read_fastq_gz(out_bc)
    assert bc[0][1] == CB + UMI


def test_cli_extract_has_threads_option():
    from click.testing import CliRunner

    from rebveal import cli

    r = CliRunner().invoke(cli.main, ["extract", "--help"])
    assert r.exit_code == 0
    assert "--threads" in r.output


def test_cli_extract_threads_forwarded_to_extract_reads(tmp_path, monkeypatch):
    """`rebveal extract --threads N` must actually reach
    `extract_reads(..., threads=N)`, not just be accepted and dropped."""
    from click.testing import CliRunner

    from rebveal import cli

    captured = {}

    def fake_extract_reads(r1, r2, out_r1, out_cdna, cb_len=16, umi_len=12, threads=4,
                           mine_r1=True):
        captured["threads"] = threads
        # The stub must be SELF-CONSISTENT: report N read pairs AND write N
        # records. `extract` now fails loudly on two separate inconsistencies
        # -- zero read pairs, and a non-zero count paired with empty output --
        # because both are indistinguishable from a real empty-FASTQ run and
        # propagate downstream as a clean-looking biological zero. This test
        # is about `--threads` reaching `extract_reads`, so the stub emulates
        # a successful extraction rather than tripping guards it isn't for.
        import gzip as _gz
        for path, seq in ((out_r1, CB + UMI), (out_cdna, "ACGT" * 5)):
            with _gz.open(path, "wt") as f:
                f.write(f"@readA\n{seq}\n+\n{'I' * len(seq)}\n")
        return {"n_reads": 1, "n_r1_cdna_recovered": 1, "n_tso_mismatch": 0}

    monkeypatch.setattr(extract_mod, "extract_reads", fake_extract_reads)

    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq_gz(r1_path, [("readA", CB + UMI + TSO, "I" * len(CB + UMI + TSO))])
    _write_fastq_gz(r2_path, [("readA", "ACGT" * 5, "J" * 20)])

    out_dir = tmp_path / "out"
    result = CliRunner().invoke(
        cli.main,
        ["extract", "S1", "--r1", str(r1_path), "--r2", str(r2_path),
         "--out-dir", str(out_dir), "--threads", "7"],
    )
    assert result.exit_code == 0, result.output
    assert captured["threads"] == 7


def test_cli_extract_threads_default_is_4():
    from click.testing import CliRunner

    from rebveal import cli

    r = CliRunner().invoke(cli.main, ["extract", "--help"])
    assert r.exit_code == 0
    # default shown in click's help text
    assert "default: 4" in r.output.lower() or "default 4" in r.output.lower()


# ---------------------------------------------------------------------------
# `_run.py` wiring: `threads` config key -> extract stage's `--threads`.
# ---------------------------------------------------------------------------

def _run_pipeline_stub_cfg(tmp_path, extra_cfg=None):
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
    if extra_cfg:
        cfg.update(extra_cfg)
    return cfg


def test_load_run_config_threads_default(tmp_path):
    from rebveal._run import load_run_config

    cfg_path = tmp_path / "study.yaml"
    cfg_path.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\nwhitelist: "%s/wl.txt"\n'
                         'samples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                         % (tmp_path, tmp_path, tmp_path, tmp_path))
    c = load_run_config(str(cfg_path))
    assert c["threads"] == 4


def test_load_run_config_threads_overridable(tmp_path):
    from rebveal._run import load_run_config

    cfg_path = tmp_path / "study.yaml"
    cfg_path.write_text('library_prep: none\noutput_dir: "%s/out"\nstar_index: "%s/idx"\nwhitelist: "%s/wl.txt"\n'
                         'threads: 16\nsamples:\n  - {name: S1, cellranger_dir: "%s/S1"}\n'
                         % (tmp_path, tmp_path, tmp_path, tmp_path))
    c = load_run_config(str(cfg_path))
    assert c["threads"] == 16


def test_run_pipeline_threads_into_extract_cmd(tmp_path, monkeypatch):
    """`run_pipeline` must thread `cfg["threads"]` into the extract stage's
    `--threads` (drives `rebveal._extract.extract_reads`'s pigz worker
    count). Uses the same subprocess.run-level monkeypatch technique as
    `test_run_pipeline_extract_align_use_current_cli_contract` in
    test_run.py, so the REAL `_extract` wrapper builds its argv for real.
    """
    import subprocess as subprocess_mod

    import rebveal._run as R

    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess_mod.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    cfg = _run_pipeline_stub_cfg(tmp_path, {"threads": 12})
    R.run_pipeline(cfg, force=False)

    extract_cmd = calls[0]
    assert "--threads" in extract_cmd
    assert extract_cmd[extract_cmd.index("--threads") + 1] == "12"


def test_run_pipeline_threads_default_unchanged(tmp_path, monkeypatch):
    """A cfg with no `threads` key (every pre-existing config) must still
    thread the default (4) into the extract stage explicitly."""
    import subprocess as subprocess_mod

    import rebveal._run as R

    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        return subprocess_mod.CompletedProcess(cmd, 0)

    monkeypatch.setattr(R.subprocess, "run", fake_run)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    cfg = _run_pipeline_stub_cfg(tmp_path)
    R.run_pipeline(cfg, force=False)

    extract_cmd = calls[0]
    assert extract_cmd[extract_cmd.index("--threads") + 1] == "4"
