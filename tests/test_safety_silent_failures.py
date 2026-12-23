"""Safety net for skip-on-existence and success-banner-after-failure.

These have bitten this project repeatedly. One cluster job printed
`RESULT <sample> EBVreads=0 ... barcodes=0` for five samples AFTER
`EXITING because of fatal PARAMETERS error`, because a STAR job that dies
fatally still runs the rest of the shell script. Those lines were
indistinguishable from real biological zeros.

The rule these tests pin: **a zero is only biological if a real artifact
exists.** Confirm by content, never by path and never by log text.
"""
from __future__ import annotations

import gzip
import shutil
import subprocess
from pathlib import Path

import click
import pytest

import rebveal._run as R
from rebveal._run import _exists, _solo_matrix_ok


def _write_fq_gz(path: Path, text: str = "@r\nACGT\n+\nIIII\n") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as f:
        f.write(text)
    return path


def _write_solo(raw: Path) -> Path:
    raw.mkdir(parents=True, exist_ok=True)
    (raw / "barcodes.tsv").write_text("AAAA-1\n")
    (raw / "features.tsv").write_text("E_G1\tG1\tGene Expression\n")
    (raw / "matrix.mtx").write_text(
        "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 1\n")
    return raw


# --------------------------------------------------------------------------- #
# _exists validates CONTENT, not path
# --------------------------------------------------------------------------- #


def test_exists_rejects_an_empty_gzip(tmp_path):
    """An 'empty' gzip is a perfectly valid ~20-byte file. Skipping extract on
    one means the aligner runs on nothing and reports a clean zero."""
    empty = tmp_path / "empty.fq.gz"
    with gzip.open(empty, "wt"):
        pass
    assert empty.stat().st_size > 0, "fixture assumption: nonzero size"
    assert _exists(empty) is False


def test_exists_accepts_a_real_gzip(tmp_path):
    assert _exists(_write_fq_gz(tmp_path / "real.fq.gz")) is True


def test_exists_rejects_a_corrupt_gzip(tmp_path):
    bad = tmp_path / "bad.fq.gz"
    bad.write_bytes(b"this is not gzip at all, but it is not empty either")
    assert _exists(bad) is False


def test_exists_rejects_an_empty_directory(tmp_path):
    """The exact STAR failure: a run that died after creating Solo.out/ used to
    be skipped forever."""
    d = tmp_path / "Solo.out"
    d.mkdir()
    assert _exists(d) is False


def test_exists_rejects_a_directory_of_empty_files(tmp_path):
    d = tmp_path / "raw"
    d.mkdir()
    (d / "matrix.mtx").write_text("")
    assert _exists(d) is False


@pytest.mark.skipif(
    shutil.which("samtools") is None,
    reason="needs a real samtools: this checks what `samtools quickcheck` "
           "catches beyond the gzip fallback used when samtools is absent")
def test_exists_rejects_a_bam_that_fails_quickcheck(tmp_path):
    """`samtools quickcheck` catches a truncated BAM (missing BGZF EOF block)
    that a size check waves through."""
    bam = tmp_path / "truncated.bam"
    bam.write_bytes(b"\x1f\x8b\x08\x04" + b"\x00" * 200)  # BGZF magic, then junk
    assert _exists(bam) is False


def test_exists_accepts_a_real_bam(tmp_path):
    import pysam
    bam = tmp_path / "ok.bam"
    with pysam.AlignmentFile(
        str(bam), "wb",
        header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "NC_007605.1", "LN": 171823}]},
    ):
        pass
    assert _exists(bam) is True


# --------------------------------------------------------------------------- #
# STARsolo matrix completeness
# --------------------------------------------------------------------------- #


def test_solo_matrix_ok_requires_all_three_files(tmp_path):
    raw = tmp_path / "raw"
    assert _solo_matrix_ok(raw) is False           # absent
    raw.mkdir()
    assert _solo_matrix_ok(raw) is False           # empty dir
    (raw / "barcodes.tsv").write_text("AAAA-1\n")
    assert _solo_matrix_ok(raw) is False           # partial
    assert _solo_matrix_ok(_write_solo(raw)) is True


def test_solo_matrix_ok_accepts_gzipped_members(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    for stem in ("barcodes.tsv", "features.tsv", "matrix.mtx"):
        with gzip.open(raw / f"{stem}.gz", "wt") as f:
            f.write("x\n")
    assert _solo_matrix_ok(raw) is True


def test_run_pipeline_realigns_when_solo_dir_exists_but_is_empty(tmp_path, monkeypatch):
    """The headline regression: STAR died after creating Solo.out/. The old
    `_exists` returned True for any directory, so align was skipped forever and
    the whole cohort reported zeros."""
    calls = []
    monkeypatch.setattr(R, "_extract", lambda *a, **k: calls.append("extract"))
    monkeypatch.setattr(R, "_align", lambda *a, **k: calls.append("align"))
    monkeypatch.setattr(R, "_splice_scan", lambda *a, **k: calls.append("splice"))
    monkeypatch.setattr(R, "_build", lambda *a, **k: calls.append("build"))
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: calls.append("annotate"))
    monkeypatch.setattr(R, "_call", lambda *a, **k: calls.append("call"))

    out = tmp_path / "out"
    (out / "S1").mkdir(parents=True)
    _write_fq_gz(out / "S1" / "S1_R1.fq.gz")
    _write_fq_gz(out / "S1" / "S1_cdna.fq.gz")
    # The corpse of a dead STAR run: the directory, and nothing in it.
    (out / "S1" / "star" / "Solo.out" / "GeneFull_ExonOverIntron" / "raw").mkdir(parents=True)

    cfg = {"output_dir": str(out), "enriched": True, "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01}}
    R.run_pipeline(cfg, force=False)

    assert "align" in calls, "align was skipped on an empty Solo.out/ corpse"
    assert "extract" not in calls, "valid FASTQs should still short-circuit extract"


def test_run_pipeline_reextracts_when_fastqs_are_empty_gzips(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(R, "_extract", lambda *a, **k: calls.append("extract"))
    monkeypatch.setattr(R, "_align", lambda *a, **k: calls.append("align"))
    monkeypatch.setattr(R, "_splice_scan", lambda *a, **k: None)
    monkeypatch.setattr(R, "_build", lambda *a, **k: None)
    monkeypatch.setattr(R, "_annotate", lambda *a, **k: None)
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)

    out = tmp_path / "out"
    (out / "S1").mkdir(parents=True)
    for name in ("S1_R1.fq.gz", "S1_cdna.fq.gz"):
        with gzip.open(out / "S1" / name, "wt"):
            pass  # valid gzip, zero payload
    _write_solo(out / "S1" / "star" / "Solo.out" / "GeneFull_ExonOverIntron" / "raw")

    cfg = {"output_dir": str(out), "enriched": True, "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01}}
    R.run_pipeline(cfg, force=False)

    assert "extract" in calls, "extract was skipped on empty-payload gzips"



def test_extract_cli_refuses_to_report_success_on_zero_reads(tmp_path):
    """`rebveal extract` printed a green `Done.` after reading nothing."""
    from click.testing import CliRunner

    from rebveal import cli

    r1 = _write_fq_gz(tmp_path / "r1.fq.gz", "")
    r2 = _write_fq_gz(tmp_path / "r2.fq.gz", "")
    result = CliRunner().invoke(cli.main, [
        "extract", "S1", "--r1", str(r1), "--r2", str(r2),
        "--out-dir", str(tmp_path / "out"),
    ])

    assert result.exit_code != 0
    assert "ZERO read pairs" in result.output
    assert "Done." not in result.output


# --------------------------------------------------------------------------- #
# One error line, not two stacked tracebacks
# --------------------------------------------------------------------------- #


def test_stage_run_converts_calledprocesserror_to_one_line(monkeypatch):
    def boom(cmd, check=True, **_kw):
        raise subprocess.CalledProcessError(2, cmd)

    monkeypatch.setattr(R.subprocess, "run", boom)
    with pytest.raises(click.ClickException) as exc:
        R._stage_run(["some", "command"], "call")
    assert "call failed (exit 2)" in str(exc.value)


def test_cli_run_checked_converts_calledprocesserror_to_one_line(monkeypatch):
    from rebveal import cli

    def boom(cmd, check=True, **_kw):
        raise subprocess.CalledProcessError(1, cmd)

    monkeypatch.setattr(cli.subprocess, "run", boom)
    with pytest.raises(click.ClickException) as exc:
        cli._run_checked([sys_executable(), "-c", "pass"], "rebveal call")
    assert "rebveal call failed (exit 1)" in str(exc.value)


def test_cli_run_checked_reports_a_missing_executable_clearly():
    from rebveal import cli

    with pytest.raises(click.ClickException, match="not on PATH"):
        cli._run_checked(["definitely-not-a-real-binary-xyz"], "STARsolo alignment")


def sys_executable() -> str:
    import sys
    return sys.executable
