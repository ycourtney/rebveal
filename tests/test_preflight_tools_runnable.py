"""On PATH is not the same as runnable.

A cluster module can put samtools on PATH while its shared libraries are
missing on that node. It then dies with `error while loading shared libraries`
at exit 127 -- observed on a shared cluster *after* STAR had already succeeded. At the end
of a 20-hour alignment that is a whole run lost to a check that takes a
millisecond up front.
"""

import shutil

import pytest

from rebveal import _run

# `samples` must be non-empty or the config guard returns before the tool
# checks are ever reached. The sample's own paths are allowed to be missing --
# those produce their own problems, which these tests filter past.
BASE = {
    "output_dir": "/tmp/out",
    "star_index": "/tmp",
    "whitelist": __file__,
    "library_prep": "none",
    "samples": [{"name": "S1", "r1": "/nope/a.fq.gz", "r2": "/nope/b.fq.gz",
                 "cellranger_dir": "/nope/outs"}],
}


class _Result:
    def __init__(self, returncode, stderr=""):
        self.returncode = returncode
        self.stderr = stderr
        self.stdout = ""


def _problems(monkeypatch, run_impl, which_impl=lambda t: "/usr/bin/" + t):
    monkeypatch.setattr(shutil, "which", which_impl)
    monkeypatch.setattr(_run.subprocess, "run", run_impl)
    return _run.preflight_run_config(dict(BASE))


def test_a_broken_shared_library_is_caught(monkeypatch):
    """The exact cluster failure: on PATH, exit 127, libcrypto missing."""
    def fake_run(cmd, **kw):
        if cmd[0] == "samtools":
            return _Result(127, "samtools: error while loading shared "
                                "libraries: libcrypto.so.10: cannot open "
                                "shared object file: No such file or directory")
        return _Result(0)
    problems = _problems(monkeypatch, fake_run)
    assert any("samtools" in p and "fails to run" in p for p in problems)
    assert any("libcrypto" in p for p in problems)


def test_a_tool_missing_from_path_still_reported(monkeypatch):
    problems = _problems(monkeypatch, lambda cmd, **kw: _Result(0),
                         which_impl=lambda t: None if t == "STAR" else "/usr/bin/" + t)
    assert any("STAR is not on PATH" in p for p in problems)


def test_working_tools_produce_no_tool_problems(monkeypatch):
    """Missing sample paths still get reported; only TOOL problems must vanish."""
    problems = _problems(monkeypatch, lambda cmd, **kw: _Result(0))
    tool_problems = [p for p in problems
                     if "is not on PATH" in p or "fails to run" in p
                     or "could not be run" in p]
    assert tool_problems == []


def test_an_unexecutable_binary_is_caught(monkeypatch):
    def fake_run(cmd, **kw):
        raise OSError("Exec format error")
    problems = _problems(monkeypatch, fake_run)
    assert any("could not be run" in p for p in problems)


def test_a_hanging_tool_does_not_hang_the_preflight(monkeypatch):
    """A timeout must be reported, not raised at the caller."""
    def fake_run(cmd, **kw):
        assert kw.get("timeout"), "the version probe must be bounded"
        raise _run.subprocess.TimeoutExpired(cmd, kw["timeout"])
    problems = _problems(monkeypatch, fake_run)
    assert any("could not be run" in p for p in problems)


# --- the standalone align stage must check BEFORE it starts, not after ---

def test_align_refuses_immediately_when_samtools_is_absent(monkeypatch, tmp_path):
    """`align` shells out to samtools only at the END, to subset ebv_only.bam.

    On a real 2e9-read library that meant STAR and the coordinate sort both
    finished and the stage then died on `FileNotFoundError: samtools`, 14.5
    hours in. The check must happen before STAR is invoked.
    """
    from click.testing import CliRunner

    from rebveal import cli

    started = []
    monkeypatch.setattr(cli.subprocess, "run",
                        lambda *a, **k: started.append(a) or _Result(0))
    monkeypatch.setattr(cli.shutil, "which",
                        lambda t: None if t == "samtools" else "/usr/bin/" + t)

    result = CliRunner().invoke(cli.main, [
        "align", "--r1", __file__, "--r2", __file__,
        "--star-index", str(tmp_path), "--whitelist", __file__,
        "--out-dir", str(tmp_path / "out"), "--umi-len", "12",
    ])
    assert result.exit_code != 0
    assert "samtools is not on PATH" in result.output
    assert not started, "STAR must not be invoked when samtools is absent"


def test_a_tool_whose_version_text_is_not_utf8_is_still_runnable(tmp_path, monkeypatch):
    """Ubuntu's packaged samtools 1.22.1 prints a non-UTF-8 byte (0xab) in the
    compiler flags of `samtools --version`. Decoding that strictly raised
    UnicodeDecodeError out of the preflight, so a working samtools aborted
    `rebveal run` and `rebveal align` before they started. Only the exit code
    matters here; the text is read for a hint when the tool FAILS."""
    import os
    import stat

    from rebveal._resources import check_tool

    tool = tmp_path / "faketool"
    tool.write_bytes(b"#!/bin/sh\nprintf 'faketool 1.0\\nCFLAGS: -ffile-prefix-map=\\253x\\273\\n'\n")
    tool.chmod(tool.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{tmp_path}{os.pathsep}{os.environ['PATH']}")

    assert check_tool("faketool", "the test") is None
