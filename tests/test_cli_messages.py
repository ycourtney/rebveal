"""What a user reads: help text, rerun messages, config warnings, STAR hints.

None of these tests touches which cells are called. They pin the wording and
the count of messages a first-time user sees.
"""
from __future__ import annotations

import json
import os
import pickle
import subprocess
import sys
from pathlib import Path

import click
import pytest
from click.testing import CliRunner

import rebveal._config_keys as CK
import rebveal._pickle_compat as PC
import rebveal._run as R
from rebveal import cli

_CALL_PY = Path(R.__file__).parent / "_call_internal.py"
#: Another module owns this command's help text.
_SKIP_HELP = {"fetch-index"}


def _help(command: str) -> str:
    result = CliRunner().invoke(cli.main, [command, "--help"])
    assert result.exit_code == 0, result.output
    return result.output


def _commands() -> list:
    return sorted(set(cli.main.commands) - _SKIP_HELP)


# --------------------------------------------------------------------------- #
# Help text
# --------------------------------------------------------------------------- #

def test_run_help_does_not_ask_for_the_cellranger_bam() -> None:
    text = _help("run")
    assert "possorted_genome_bam" not in text
    assert "filtered_feature_bc_matrix" in text
    assert "per_sample_outs" in text


def test_align_help_renders_a_single_percent_sign() -> None:
    text = _help("align")
    assert "45%" in text
    assert "%%" not in text


@pytest.mark.parametrize("command", _commands())
def test_help_has_no_history_or_internal_terms(command: str) -> None:
    text = " ".join(_help(command).split())
    for phrase in ("used to", "unchanged from before", "this phase",
                   "this project", "previously", "STEP 5c", "spike-in ladder",
                   "the ladder", "happened here", "%%", "old fixed",
                   "rebveal._", "(legacy)"):
        assert phrase not in text, f"`rebveal {command} --help` says {phrase!r}"


def test_call_help_explains_its_two_fdr_options() -> None:
    text = " ".join(_help("call").split())
    assert "T3" not in text and "T4" not in text
    assert "--fdr-t3" in text and "--fdr-t4" in text
    assert "default 0.01" in text


def test_build_pickle_says_why_a_panel_is_refused_for_a_bam_counted_prep(
        tmp_path: Path) -> None:
    bam = tmp_path / "x.bam"
    bam.write_bytes(b"")
    result = CliRunner().invoke(cli.main, [
        "build-pickle", "--bam", str(bam), "--sample-id", "S1",
        "--out", str(tmp_path / "o.pkl"),
        "--library-prep", "latency16", "--panel", "latency16"])
    assert result.exit_code != 0
    text = " ".join(result.output.split())
    assert "uses no primer panel" not in text
    assert "counted from the BAM" in text
    assert "Drop --panel" in text


def test_build_pickle_still_says_no_panel_for_a_prep_without_one(
        tmp_path: Path) -> None:
    bam = tmp_path / "x.bam"
    bam.write_bytes(b"")
    result = CliRunner().invoke(cli.main, [
        "build-pickle", "--bam", str(bam), "--sample-id", "S1",
        "--out", str(tmp_path / "o.pkl"),
        "--library-prep", "none", "--panel", "v2"])
    assert result.exit_code != 0
    assert "uses no primer panel" in " ".join(result.output.split())


# --------------------------------------------------------------------------- #
# Reruns say which stages they skipped
# --------------------------------------------------------------------------- #

def _patch_stages(monkeypatch: pytest.MonkeyPatch, done: bool) -> list:
    """Replace every stage with a recorder; `done` fakes finished outputs."""
    ran: list = []
    for stage in ("_extract", "_align", "_align_hyb", "_splice_scan", "_build",
                  "_annotate"):
        monkeypatch.setattr(
            R, stage, lambda *a, _s=stage, **k: ran.append(_s))
    monkeypatch.setattr(R, "_call", lambda *a, **k: None)
    monkeypatch.setattr(R, "write_run_diagnostics", lambda *a, **k: "")
    for check in ("_exists", "_solo_matrix_ok", "_csv_covers_samples",
                  "_pkl_covers_samples"):
        monkeypatch.setattr(R, check, lambda *a, **k: done)
    return ran


def _std_cfg(tmp_path: Path) -> dict:
    (tmp_path / "cr").mkdir(exist_ok=True)
    return {"output_dir": str(tmp_path / "out"), "star_index": "idx",
            "whitelist": "wl", "pipeline": {"fdr_t3": 0.01},
            "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "cr")}]}


_REUSE = "reusing existing output (use --force to redo)"


def test_a_rerun_names_every_stage_it_skipped(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture) -> None:
    ran = _patch_stages(monkeypatch, done=True)
    with caplog.at_level("INFO", logger="rebveal._run"):
        R.run_pipeline(_std_cfg(tmp_path), force=False)
    assert ran == []
    lines = [r.getMessage() for r in caplog.records if _REUSE in r.getMessage()]
    assert lines == [
        f"S1: extract: {_REUSE}",
        f"S1: align: {_REUSE}",
        f"splice-scan: {_REUSE}",
        f"build: {_REUSE}",
        f"annotate: {_REUSE}",
    ]
    assert all(r.levelname == "INFO" for r in caplog.records
               if _REUSE in r.getMessage())


@pytest.mark.parametrize("done,force", [(False, False), (True, True)])
def test_a_stage_that_runs_is_not_reported_as_reused(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture, done: bool, force: bool) -> None:
    ran = _patch_stages(monkeypatch, done=done)
    with caplog.at_level("INFO", logger="rebveal._run"):
        R.run_pipeline(_std_cfg(tmp_path), force=force)
    assert ran == ["_extract", "_align", "_splice_scan", "_build", "_annotate"]
    assert not [r for r in caplog.records if _REUSE in r.getMessage()]


def test_a_capture_rerun_names_its_skipped_stages(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture) -> None:
    import rebveal._capture_mode as CM
    ran = _patch_stages(monkeypatch, done=True)
    monkeypatch.setattr(R, "_assert_hyb_index", lambda *a, **k: None)
    monkeypatch.setattr(R, "_capture_call", lambda *a, **k: ({}, {}))
    monkeypatch.setattr(CM, "read_cell_barcodes", lambda *a, **k: set())
    monkeypatch.setattr(CM, "read_cell_ncount", lambda *a, **k: {})
    monkeypatch.setattr(CM, "hyb_b_cell_counts", lambda *a, **k: {})
    cfg = dict(_std_cfg(tmp_path), capture_mode="hyb")
    with caplog.at_level("INFO", logger="rebveal._run"):
        R.run_pipeline(cfg, force=False)
    assert ran == []
    lines = [r.getMessage() for r in caplog.records if _REUSE in r.getMessage()]
    assert lines == [f"S1: extract: {_REUSE}", f"S1: align: {_REUSE}"]


def test_run_logging_shows_info_lines_on_stderr() -> None:
    """`rebveal run` configures no logging of its own unless told to, and an
    INFO line that reaches no handler is never seen."""
    code = (
        "import logging\n"
        "from rebveal import cli\n"
        "cli._enable_run_logging()\n"
        "logging.getLogger('rebveal._run').info('S1: extract: reusing')\n"
        "logging.getLogger('rebveal._run').warning('careful')\n")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True,
                         text=True, env=R._stage_env())
    assert out.returncode == 0, out.stderr
    assert out.stderr.splitlines() == [
        "[rebveal run] S1: extract: reusing",
        "[rebveal run] WARNING: careful",
    ]


# --------------------------------------------------------------------------- #
# Ignored-key warnings print once
# --------------------------------------------------------------------------- #

_STUDY = """\
output_dir: {out}
library_prep: none
star_index: /nonexistent/index
whitelist: /nonexistent/whitelist.txt
bogus_top: 1
pipeline:
  bogus_pipeline: 1
samples:
  - name: S1
    r1: a.fq.gz
    r2: b.fq.gz
    cellranger_dir: cr
"""


def test_run_prints_each_ignored_key_warning_once(tmp_path: Path) -> None:
    cfg = tmp_path / "study.yaml"
    cfg.write_text(_STUDY.format(out=tmp_path / "out"))
    env = {k: v for k, v in R._stage_env().items() if k != CK.REPORTED_ENV}
    out = subprocess.run(
        [sys.executable, "-m", "rebveal.cli", "run", "--config", str(cfg)],
        capture_output=True, text=True, env=env)
    text = out.stdout + out.stderr
    assert out.returncode != 0 and "preflight" in text      # no inputs exist
    assert text.count("'bogus_top'") == 1
    assert text.count("'pipeline.bogus_pipeline'") == 1
    assert "[rebveal run] WARNING: " in text


def test_the_call_stage_of_a_run_does_not_repeat_the_warnings(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """`rebveal run` reports ignored keys when it loads the config. The call
    stage it spawns is handed the same `pipeline:` block and would report the
    same keys a second time."""
    monkeypatch.delenv(CK.REPORTED_ENV, raising=False)
    cfg = tmp_path / "study.yaml"
    cfg.write_text(_STUDY.format(out=tmp_path / "out"))
    seen: dict = {}

    def fake_run_pipeline(run_cfg: dict, force: bool = False) -> None:
        call_cfg = tmp_path / "call_config.yaml"
        call_cfg.write_text(
            f'samples:\n  - name: "S1"\noutput_dir: "{tmp_path}"\n'
            "pipeline: {bogus_pipeline: 1}\n")
        child = subprocess.run(
            [sys.executable, str(_CALL_PY), "--config", str(call_cfg)],
            capture_output=True, text=True, env=R._stage_env())
        seen["child"] = child.stdout + child.stderr

    monkeypatch.setattr(R, "run_pipeline", fake_run_pipeline)
    result = CliRunner().invoke(
        cli.main, ["run", "--config", str(cfg), "--skip-preflight"])
    assert result.exit_code == 0, result.output
    assert "bogus_pipeline" not in seen["child"]
    assert CK.REPORTED_ENV not in os.environ       # scoped to the pipeline


def test_call_alone_prints_each_ignored_key_warning_once(tmp_path: Path) -> None:
    call_cfg = tmp_path / "config.yaml"
    call_cfg.write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{tmp_path}"\n'
        "pipeline: {bogus_pipeline: 1}\n")
    env = {k: v for k, v in R._stage_env().items() if k != CK.REPORTED_ENV}
    out = subprocess.run(
        [sys.executable, "-m", "rebveal.cli", "call", "--config", str(call_cfg)],
        capture_output=True, text=True, env=env)
    assert (out.stdout + out.stderr).count("'pipeline.bogus_pipeline'") == 1


def test_the_reported_marker_only_silences_the_call_context(
        monkeypatch: pytest.MonkeyPatch) -> None:
    raw = {"samples": [{"name": "S1"}], "pipeline": {"bogus_pipeline": 1}}
    monkeypatch.setenv(CK.REPORTED_ENV, "1")
    assert CK.config_key_warnings(raw, context="call") == []
    assert len(CK.config_key_warnings(raw, context="run")) == 1
    monkeypatch.delenv(CK.REPORTED_ENV)
    assert len(CK.config_key_warnings(raw, context="call")) == 1


# --------------------------------------------------------------------------- #
# Diagnostics: the read-support note, and one load of the cohort pickle
# --------------------------------------------------------------------------- #

def _bam_pickle(out_dir: Path) -> Path:
    raw = {"S1": {0.1: {
        "BC_A": {"EBER1": {f"U{i}": 1 for i in range(4)}},
        "BC_B": {"EBER1": {"D0": 3, "D1": 1}},
    }}}
    path = out_dir / "rebveal_cell_genes.pkl"
    with open(path, "wb") as fh:
        pickle.dump(raw, fh, protocol=4)
    return path


def _read_support(out_dir: Path, cfg: dict) -> dict:
    out = R.write_run_diagnostics(str(out_dir), cfg, {})
    with open(out) as fh:
        return json.load(fh)["read_support"]


def test_the_read_support_note_states_the_default_without_recommending(
        tmp_path: Path) -> None:
    _bam_pickle(tmp_path)
    note = _read_support(tmp_path, {"samples": []})["note"]
    assert "recommend" not in note.lower()
    assert "pipeline.min_reads_per_umi=1" in note
    assert "The default is 1" in note
    assert "seen in a single read" in note
    assert "docs/read_support.md" in note


def test_the_read_support_note_reports_a_configured_floor(tmp_path: Path) -> None:
    _bam_pickle(tmp_path)
    cfg = {"samples": [], "pipeline": {"min_reads_per_umi": 2}}
    note = _read_support(tmp_path, cfg)["note"]
    assert "pipeline.min_reads_per_umi=2" in note
    assert "The default is 1" in note


def test_diagnostics_load_the_cohort_pickle_once(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    pkl = _bam_pickle(tmp_path)
    loads: list = []
    real_load = pickle.load

    def counting_load(fh, *args, **kwargs):
        loads.append(getattr(fh, "name", None))
        return real_load(fh, *args, **kwargs)

    monkeypatch.setattr(PC.pickle, "load", counting_load)
    rs = _read_support(tmp_path, {"samples": []})
    monkeypatch.undo()
    assert [str(p) for p in loads if p and Path(p) == pkl] == [str(pkl)]
    # Same numbers as the two path-based helpers give on their own.
    assert rs["by_threshold"] == {
        str(k): v for k, v in PC.read_support_sensitivity(pkl, current=1).items()}
    assert PC.carries_read_support(pkl) is True


def test_a_preloaded_pickle_gives_the_same_answers_as_a_path(tmp_path: Path) -> None:
    pkl = _bam_pickle(tmp_path)
    raw = PC.load_raw(pkl)
    assert PC.carries_read_support(pkl, raw=raw) == PC.carries_read_support(pkl)
    assert (PC.read_support_sensitivity(pkl, raw=raw)
            == PC.read_support_sensitivity(pkl))


# --------------------------------------------------------------------------- #
# STAR on Apple Silicon
# --------------------------------------------------------------------------- #

_HINT = ("the Homebrew arm64 STAR build cannot load annotated indexes; use an "
         "x86_64 STAR, see docs/install.md")


def _failing_star(monkeypatch: pytest.MonkeyPatch, system: str, machine: str) -> None:
    def boom(cmd, **kwargs):
        raise subprocess.CalledProcessError(109, cmd)

    monkeypatch.setattr(cli.subprocess, "run", boom)
    monkeypatch.setattr(cli.shutil, "which", lambda exe: f"/usr/bin/{exe}")
    monkeypatch.setattr(cli.platform, "system", lambda: system)
    monkeypatch.setattr(cli.platform, "machine", lambda: machine)


def _star_log(tmp_path: Path, text: str) -> Path:
    log = tmp_path / "Log.out"
    log.write_text(text)
    return log


_GENEINFO = ("EXITING because of *INPUT FILE* error: could not open input "
             "file /geneInfo.tab\n")


def test_arm64_star_failure_on_geneinfo_gets_a_hint(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _failing_star(monkeypatch, "Darwin", "arm64")
    with pytest.raises(click.ClickException) as err:
        cli._run_checked(["STAR", "--genomeDir", "idx"], "STARsolo alignment",
                         star_log=_star_log(tmp_path, _GENEINFO))
    assert "failed (exit 109)" in err.value.message
    assert err.value.message.count(_HINT) == 1


@pytest.mark.parametrize("system,machine,log_text", [
    ("Linux", "x86_64", _GENEINFO),
    ("Darwin", "x86_64", _GENEINFO),
    ("Linux", "aarch64", _GENEINFO),
    ("Darwin", "arm64", "EXITING because of fatal error 102\n"),
])
def test_other_star_failures_get_no_arm64_hint(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
        system: str, machine: str, log_text: str) -> None:
    _failing_star(monkeypatch, system, machine)
    with pytest.raises(click.ClickException) as err:
        cli._run_checked(["STAR"], "STARsolo alignment",
                         star_log=_star_log(tmp_path, log_text))
    assert "x86_64 STAR" not in err.value.message


def test_a_missing_star_log_does_not_mask_the_failure(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _failing_star(monkeypatch, "Darwin", "arm64")
    with pytest.raises(click.ClickException) as err:
        cli._run_checked(["STAR"], "STARsolo alignment",
                         star_log=tmp_path / "absent" / "Log.out")
    assert "failed (exit 109)" in err.value.message


def test_align_points_the_hint_at_its_own_star_log() -> None:
    """The hint is only as good as the log it reads: `align` must hand over
    the `Log.out` under its own `--outFileNamePrefix`."""
    src = Path(cli.__file__).read_text()
    assert 'star_log=out_path / "Log.out"' in src
