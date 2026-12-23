"""`rebveal run` must fail on a bad path in seconds, not hours.

Without a preflight, a nonexistent FASTQ / index / whitelist surfaces hours
later as a `CalledProcessError` raised from inside a subprocess, with the real
cause buried in a STAR log. And a missing config key surfaced as
`KeyError: 'samples'` from 40 lines down.
"""
from __future__ import annotations

import pytest
from click.testing import CliRunner

from rebveal import cli
from rebveal._run import _require_config_keys, preflight_run_config


def _complete_cellranger(tmp_path, name="S1"):
    d = tmp_path / name
    (d / "filtered_feature_bc_matrix").mkdir(parents=True)
    return str(d)


def _complete_star_index(tmp_path, name="idx"):
    d = tmp_path / name
    d.mkdir()
    for f in ("SA", "Genome", "chrName.txt"):
        (d / f).write_text("stub\n")
    return str(d)


def _good_cfg(tmp_path):
    r1 = tmp_path / "raw_R1.fq.gz"; r1.write_text("x")
    r2 = tmp_path / "raw_R2.fq.gz"; r2.write_text("x")
    wl = tmp_path / "wl.txt"; wl.write_text("AAAA\n")
    return {
        "output_dir": str(tmp_path / "out"),
        # REQUIRED since library_prep landed: `resolve_library_prep` runs
        # before the preflight and raises without it, so a config omitting it
        # never reaches the checks these tests are actually about -- they'd
        # assert on the library_prep error message instead.
        "library_prep": "none",
        "star_index": _complete_star_index(tmp_path),
        "whitelist": str(wl),
        "samples": [{"name": "S1", "cellranger_dir": _complete_cellranger(tmp_path),
                     "r1": str(r1), "r2": str(r2)}],
        "pipeline": {"fdr_t3": 0.01},
    }


# --------------------------------------------------------------------------- #
# Named config errors, not KeyError
# --------------------------------------------------------------------------- #


def test_missing_samples_key_is_a_named_error():
    with pytest.raises(ValueError, match="'samples'"):
        _require_config_keys({"output_dir": "/tmp/x"})


def test_missing_output_dir_is_a_named_error():
    with pytest.raises(ValueError, match="'output_dir'"):
        _require_config_keys({"samples": [{"name": "S1", "cellranger_dir": "/tmp/x"}]})


def test_all_missing_keys_are_reported_at_once():
    with pytest.raises(ValueError) as exc:
        _require_config_keys({})
    assert "output_dir" in str(exc.value) and "samples" in str(exc.value)


def test_sample_missing_name_is_a_named_error():
    with pytest.raises(ValueError, match="samples\\[0\\] missing required key 'name'"):
        _require_config_keys({"output_dir": "/tmp/x",
                              "samples": [{"cellranger_dir": "/tmp/y"}]})


def test_run_pipeline_does_not_raise_bare_keyerror(tmp_path):
    from rebveal._run import run_pipeline
    with pytest.raises(ValueError):
        run_pipeline({"output_dir": str(tmp_path)})


# --------------------------------------------------------------------------- #
# Preflight: one clear message per problem
# --------------------------------------------------------------------------- #


def test_clean_config_has_no_problems_apart_from_missing_tools(
        tmp_path, monkeypatch, stub_missing_external_tools):
    # Preflight also RUNS `<tool> --version`, so a faked `which` is not enough
    # on a machine without the tools: the fixture supplies a runnable stand-in.
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: "/usr/bin/" + name)
    assert preflight_run_config(_good_cfg(tmp_path)) == []


def test_missing_star_and_samtools_each_get_their_own_message(tmp_path, monkeypatch):
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: None)
    problems = preflight_run_config(_good_cfg(tmp_path))
    assert sum("STAR is not on PATH" in p for p in problems) == 1
    assert sum("samtools is not on PATH" in p for p in problems) == 1


def test_missing_fastqs_are_reported_per_sample(tmp_path, monkeypatch):
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: "/usr/bin/" + name)
    cfg = _good_cfg(tmp_path)
    cfg["samples"][0]["r1"] = str(tmp_path / "nope_R1.fq.gz")
    problems = preflight_run_config(cfg)
    assert any("S1: r1 does not exist" in p for p in problems)
    assert not any("r2" in p for p in problems), "r2 is fine and must not be flagged"


def test_unset_fastq_is_distinguished_from_a_missing_one(tmp_path, monkeypatch):
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: "/usr/bin/" + name)
    cfg = _good_cfg(tmp_path)
    del cfg["samples"][0]["r2"]
    assert any("S1: r2 is not set" in p for p in preflight_run_config(cfg))


def test_missing_star_index_and_whitelist_are_reported(tmp_path, monkeypatch):
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: "/usr/bin/" + name)
    cfg = _good_cfg(tmp_path)
    cfg["star_index"] = str(tmp_path / "nope_idx")
    cfg["whitelist"] = str(tmp_path / "nope_wl.txt")
    problems = preflight_run_config(cfg)
    assert any("star_index" in p and "does not exist" in p for p in problems)
    assert any("whitelist" in p and "does not exist" in p for p in problems)


def test_incomplete_star_index_is_caught(tmp_path, monkeypatch):
    """A directory that exists but holds no SA/Genome is not an index; STAR
    would fail hours later with 'genomeDir does not exist'."""
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: "/usr/bin/" + name)
    cfg = _good_cfg(tmp_path)
    empty = tmp_path / "empty_idx"; empty.mkdir()
    cfg["star_index"] = str(empty)
    assert any("not a complete STAR index" in p for p in preflight_run_config(cfg))


def test_cellranger_dir_pointing_at_the_parent_run_dir_is_caught(tmp_path, monkeypatch):
    """The documented footgun: `cellranger_dir` must be the outs/-equivalent
    directory itself, not a parent that merely holds an `outs/`."""
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: "/usr/bin/" + name)
    cfg = _good_cfg(tmp_path)
    parent = tmp_path / "run_dir"; (parent / "outs").mkdir(parents=True)
    cfg["samples"][0]["cellranger_dir"] = str(parent)
    assert any("filtered_feature_bc_matrix" in p for p in preflight_run_config(cfg))


def test_preflight_surfaces_a_bad_metadata_vocabulary(tmp_path, monkeypatch):
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: "/usr/bin/" + name)
    cfg = _good_cfg(tmp_path)
    md = tmp_path / "md.csv"
    md.write_text("cell,celltype\nS1_AAAA,cluster_0\n")
    cfg["metadata"] = str(md)
    assert any("does not recognise" in p for p in preflight_run_config(cfg))


def test_preflight_reports_every_problem_at_once(tmp_path, monkeypatch):
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: None)
    cfg = _good_cfg(tmp_path)
    cfg["star_index"] = str(tmp_path / "nope")
    cfg["whitelist"] = str(tmp_path / "nope.txt")
    cfg["samples"][0]["r1"] = str(tmp_path / "nope_R1")
    cfg["samples"][0]["r2"] = str(tmp_path / "nope_R2")
    assert len(preflight_run_config(cfg)) >= 6


# --------------------------------------------------------------------------- #
# The CLI surfaces it as ONE message, not a traceback
# --------------------------------------------------------------------------- #


def _write_yaml(tmp_path, cfg) -> str:
    import yaml
    path = tmp_path / "study.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return str(path)


def test_rebveal_run_fails_preflight_with_one_clean_message(tmp_path, monkeypatch):
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: "/usr/bin/" + name)
    cfg = _good_cfg(tmp_path)
    cfg["samples"][0]["r1"] = str(tmp_path / "does_not_exist_R1.fq.gz")

    result = CliRunner().invoke(cli.main, ["run", "--config", _write_yaml(tmp_path, cfg)])

    assert result.exit_code != 0
    assert "preflight found" in result.output
    assert "r1 does not exist" in result.output
    assert "Traceback" not in result.output


def test_rebveal_run_reports_a_bad_config_key_in_one_line(tmp_path):
    # `library_prep` is declared so the config gets PAST that check and this
    # test still exercises what it is named for: a missing `samples` key
    # reported as one clean line. Without it, `resolve_library_prep` raises
    # first and the assertion below would be checking the wrong error.
    result = CliRunner().invoke(
        cli.main, ["run", "--config",
                   _write_yaml(tmp_path, {"output_dir": "x", "library_prep": "none"})])
    assert result.exit_code != 0
    assert "samples" in result.output
    assert "Traceback" not in result.output
    assert "KeyError" not in result.output


def test_skip_preflight_flag_exists():
    result = CliRunner().invoke(cli.main, ["run", "--help"])
    assert result.exit_code == 0
    assert "--skip-preflight" in result.output


# --------------------------------------------------------------------------- #
# A new user's first mistakes must read as one line, not a traceback
# --------------------------------------------------------------------------- #

def _run_cli(config_text, tmp_path):
    from click.testing import CliRunner
    from rebveal import cli
    cfg = tmp_path / "study.yaml"
    cfg.write_text(config_text)
    return CliRunner().invoke(cli.main, ["run", "--config", str(cfg)])


def test_malformed_yaml_is_one_line_not_a_parser_traceback(tmp_path):
    result = _run_cli("output_dir: [unclosed\n", tmp_path)
    assert result.exit_code == 1
    assert "not valid YAML" in result.output
    assert isinstance(result.exception, SystemExit), repr(result.exception)


def test_non_mapping_config_is_a_named_error(tmp_path):
    result = _run_cli("- a\n- b\n", tmp_path)
    assert result.exit_code == 1
    assert "must be a YAML mapping" in result.output
    assert isinstance(result.exception, SystemExit), repr(result.exception)


def test_missing_key_error_names_the_file_once(tmp_path):
    result = _run_cli("library_prep: none\n", tmp_path)
    assert result.exit_code == 1
    assert result.output.count("study.yaml:") == 1, result.output


def test_missing_tool_and_index_messages_say_what_to_do(tmp_path, monkeypatch):
    monkeypatch.setattr("rebveal._run.shutil.which", lambda name: None)
    cfg = _good_cfg(tmp_path)
    cfg["star_index"] = str(tmp_path / "no_index")
    problems = preflight_run_config(cfg)
    star = next(p for p in problems if p.startswith("STAR is not on PATH"))
    assert "star>=2.7.11b" in star
    index = next(p for p in problems if p.startswith("star_index:"))
    assert "rebveal fetch-index" in index
