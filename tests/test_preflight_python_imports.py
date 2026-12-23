"""Installed is not the same as importable.

A venv on a cluster can hold numpy while a shared library numpy links against
is missing on that particular node. Observed on a shared cluster with rebveal 1.17.2: 7 of
17 array tasks finished extract, STAR and the pickle build, then died at the
cell-annotation step on `ImportError: libgfortran.so.3`. The 2 tasks that
finished had landed on the one node that carried the library. Every stage
`rebveal run` reaches late imports its heavy modules lazily, so nothing before
that point had tried.
"""

import shutil

import pytest

from rebveal import _resources, _run

BASE = {
    "output_dir": "/tmp/out",
    "star_index": "/tmp",
    "whitelist": __file__,
    "library_prep": "none",
    "samples": [{"name": "S1", "r1": "/nope/a.fq.gz", "r2": "/nope/b.fq.gz",
                 "cellranger_dir": "/nope/outs"}],
}


class _ToolOk:
    returncode = 0
    stderr = ""
    stdout = ""


def _broken_numpy(name: str):
    if name.split(".")[0] in ("numpy", "scipy"):
        raise ImportError("libgfortran.so.3: cannot open shared object file: "
                          "No such file or directory")
    return object()


def test_every_module_the_run_imports_late_loads_on_this_install():
    assert _resources.check_python_imports() == []


def test_a_module_that_cannot_load_is_reported_with_its_own_error():
    problems = _resources.check_python_imports(importer=_broken_numpy)
    assert problems, "a numpy that cannot load must not pass"
    assert any("numpy" in p and "libgfortran.so.3" in p for p in problems)


def test_one_broken_module_does_not_hide_the_working_ones():
    problems = _resources.check_python_imports(importer=_broken_numpy)
    assert not any("pysam" in p for p in problems)


def test_the_probe_covers_the_step_that_actually_crashed():
    """`_annotate_cells` does `from scipy.io import mmread`; a probe that only
    imports top-level `scipy` can pass while that submodule cannot load."""
    assert "scipy.io" in _resources.RUNTIME_MODULES
    assert "numpy" in _resources.RUNTIME_MODULES


def test_run_preflight_refuses_before_any_stage_starts(monkeypatch):
    monkeypatch.setattr(shutil, "which", lambda t: "/usr/bin/" + t)
    monkeypatch.setattr(_run.subprocess, "run", lambda *a, **k: _ToolOk())
    monkeypatch.setattr(_resources.importlib, "import_module", _broken_numpy)
    problems = _run.preflight_run_config(dict(BASE))
    assert any("libgfortran.so.3" in p for p in problems), problems


def test_selftest_fails_on_an_install_that_cannot_import(monkeypatch):
    from click.testing import CliRunner

    from rebveal.cli import main

    monkeypatch.setattr(_resources.importlib, "import_module", _broken_numpy)
    result = CliRunner().invoke(main, ["selftest"])
    assert result.exit_code != 0
    assert "[FAIL]" in result.output
    assert "libgfortran.so.3" in result.output


@pytest.mark.parametrize("module", ["numpy", "scipy.io", "matplotlib.pyplot", "pysam"])
def test_the_message_says_which_node_and_what_to_do(module):
    def only(name: str):
        if name == module:
            raise ImportError("boom")
        return object()

    (problem,) = _resources.check_python_imports(importer=only)
    assert module in problem and "boom" in problem
    assert "node" in problem
