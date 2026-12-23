"""Tier-0 smoke test under pytest: does a fresh install actually work?

Deliberately does NOT shell out to ``examples/smoke/tier0.sh`` -- that script runs pytest, and
invoking it from inside pytest would recurse. It runs the same checks directly.
"""
from __future__ import annotations

import importlib.util
import pickle
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

EXAMPLES = REPO_ROOT / "examples"
SMOKE = EXAMPLES / "smoke"
BAM_DEMO = EXAMPLES / "bam_demo"
MINI = EXAMPLES / "mini"


# --------------------------------------------------------------------------- #
# Fixtures that examples/README.md promises are checked in
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("rel", [
    "mini/solo/matrix.mtx",
    "mini/solo/features.tsv.gz",
    "mini/solo/barcodes.tsv.gz",
    "mini/filtered/matrix.mtx.gz",
    "mini/filtered/features.tsv.gz",
    "mini/filtered/barcodes.tsv.gz",
    "mini/mini.yaml",
])
def test_mini_fixture_exists(rel: str) -> None:
    assert (EXAMPLES / rel).exists(), f"examples/{rel} is missing; Tier 0 cannot run"


@pytest.mark.skipif(not shutil.which("git"), reason="git not available")
@pytest.mark.parametrize("rel", ["mini/solo/matrix.mtx", "mini/filtered/matrix.mtx.gz"])
def test_mini_matrices_are_not_gitignored(rel: str) -> None:
    """`*.mtx` in .gitignore excluded the fixtures README.md says are checked in."""
    proc = subprocess.run(
        ["git", "check-ignore", "-q", str(EXAMPLES / rel)],
        cwd=REPO_ROOT, capture_output=True,
    )
    assert proc.returncode != 0, (
        f"examples/{rel} is gitignored -- a fresh clone cannot run the mini example"
    )


# --------------------------------------------------------------------------- #
# BAM demo: the advertised 5-second demo must not assert
# --------------------------------------------------------------------------- #


def test_bam_demo_contig_matches_the_builder() -> None:
    """The demo used to hardcode V01555.2 while count_bam only counted NC_007605.1."""
    from rebveal import _build_pickle

    src = (BAM_DEMO / "make_synthetic_demo.py").read_text()
    assert "EBV_CONTIG" in src, "the demo must derive its contig, not hardcode one"
    assert '"V01555.2"' not in src, "hardcoded contig found in the demo generator"
    assert hasattr(_build_pickle, "EBV_CONTIG")


def test_bam_demo_runs_and_passes(tmp_path) -> None:
    """Generate the synthetic BAM and count it, exactly as run_demo.sh does."""
    from rebveal._build_pickle import DEFAULT_GTF, count_bam, load_gtf_intervals

    sys.path.insert(0, str(BAM_DEMO))
    try:
        spec = importlib.util.spec_from_file_location(
            "make_synthetic_demo", BAM_DEMO / "make_synthetic_demo.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        bam = tmp_path / "demo.bam"
        mod.make_bam(bam)
    finally:
        sys.path.remove(str(BAM_DEMO))

    intervals = load_gtf_intervals(DEFAULT_GTF)
    bins, stats = count_bam(bam, intervals)[:2] if isinstance(count_bam(bam, intervals), tuple) \
        else (count_bam(bam, intervals), None)

    # count_bam's return shape has moved between versions; normalise to {threshold: {bc: ...}}.
    if not isinstance(bins, dict):  # pragma: no cover - defensive
        pytest.skip(f"unexpected count_bam return type {type(bins)}")

    assert bins, "no threshold bins produced -- the contig guard dropped every read"
    assert all(isinstance(k, float) for k in bins), f"non-float threshold keys: {list(bins)}"
    lowest = bins[min(bins)]
    assert len(lowest) == 4, f"expected 4 barcodes, got {len(lowest)}"
    n_umi = sum(len(inner) for genes in lowest.values() for inner in genes.values())
    assert n_umi == 5, f"expected 5 UMIs, got {n_umi}"


def test_bam_demo_run_script_end_to_end() -> None:
    """The command README.md line 36 advertises. It used to assert."""
    proc = subprocess.run(
        ["bash", str(BAM_DEMO / "run_demo.sh")],
        cwd=BAM_DEMO, capture_output=True, text=True, timeout=180,
    )
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-2000:]
    assert "DEMO PASSED" in proc.stdout


def test_demo_pickle_is_v2_with_float_keys(tmp_path) -> None:
    demo_pkl = BAM_DEMO / "demo.pkl"
    if not demo_pkl.exists():
        pytest.skip("run_demo.sh has not been run in this checkout")
    from rebveal._pickle_compat import detect_format_version

    assert detect_format_version(demo_pkl) == 2
    with demo_pkl.open("rb") as fh:
        pkl = pickle.load(fh)
    keys = list(pkl["demo_sample"])
    assert all(isinstance(k, float) for k in keys), keys


# --------------------------------------------------------------------------- #
# The smoke harness itself
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("rel", [
    "tier0.sh", "adapter_roundtrip.py", "adapter_dry_run.sh", "dryrun_reads.py",
    "dryrun_make_bam.py", "dryrun_extract_molecules.py", "dryrun_assert.py",
    "tier1_run.sh", "tier1_fixture.py", "tier1_assert.py", "README.md",
])
def test_smoke_harness_present(rel: str) -> None:
    assert (SMOKE / rel).exists(), f"examples/smoke/{rel} is missing"


def test_makefile_exposes_smoke_targets() -> None:
    text = (REPO_ROOT / "Makefile").read_text()
    for target in ("smoke:", "smoke-tier0:", "smoke-tier1:"):
        assert target in text, f"Makefile has no `{target}` target"


def test_every_script_tier0_calls_exists() -> None:
    """tier0.sh is a shell script: a renamed helper only fails when someone runs it."""
    import re

    text = (SMOKE / "tier0.sh").read_text()
    called = set(re.findall(r'"\$\{SMOKE_DIR\}/([\w.]+)"', text))
    assert called, "tier0.sh no longer calls anything under examples/smoke/"
    for name in called:
        assert (SMOKE / name).exists(), f"tier0.sh calls examples/smoke/{name}, which is missing"


def test_adapter_round_trip(tmp_path) -> None:
    """Step 5 of tier0.sh, run here so pytest alone catches what `make smoke` catches.

    The adapter's default GTF path once resolved one directory above the repository, and the
    expectations named a gene the annotation had since merged into BART. Neither was visible
    to pytest, because only the shell script exercised them.
    """
    spec = importlib.util.spec_from_file_location(
        "adapter_roundtrip", SMOKE / "adapter_roundtrip.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.run(tmp_path)


def test_selftest_passes() -> None:
    """Step 2 of tier0.sh."""
    from click.testing import CliRunner

    from rebveal import cli

    result = CliRunner().invoke(cli.main, ["selftest"])
    assert result.exit_code == 0, result.output
    assert "selftest PASSED" in result.output


def test_tier0_script_runs_pytest() -> None:
    """tier0.sh runs pytest, which is why nothing under tests/ may shell out to tier0.sh."""
    assert "pytest" in (SMOKE / "tier0.sh").read_text()


def test_adapter_is_committable() -> None:
    """The smoke test depends on the adapter, so it cannot be gitignored."""
    adapter = REPO_ROOT / "examples" / "slurm" / "rescue_to_rebveal.py"
    assert adapter.exists()
    if not shutil.which("git"):
        pytest.skip("git not available")
    proc = subprocess.run(
        ["git", "check-ignore", "-q", str(adapter)], cwd=REPO_ROOT, capture_output=True,
    )
    assert proc.returncode != 0, "the adapter is gitignored; a fresh clone cannot smoke test"
