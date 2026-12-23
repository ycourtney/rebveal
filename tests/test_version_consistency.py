"""The package version must agree everywhere it is written.

`pyproject.toml` and `src/rebveal/_version.py` drifted apart during the 1.8.0
bump: the module said 1.8.0 while the package metadata still said 1.7.0. That
matters beyond tidiness here, because cluster job scripts gate on the version
before running -- `rebveal.__version__ >= 1.7.0` -- since 1.6.0's `extract`
reads a CellRanger BAM and physically cannot recover R1's cDNA. A stale
declared version means a job either refuses to run or, worse, runs believing it
has a capability it does not.

Tags are the other half. Tagging stopped at v1.6.0 while six more releases
shipped on branches, so `git describe` inside every provenance block resolved
against v1.6.0 and misattributed runs of 1.14.0 to a release eight versions
older. The tag tests below fail the build when that starts again.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pytest

import rebveal

REPO = Path(__file__).resolve().parents[1]


def _pyproject_version() -> str:
    text = (REPO / "pyproject.toml").read_text()
    m = re.search(r'^version\s*=\s*"([^"]+)"', text, re.M)
    assert m, "no version field in pyproject.toml"
    return m.group(1)


def test_pyproject_matches_package_version():
    assert _pyproject_version() == rebveal.__version__, (
        f"pyproject.toml says {_pyproject_version()} but rebveal.__version__ is "
        f"{rebveal.__version__}; cluster jobs gate on the version, so a drift "
        "here silently changes which runs are allowed to start")


def test_version_is_pep440_parseable():
    """A version a packaging tool cannot parse breaks install and the gate."""
    assert re.fullmatch(r"\d+\.\d+\.\d+([abrc].*|\.dev\d+|\.post\d+)?",
                        rebveal.__version__), rebveal.__version__


def test_version_is_at_least_the_r1_cdna_recovery_release():
    """1.7.0 is the first release whose `extract` recovers R1's cDNA from raw
    FASTQ. Anything below cannot do the job this package exists to do."""
    parts = tuple(int(x) for x in rebveal.__version__.split(".")[:3])
    assert parts >= (1, 7, 0), rebveal.__version__


# --------------------------------------------------------------------------
# Tags. A version that no tag names cannot be located in history afterwards.
# --------------------------------------------------------------------------

def _git(*args: str) -> subprocess.CompletedProcess:
    """Run a git command in the repo root, capturing output."""
    return subprocess.run(["git", "-C", str(REPO), *args],
                          capture_output=True, text=True, timeout=10)


def _in_git_checkout() -> bool:
    """Whether these tests are running inside a usable git checkout."""
    try:
        return _git("rev-parse", "--git-dir").returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


needs_git = pytest.mark.skipif(not _in_git_checkout(), reason="not a git checkout")


@needs_git
def test_tagged_commit_matches_declared_version():
    """If HEAD sits exactly on a vX.Y.Z tag, the package must claim that version.

    Only asserted on an exact tag; ordinary commits sit between releases and are
    not constrained.
    """
    described = _git("describe", "--tags", "--exact-match")
    if described.returncode != 0:
        pytest.skip("HEAD is not exactly at a tag")
    tag = described.stdout.strip()
    assert tag.lstrip("v") == rebveal.__version__, (
        f"HEAD is tagged {tag} but the package claims {rebveal.__version__}; "
        "a tag and its release must name the same version")


@needs_git
def test_every_release_commit_is_tagged():
    """Each `rebveal X.Y.Z: ...` release commit reachable from HEAD has a tag.

    This is the check that was missing. Releases 1.9.0 through 1.14.0 shipped as
    untagged commits, which is why `git describe` kept reporting v1.6.0 and why
    no result file on disk could be traced to the code that made it.
    """
    log = _git("log", "--format=%H %s", "HEAD")
    if log.returncode != 0:
        pytest.skip("git log unavailable")
    # A clone made without tags (`git clone --no-tags`, some CI checkouts) has
    # the release commits and none of their tags. That says nothing about the
    # repository, so it must not fail a stranger's test run.
    if not _git("tag", "--list", "v*").stdout.split():
        pytest.skip("this clone carries no release tags")

    release_re = re.compile(r"^([0-9a-f]+) rebveal (\d+\.\d+\.\d+):")
    untagged = []
    for line in log.stdout.splitlines():
        m = release_re.match(line)
        if not m:
            continue
        sha, version = m.group(1), m.group(2)
        tags = _git("tag", "--points-at", sha).stdout.split()
        if not any(t.lstrip("v") == version for t in tags):
            untagged.append(f"{sha[:7]} rebveal {version}")

    assert not untagged, (
        "release commits reachable from HEAD carry no matching tag:\n  "
        + "\n  ".join(untagged)
        + "\nTag them, or `git describe` will keep attributing runs to an "
          "older release.")
