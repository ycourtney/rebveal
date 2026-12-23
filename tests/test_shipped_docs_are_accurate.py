"""Shipped documentation must not contradict the code.

`docs/build_index.md` spent six releases telling readers that `rebveal align`
hardcodes `--soloStrand Unstranded`, never passes `--soloMultiMappers`, pins the
EBV contig to `NC_007605.1`, and defaults `--sjdb-overhang` to 90. All four were
fixed; the documentation was not. Someone auditing the tool read that list and
reported the defects back as current, which is exactly what it was telling them.

Stale docs are worse than absent docs: they carry the authority of the repo and
are the first thing a new user acts on. These checks are mechanical, so they
cannot rot the way prose does.

CITATION.cff has drifted from pyproject twice by its own comment's account
(1.3.0 while pyproject said 1.7.0, then 1.7.0 while pyproject said 1.13.2), so
it is pinned here rather than to a checklist.
"""
from __future__ import annotations

import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _pyproject_version() -> str:
    for line in (ROOT / "pyproject.toml").read_text().splitlines():
        m = re.match(r'^version\s*=\s*"([^"]+)"', line.strip())
        if m:
            return m.group(1)
    pytest.fail("no version in pyproject.toml")


def test_citation_version_matches_pyproject():
    """A citation file that names the wrong version misattributes the work."""
    want = _pyproject_version()
    cff = (ROOT / "CITATION.cff").read_text()
    m = re.search(r"^version:\s*(\S+)", cff, re.M)
    assert m, "CITATION.cff has no version field"
    assert m.group(1) == want, (
        f"CITATION.cff says {m.group(1)}, pyproject says {want}. "
        "These have drifted twice before; keep them in lockstep.")


def test_dunder_version_matches_pyproject():
    want = _pyproject_version()
    src = (ROOT / "src" / "rebveal" / "_version.py").read_text()
    m = re.search(r'__version__\s*=\s*"([^"]+)"', src)
    assert m and m.group(1) == want, (
        f"_version.py says {m.group(1) if m else None}, pyproject says {want}")


@pytest.mark.parametrize("doc", ["README.md", "docs/build_index.md"])
def test_docs_do_not_claim_the_old_sjdb_default(doc):
    """The default became 149. Docs saying 90 send users to a wrong index."""
    text = (ROOT / doc).read_text()
    for bad in ("--sjdb-overhang` default of 90",
                "--sjdb-overhang defaults to 90",
                "sjdb-overhang` defaults to 90"):
        assert bad not in text, f"{doc} still documents the old default: {bad!r}"


def test_docs_do_not_present_fixed_defects_as_current():
    """Each of these was a real defect and each is closed.

    Matching on the assertion rather than the topic: the closed-gaps section is
    allowed to DESCRIBE them, it just must not state them in the present tense.
    """
    text = (ROOT / "docs" / "build_index.md").read_text()
    stale = [
        "`rebveal align` hardcodes `--soloStrand Unstranded`.",
        "`rebveal align` does not pass `--soloMultiMappers,`",
        "**`rebveal align` does not pass `--soloMultiMappers,**",
        "hardcode the EBV contig as `NC_007605.1`.**",
        "**Nothing excludes or flags EBER**",
    ]
    found = [s for s in stale if s in text]
    assert not found, (
        "docs/build_index.md presents fixed defects as current: " + "; ".join(found))


def test_defaults_in_code_are_what_the_docs_promise():
    """The three STARsolo non-negotiables, read from the code itself."""
    cli = (ROOT / "src" / "rebveal" / "cli.py").read_text()
    assert 'DEFAULT_SOLO_STRAND: str = "Reverse"' in cli
    assert 'DEFAULT_SOLO_MULTIMAPPERS: tuple = ("Unique", "EM")' in cli
    assert "DEFAULT_SJDB_OVERHANG: int = 149" in cli


def test_eber_is_excluded_by_default():
    run = (ROOT / "src" / "rebveal" / "_run.py").read_text()
    assert 'DEFAULT_EBER_POLICY = "exclude"' in run
