"""Shared fixtures for the rebveal test suite.

Most of the suite needs nothing beyond the Python dependencies. A handful of
tests drive `rebveal align` / `rebveal build-index` with `subprocess.run`
replaced by a recorder, to check the command line that WOULD be handed to
STAR or samtools. Those commands refuse to start when the tool is missing
from PATH, so on a machine without STAR the tests failed before reaching the
thing they check. `stub_missing_external_tools` closes that gap without
touching a machine that has the real tools.
"""
from __future__ import annotations

import os
import shutil
import stat
from pathlib import Path
from typing import Dict

import pytest

#: Version line each stub prints for `--version`, recent enough to draw no
#: "older than tested" warning.
_STUB_VERSION: Dict[str, str] = {
    "STAR": "2.7.11b",
    "samtools": "samtools 1.21",
}

_STUB_SCRIPT = """#!/bin/sh
# Test stand-in written by tests/conftest.py. It answers the version probe
# and refuses everything else, so no test can mistake it for the real tool.
if [ "$1" = "--version" ]; then
    echo "{version}"
    exit 0
fi
echo "{tool}: test stub, cannot run real work" >&2
exit 127
"""


def _write_stub(bin_dir: Path, tool: str) -> None:
    path = bin_dir / tool
    path.write_text(_STUB_SCRIPT.format(tool=tool, version=_STUB_VERSION[tool]))
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


@pytest.fixture
def stub_missing_external_tools(tmp_path_factory, monkeypatch) -> Dict[str, bool]:
    """Put a stand-in on PATH for each of STAR / samtools that is absent.

    For tests that inspect a constructed command and never execute it. A tool
    that is really installed is left alone, so the suite behaves identically
    on a fully provisioned machine. The stand-in only answers `--version`;
    any other invocation exits 127.

    Returns:
        ``{tool: True}`` for each tool that was stubbed, ``False`` for each
        real one, so a test can tell which it got.
    """
    stubbed = {tool: shutil.which(tool) is None for tool in _STUB_VERSION}
    if any(stubbed.values()):
        bin_dir = tmp_path_factory.mktemp("stub_tools")
        for tool, missing in stubbed.items():
            if missing:
                _write_stub(bin_dir, tool)
        monkeypatch.setenv(
            "PATH", str(bin_dir) + os.pathsep + os.environ.get("PATH", ""))
    return stubbed


# --------------------------------------------------------------------------- #
# Separately distributed primer panels
# --------------------------------------------------------------------------- #
#: Panels that are not part of the public package (see
#: `rebveal._enriched.SEPARATELY_DISTRIBUTED`). A checkout that has them
#: in-tree runs every test; one that does not skips the tests marked
#: `requires_private_panels`.
_PRIMERS = (Path(__file__).resolve().parent.parent
            / "src" / "rebveal" / "reference" / "primers")
_PRIVATE_PANEL_FILES = (
    _PRIMERS / "v2.yaml",
    _PRIMERS / "latency16.yaml",
    _PRIMERS / "nc007605" / "v2.yaml",
    _PRIMERS / "nc007605" / "v2.1.yaml",
    _PRIMERS / "nc007605" / "v2.2_insilico_v20seq.yaml",
    _PRIMERS / "nc007605" / "v2.2_physical.yaml",
    _PRIMERS / "nc007605" / "v2.3.yaml",
)
PRIVATE_PANELS_PRESENT: bool = all(p.is_file() for p in _PRIVATE_PANEL_FILES)

PRIVATE_PANELS_SKIP_REASON: str = (
    "needs the v2 / v2.2 / latency16 primer panel files, which are not "
    "distributed with the public package (available from the author on "
    "request)"
)


def pytest_configure(config: pytest.Config) -> None:
    config.addinivalue_line(
        "markers",
        "requires_private_panels: the test loads a primer panel that is "
        "distributed separately from the public package; skipped when the "
        "panel files are not in the source tree.",
    )


def pytest_collection_modifyitems(config: pytest.Config, items: list) -> None:
    if PRIVATE_PANELS_PRESENT:
        return
    skip = pytest.mark.skip(reason=PRIVATE_PANELS_SKIP_REASON)
    for item in items:
        if "requires_private_panels" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(autouse=True)
def _no_ambient_panel_dir(monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep the developer's own REBVEAL_PANEL_DIR out of every test.

    A test that wants an external panel directory sets one itself. Without
    this, a shell that exports the variable would change which panel files
    the suite sees. Setting it through monkeypatch also restores it after a
    test whose code under test writes it (`panel_dir:` in a config does).
    """
    monkeypatch.setenv("REBVEAL_PANEL_DIR", "")
    monkeypatch.delenv("REBVEAL_PANEL_DIR")
