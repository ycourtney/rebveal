"""The documented smoke test must actually run.

`README.md` tells a new user their first command is:

    python examples/make_mini.py    # then follow examples/README.md

and calls it "the smoke test". It crashed on scipy >= 1.13.

`scipy.io.mmwrite` used to append `.mtx` to a target without an extension.
Modern scipy writes to exactly the name given, so `mmwrite(dir / "matrix")`
produces a file called `matrix`, and the following line -- which gzips
`matrix.mtx` -- raises FileNotFoundError.

Nothing caught it because no test ran the example. A tool whose selling point
is that anyone can run it on any PBMC dataset cannot have a broken first step.
"""

from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
MAKE_MINI = REPO / "examples" / "make_mini.py"


@pytest.mark.skipif(not MAKE_MINI.exists(), reason="example not present")
def test_make_mini_runs_and_writes_readable_matrices(tmp_path):
    # Into a scratch directory: generating over the tracked copy on every test
    # run is how `pytest` came to leave modified files in the working tree.
    mini = tmp_path / "mini"
    proc = subprocess.run(
        [sys.executable, str(MAKE_MINI), "--out", str(mini)],
        cwd=str(REPO), capture_output=True, text=True,
    )
    assert proc.returncode == 0, (
        f"examples/make_mini.py failed -- this is the README's documented first "
        f"command.\nstdout:\n{proc.stdout}\nstderr:\n{proc.stderr}"
    )

    # `filtered/` mimics CellRanger (gzipped); `solo/` mimics a STARsolo raw
    # dir (plain .mtx). The asymmetry is deliberate, so each is checked in the
    # form the loader will actually meet.
    filtered = mini / "filtered"
    assert filtered.is_dir(), "filtered/ not created"
    for name in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
        f = filtered / name
        assert f.exists(), f"filtered/{name} missing"
        with gzip.open(f, "rt") as handle:
            assert handle.readline(), f"filtered/{name} is empty"

    solo = mini / "solo"
    assert solo.is_dir(), "solo/ not created"
    assert (solo / "matrix.mtx").exists(), "solo/matrix.mtx missing"
    assert (solo / "matrix.mtx").read_text().startswith("%%MatrixMarket"), (
        "solo/matrix.mtx is not a Matrix Market file"
    )
    for name in ("features.tsv.gz", "barcodes.tsv.gz"):
        with gzip.open(solo / name, "rt") as handle:
            assert handle.readline(), f"solo/{name} is empty"

    # scipy's target and the gzip source must agree, or a bare `matrix` is left
    # behind and the real `.mtx` never appears. That is the original bug.
    for sub in ("filtered", "solo"):
        assert not (mini / sub / "matrix").exists(), (
            f"{sub}/matrix left behind; mmwrite target and gzip source disagree"
        )
    assert not (filtered / "matrix.mtx").exists(), "filtered/matrix.mtx not gzipped"


TRACKED = ("solo/matrix.mtx", "solo/features.tsv.gz", "solo/barcodes.tsv.gz",
           "filtered/matrix.mtx.gz", "filtered/features.tsv.gz",
           "filtered/barcodes.tsv.gz", "mini.yaml")


def _generate(out: Path) -> None:
    subprocess.run([sys.executable, str(MAKE_MINI), "--out", str(out)],
                   cwd=str(REPO), check=True, capture_output=True)


def _content(path: Path) -> bytes:
    return gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()


@pytest.mark.skipif(not MAKE_MINI.exists(), reason="example not present")
def test_make_mini_is_byte_for_byte_reproducible(tmp_path, monkeypatch):
    """Same bytes on every run, whatever the clock says and wherever it writes.

    `gzip.open` stamps the time and the file name into the header, so each run
    used to differ and regenerating dirtied five tracked files.
    """
    _generate(tmp_path / "a")
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1")
    import time
    time.sleep(1.1)  # gzip header time has 1 s resolution
    _generate(tmp_path / "b")
    for rel in TRACKED:
        assert (tmp_path / "a" / rel).read_bytes() == (tmp_path / "b" / rel).read_bytes(), rel
    for rel in TRACKED:
        if rel.endswith(".gz"):
            header = (tmp_path / "a" / rel).read_bytes()[:10]
            assert header[3] == 0, f"{rel}: gzip header carries a file name"
            assert header[4:8] == b"\x00\x00\x00\x00", f"{rel}: gzip header carries a time"


@pytest.mark.skipif(not MAKE_MINI.exists(), reason="example not present")
@pytest.mark.parametrize("rel", TRACKED)
def test_checked_in_fixture_is_what_make_mini_writes(tmp_path, rel):
    """The tracked copy must not drift from its generator. Compared after
    decompression, so a different zlib build cannot fail this."""
    _generate(tmp_path / "fresh")
    assert _content(REPO / "examples" / "mini" / rel) == _content(tmp_path / "fresh" / rel)
