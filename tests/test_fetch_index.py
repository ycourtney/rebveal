"""`fetch-index` must fail loudly rather than hand back a bad index.

The whole value of fetching a packaged index is that the user does not build one
themselves -- and the mistake they would otherwise make (an EBV-only index) is
silent. So every failure mode here has to raise, never warn-and-continue:

  - a corrupted download
  - an unpacked file whose md5 does not match the shipped manifest
  - a missing member
  - a record that does not carry what we expect
  - an archive containing traversal paths

No network. Everything is exercised against locally built fixtures.
"""
from __future__ import annotations

import hashlib
import tarfile
from pathlib import Path

import pytest

from rebveal import _fetch_index as fi


def _md5(p: Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


@pytest.fixture()
def unpacked(tmp_path: Path) -> tuple[Path, Path]:
    """A fake unpacked index plus a matching manifest."""
    root = tmp_path / "root"
    idx = root / "GRCh38-EBV1complete"
    idx.mkdir(parents=True)
    for name, body in (("SA", b"suffix-array"), ("Genome", b"genome"),
                       ("chrName.txt", b"V01555.2\n")):
        (idx / name).write_bytes(body)
    manifest = tmp_path / "manifest.md5"
    manifest.write_text("".join(
        f"{_md5(idx / n)}  GRCh38-EBV1complete/{n}\n"
        for n in ("SA", "Genome", "chrName.txt")))
    return root, manifest


def test_verify_unpacked_accepts_an_intact_index(unpacked):
    root, manifest = unpacked
    assert fi.verify_unpacked(root, manifest) == 3


def test_verify_unpacked_rejects_a_corrupted_file(unpacked):
    root, manifest = unpacked
    # One byte changed. This is the failure that does NOT announce itself:
    # STAR loads a subtly wrong index and returns plausible numbers.
    (root / "GRCh38-EBV1complete" / "SA").write_bytes(b"suffix-arrayX")
    with pytest.raises(RuntimeError, match="corrupt"):
        fi.verify_unpacked(root, manifest)


def test_verify_unpacked_rejects_a_missing_file(unpacked):
    root, manifest = unpacked
    (root / "GRCh38-EBV1complete" / "Genome").unlink()
    with pytest.raises(RuntimeError, match="missing"):
        fi.verify_unpacked(root, manifest)


def test_download_verified_rejects_a_bad_checksum(tmp_path, monkeypatch):
    src = tmp_path / "payload.bin"
    src.write_bytes(b"the real bytes")

    class _Resp:
        def __init__(self, data): self._d = data
        def read(self, n=-1):
            d, self._d = self._d, b""
            return d
        def __enter__(self): return self
        def __exit__(self, *a): return False

    monkeypatch.setattr(fi.urllib.request, "urlopen",
                        lambda *a, **k: _Resp(b"the real bytes"))
    spec = fi.ZenodoFile("payload.bin", "https://example/x", 14, "0" * 32)
    dest = tmp_path / "out.bin"
    with pytest.raises(RuntimeError, match="md5 mismatch"):
        fi.download_verified(spec, dest)
    # The partial must not survive: a leftover file would be picked up as
    # "already present" on a re-run.
    assert not dest.exists()
    assert not fi._partial_path(dest).exists()


def test_download_skips_when_already_verified(tmp_path, monkeypatch):
    dest = tmp_path / "out.bin"
    dest.write_bytes(b"payload")
    spec = fi.ZenodoFile("out.bin", "https://example/x", 7, _md5(dest))

    def _boom(*a, **k):
        raise AssertionError("should not re-download an already-verified file")

    monkeypatch.setattr(fi.urllib.request, "urlopen", _boom)
    assert fi.download_verified(spec, dest) == dest


def test_fetch_record_raises_when_no_files(monkeypatch):
    class _Resp:
        def read(self): return b'{"files": []}'
        def __enter__(self): return self
        def __exit__(self, *a): return False

    monkeypatch.setattr(fi.urllib.request, "urlopen", lambda *a, **k: _Resp())
    with pytest.raises(RuntimeError, match="lists no files"):
        fi.fetch_record(1)


def test_fetch_index_refuses_a_record_missing_the_archive(tmp_path, monkeypatch):
    monkeypatch.setattr(fi, "fetch_record", lambda *a, **k: {
        "something_else.txt": fi.ZenodoFile("something_else.txt", "u", 1, "d")})
    with pytest.raises(RuntimeError, match="refusing to guess"):
        fi.fetch_index(tmp_path)


def test_unsafe_archive_member_is_refused(tmp_path, monkeypatch):
    """A tarball that writes outside its directory must not be extracted."""
    evil = tmp_path / "evil.tar.gz"
    payload = tmp_path / "x"
    payload.write_bytes(b"hi")
    with tarfile.open(evil, "w:gz") as tar:
        tar.add(payload, arcname="../escaped")
    manifest = tmp_path / "m.md5"
    manifest.write_text("")

    monkeypatch.setattr(fi, "fetch_record", lambda *a, **k: {
        "GRCh38-EBV1complete.tar.gz": fi.ZenodoFile("a", "u", 1, ""),
        "GRCh38-EBV1complete.md5": fi.ZenodoFile("b", "u", 1, "")})
    monkeypatch.setattr(fi, "download_verified",
                        lambda spec, dest, **k: evil if str(dest).endswith(".tar.gz")
                        else manifest)
    with pytest.raises(RuntimeError, match="unsafe archive member"):
        fi.fetch_index(tmp_path / "out")


def test_pinned_record_is_an_int():
    """A string here would silently build a wrong API URL."""
    assert isinstance(fi.ZENODO_RECORD, int)
