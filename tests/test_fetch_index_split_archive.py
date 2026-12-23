"""`fetch-index` end to end against a record published as `.part-NN` pieces.

The pinned Zenodo record ships the ~27 GB index as
``GRCh38-EBV1complete.tar.gz.part-00`` .. ``part-06`` plus three small md5
files. There is no single ``GRCh38-EBV1complete.tar.gz`` entry, and the command
has to cope with that all the way to PROVENANCE.json, not just through the
download.

The record layout below mirrors the live record (same file names, same kinds of
sidecar files). The payload is a small synthetic tar.gz split into pieces and
served through a fake ``urlopen``, so the real download, resume, streaming
extraction and verification code runs with no network.
"""
from __future__ import annotations

import hashlib
import io
import json
import tarfile
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import pytest
from click.testing import CliRunner

from rebveal import _fetch_index as fi
from rebveal.cli import main

INDEX = "GRCh38-EBV1complete"
MEMBERS = {
    "SA": b"suffix-array" * 4000,
    "Genome": b"genome-bytes" * 3000,
    "chrName.txt": b"chr1\nV01555.2\n",
    "genomeParameters.txt": b"versionGenome\t2.7.4a\n",
}


def _md5(blob: bytes) -> str:
    return hashlib.md5(blob).hexdigest()


def _build_archive() -> bytes:
    """A tar.gz shaped like the published one: one top-level index directory."""
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        for name, body in MEMBERS.items():
            info = tarfile.TarInfo(f"{INDEX}/{name}")
            info.size = len(body)
            tar.addfile(info, io.BytesIO(body))
    return buf.getvalue()


class FakeZenodo:
    """Serves a split record through a stand-in for ``urllib.request.urlopen``."""

    def __init__(self, n_parts: int = 7) -> None:
        whole = _build_archive()
        step = -(-len(whole) // n_parts)
        self.whole = whole
        self.blobs: Dict[str, bytes] = {
            f"{INDEX}.tar.gz.part-{i:02d}": whole[i * step:(i + 1) * step]
            for i in range(n_parts)}
        parts_md5 = "".join(f"{_md5(b)}  {n}\n" for n, b in self.blobs.items())
        self.blobs.update({
            "parts.md5": parts_md5.encode(),
            f"{INDEX}.tar.gz.md5": f"{_md5(whole)}  {INDEX}.tar.gz\n".encode(),
            f"{INDEX}.md5": "".join(
                f"{_md5(body)}  {INDEX}/{name}\n"
                for name, body in MEMBERS.items()).encode(),
            "ebv_contigs.txt": b"V01555.2\n",
            "genomeParameters.txt": MEMBERS["genomeParameters.txt"],
        })
        self.requests: List[Tuple[str, str]] = []
        self.fail_after: Dict[str, int] = {}

    def record(self) -> Dict[str, fi.ZenodoFile]:
        return {n: fi.ZenodoFile(n, f"https://example.invalid/{n}", len(b), _md5(b))
                for n, b in self.blobs.items()}

    def urlopen(self, req, timeout: int = 0):  # noqa: ANN001 - mirrors urllib
        url = req.full_url if hasattr(req, "full_url") else req
        name = url.rsplit("/", 1)[-1]
        rng = req.get_header("Range") if hasattr(req, "get_header") else None
        self.requests.append((name, rng or ""))
        blob = self.blobs[name]
        start = int(rng.split("=")[1].rstrip("-")) if rng else 0
        return _Resp(blob[start:], 206 if rng else 200,
                     self.fail_after.pop(name, None))


class _Resp:
    def __init__(self, data: bytes, status: int, fail_after: "int | None") -> None:
        self._buf = io.BytesIO(data)
        self.status = status
        self._fail_after = fail_after

    def read(self, n: int = -1) -> bytes:
        if self._fail_after is not None:
            if self._buf.tell() >= self._fail_after:
                raise ConnectionResetError("connection dropped")
            n = min(n, self._fail_after) if n > 0 else self._fail_after
        return self._buf.read(n)

    def __enter__(self) -> "_Resp":
        return self

    def __exit__(self, *exc: object) -> bool:
        return False


@pytest.fixture()
def zenodo(monkeypatch: pytest.MonkeyPatch) -> FakeZenodo:
    fake = FakeZenodo()
    monkeypatch.setattr(fi, "fetch_record", lambda *a, **k: fake.record())
    monkeypatch.setattr(fi.urllib.request, "urlopen", fake.urlopen)
    monkeypatch.setattr(fi.time, "sleep", lambda s: None)
    return fake


def _part_files(out: Path) -> List[Path]:
    return sorted(out.glob("*.part-*"))


class TestSplitRecordEndToEnd:
    def test_command_finishes_and_writes_provenance(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        """The reported failure: KeyError on the whole-archive name, raised
        after download, unpack and verification had all succeeded."""
        result = CliRunner().invoke(main, ["fetch-index", "--out", str(tmp_path)])
        assert result.exit_code == 0, result.output
        assert result.exception is None

        idx = tmp_path / INDEX
        for name, body in MEMBERS.items():
            assert (idx / name).read_bytes() == body
        prov = json.loads((idx / "PROVENANCE.json").read_text())
        assert prov["archive_md5"] == _md5(zenodo.whole)
        assert prov["files_verified"] == len(MEMBERS)
        assert len(prov["archive_parts"]) == 7

    def test_success_message_names_a_flag_that_exists(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        result = CliRunner().invoke(main, ["fetch-index", "--out", str(tmp_path)])
        assert "--star-index" in result.output
        assert "align --index" not in result.output
        align_opts = {o for p in main.commands["align"].params for o in p.opts}
        assert "--star-index" in align_opts

    def test_nothing_but_the_index_is_left_behind(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        """No parts, no reassembled tar, no temp files without --keep-archive."""
        fi.fetch_index(tmp_path)
        assert _part_files(tmp_path) == []
        assert not (tmp_path / f"{INDEX}.tar.gz").exists()
        assert not list(tmp_path.glob("*.partial"))

    def test_no_reassembled_copy_is_ever_written(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        """Parts stream straight into the extractor. A second 27 GB copy of the
        archive is what pushed peak disk use past the documented figure."""
        seen: List[bool] = []
        real = fi.verify_unpacked

        def spy(root: Path, manifest: Path) -> int:
            seen.append((root / f"{INDEX}.tar.gz").exists())
            return real(root, manifest)

        monkeypatch.setattr(fi, "verify_unpacked", spy)
        fi.fetch_index(tmp_path)
        assert seen == [False]

    def test_keep_archive_keeps_the_parts(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        fi.fetch_index(tmp_path, keep_archive=True)
        assert len(_part_files(tmp_path)) == 7

    def test_progress_is_reported_per_file(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        """A multi-hour download that prints nothing looks hung."""
        result = CliRunner().invoke(main, ["fetch-index", "--out", str(tmp_path)])
        text = result.output
        for i in range(7):
            assert f"part-{i:02d}" in text
        assert "downloading" in text and "verified" in text
        assert "unpacking" in text

    def test_reassembled_stream_is_md5_checked(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        zenodo.blobs[f"{INDEX}.tar.gz.md5"] = f"{'0' * 32}  {INDEX}.tar.gz\n".encode()
        with pytest.raises(RuntimeError, match="md5 mismatch"):
            fi.fetch_index(tmp_path)
        assert not (tmp_path / INDEX / "PROVENANCE.json").exists()

    def test_a_gap_in_the_sequence_refuses(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        """part-00 + part-02 means a failed upload; joining around the gap makes
        a corrupt tar whose error names the wrong cause."""
        del zenodo.blobs[f"{INDEX}.tar.gz.part-03"]
        with pytest.raises(RuntimeError, match="refusing"):
            fi.fetch_index(tmp_path)


class TestResume:
    def test_verified_parts_are_not_downloaded_again(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        for i in range(3):
            name = f"{INDEX}.tar.gz.part-{i:02d}"
            (tmp_path / name).write_bytes(zenodo.blobs[name])
        fi.fetch_index(tmp_path)
        fetched = {n for n, _ in zenodo.requests}
        assert not fetched & {f"{INDEX}.tar.gz.part-{i:02d}" for i in range(3)}
        assert f"{INDEX}.tar.gz.part-03" in fetched

    def test_a_partial_download_continues_with_a_range_request(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        name = f"{INDEX}.tar.gz.part-02"
        blob = zenodo.blobs[name]
        fi._partial_path(tmp_path / name, zenodo.record()[name].md5).write_bytes(blob[:10])
        fi.fetch_index(tmp_path)
        assert (name, "bytes=10-") in zenodo.requests

    def test_a_dropped_connection_is_retried_from_where_it_stopped(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        name = f"{INDEX}.tar.gz.part-01"
        zenodo.fail_after[name] = 7
        fi.fetch_index(tmp_path)
        assert (name, "bytes=7-") in zenodo.requests
        assert (tmp_path / INDEX / "PROVENANCE.json").exists()

    def test_a_finished_index_is_not_fetched_twice(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        fi.fetch_index(tmp_path)
        zenodo.requests.clear()
        messages: List[str] = []
        fi.fetch_index(tmp_path, progress=messages.append)
        assert not any(".part-" in n for n, _ in zenodo.requests)
        assert any("already" in m for m in messages)

    def test_a_damaged_finished_index_is_fetched_again(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        fi.fetch_index(tmp_path)
        (tmp_path / INDEX / "SA").write_bytes(b"truncated")
        fi.fetch_index(tmp_path)
        assert (tmp_path / INDEX / "SA").read_bytes() == MEMBERS["SA"]


class TestDiskSpace:
    def test_stops_before_downloading_when_the_download_cannot_fit(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        usage: Callable[..., object] = lambda p: type(
            "U", (), {"free": 10, "total": 10, "used": 0})()
        monkeypatch.setattr(fi.shutil, "disk_usage", usage)
        with pytest.raises(RuntimeError, match="free"):
            fi.fetch_index(tmp_path)
        assert not any(".part-" in n for n, _ in zenodo.requests)


class TestMd5Reader:
    def test_reads_a_digest_from_an_md5sum_style_file(self, tmp_path: Path) -> None:
        p = tmp_path / "x.md5"
        p.write_text("d41d8cd98f00b204e9800998ecf8427e  GRCh38-EBV1complete.tar.gz\n")
        assert fi._read_single_md5(p) == "d41d8cd98f00b204e9800998ecf8427e"

    def test_returns_none_when_there_is_no_digest(self, tmp_path: Path) -> None:
        p = tmp_path / "x.md5"
        p.write_text("no checksum here\n")
        assert fi._read_single_md5(p) is None

    def test_missing_file_is_none_not_an_exception(self, tmp_path: Path) -> None:
        assert fi._read_single_md5(tmp_path / "absent.md5") is None
