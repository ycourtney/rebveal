"""`fetch-index` failure handling: keep what was downloaded, never fake success.

Each test here is a way a 27 GB download can go wrong on a real network or a
real disk. The rules they pin down:

  - a short transfer keeps its partial file, so a re-run resumes it
  - only a full-size file with the wrong md5 is thrown away
  - a missing checksum or an empty manifest is a failure, never "verified"
  - an index whose unpack was interrupted cannot look finished
  - the command stops before downloading when the disk cannot hold the result
  - errors reach the user as one line with a next step, not a traceback

No network and no real sleeping: the record is served by the fake from the
split-archive tests.
"""
from __future__ import annotations

import email.message
import errno
import hashlib
import io
import json
import tarfile
import urllib.error
from pathlib import Path
from typing import Callable, List, Optional

import pytest
from click.testing import CliRunner

from rebveal import _fetch_index as fi
from rebveal import _run
from rebveal.cli import main
from tests.test_fetch_index_split_archive import INDEX, MEMBERS, FakeZenodo
from tests.test_safety_preflight import _good_cfg

DATA = b"x" * 1000


def _spec(name: str = "p.part-00", data: bytes = DATA,
          md5: Optional[str] = None) -> fi.ZenodoFile:
    digest = hashlib.md5(data).hexdigest() if md5 is None else md5
    return fi.ZenodoFile(name, f"https://example.invalid/{name}", len(data), digest)


def _http_error(code: int, retry_after: Optional[str] = None) -> urllib.error.HTTPError:
    headers = email.message.Message()
    if retry_after is not None:
        headers["Retry-After"] = retry_after
    return urllib.error.HTTPError("https://example.invalid/x", code, "nope",
                                  headers, io.BytesIO(b""))


@pytest.fixture()
def naps(monkeypatch: pytest.MonkeyPatch) -> List[float]:
    """Record every wait instead of sleeping."""
    waits: List[float] = []
    monkeypatch.setattr(fi, "_sleep", waits.append)
    return waits


@pytest.fixture()
def zenodo(monkeypatch: pytest.MonkeyPatch, naps: List[float]) -> FakeZenodo:
    fake = FakeZenodo()
    monkeypatch.setattr(fi, "fetch_record", lambda *a, **k: fake.record())
    monkeypatch.setattr(fi.urllib.request, "urlopen", fake.urlopen)
    return fake


def _free(monkeypatch: pytest.MonkeyPatch, n_bytes: int) -> None:
    usage: Callable[..., object] = lambda p: type(
        "U", (), {"free": n_bytes, "total": n_bytes, "used": 0})()
    monkeypatch.setattr(fi.shutil, "disk_usage", usage)


class TestShortTransfer:
    """C1: the server closes early without an error, on every attempt."""

    @pytest.fixture()
    def short(self, monkeypatch: pytest.MonkeyPatch, naps: List[float]) -> None:
        def transfer(spec, tmp, timeout, progress):
            have = tmp.stat().st_size if tmp.exists() else 0
            with open(tmp, "ab") as out:
                out.write(DATA[have:have + 100])
        monkeypatch.setattr(fi, "_transfer", transfer)

    def test_an_incomplete_download_keeps_its_partial(
            self, short: None, tmp_path: Path) -> None:
        spec = _spec()
        dest = tmp_path / spec.name
        with pytest.raises(RuntimeError, match="incomplete") as err:
            fi.download_verified(spec, dest)
        assert "resume" in str(err.value)
        assert "md5" not in str(err.value)
        partial = fi._partial_path(dest, spec.md5)
        assert partial.stat().st_size == 100 * fi._ATTEMPTS
        assert not dest.exists()

    def test_the_next_run_picks_up_where_it_stopped(
            self, short: None, tmp_path: Path) -> None:
        spec = _spec()
        dest = tmp_path / spec.name
        with pytest.raises(RuntimeError, match="incomplete"):
            fi.download_verified(spec, dest)
        assert fi.download_verified(spec, dest) == dest
        assert dest.read_bytes() == DATA

    def test_a_full_size_file_with_the_wrong_md5_is_removed(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
            naps: List[float]) -> None:
        spec = _spec(md5="0" * 32)
        dest = tmp_path / spec.name
        monkeypatch.setattr(
            fi, "_transfer",
            lambda spec, tmp, timeout, progress: tmp.write_bytes(DATA))
        with pytest.raises(RuntimeError, match="md5 mismatch"):
            fi.download_verified(spec, dest)
        assert not list(tmp_path.glob("*.partial"))


class TestPartialNaming:
    """C3: a partial belongs to one release of a file."""

    def test_the_partial_name_carries_the_md5_prefix(self, tmp_path: Path) -> None:
        path = fi._partial_path(tmp_path / "a.part-00", "0123456789abcdef" * 2)
        assert path.name == "a.part-00.01234567.partial"

    def test_a_partial_from_another_release_is_not_resumed(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        name = f"{INDEX}.tar.gz.part-02"
        stale = fi._partial_path(tmp_path / name, "f" * 32)
        stale.write_bytes(b"old release bytes")
        fi.fetch_index(tmp_path)
        assert (name, "") in zenodo.requests
        assert not any(rng for n, rng in zenodo.requests if n == name)
        assert not stale.exists()


class TestNothingUnverifiedPasses:
    """C3: no checksum means no verification, and that is a failure."""

    def test_an_empty_checksum_is_refused(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        def boom(*a: object, **k: object) -> None:
            raise AssertionError("must not download what cannot be verified")
        monkeypatch.setattr(fi.urllib.request, "urlopen", boom)
        with pytest.raises(RuntimeError, match="no md5"):
            fi.download_verified(_spec(md5=""), tmp_path / "p.part-00")

    def test_an_empty_manifest_is_refused(self, tmp_path: Path) -> None:
        manifest = tmp_path / "m.md5"
        manifest.write_text("\n\n")
        with pytest.raises(RuntimeError, match="lists no files"):
            fi.verify_unpacked(tmp_path, manifest)

    def test_a_malformed_manifest_line_is_refused(self, tmp_path: Path) -> None:
        manifest = tmp_path / "m.md5"
        manifest.write_text("not-a-digest\n")
        with pytest.raises(RuntimeError, match="not in md5sum format"):
            fi.verify_unpacked(tmp_path, manifest)

    def test_an_archive_checksum_file_without_a_digest_is_refused(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        zenodo.blobs[f"{INDEX}.tar.gz.md5"] = b"no checksum here\n"
        with pytest.raises(RuntimeError, match="holds no md5"):
            fi.fetch_index(tmp_path)
        assert not (tmp_path / INDEX / "PROVENANCE.json").exists()


class TestRetryAfter:
    """C3: back off when the server says so, within a cap."""

    def _serve(self, monkeypatch: pytest.MonkeyPatch, outcomes: list) -> List[str]:
        calls: List[str] = []

        def urlopen(req, timeout: int = 0):
            calls.append(getattr(req, "full_url", req))
            outcome = outcomes.pop(0)
            if isinstance(outcome, Exception):
                raise outcome
            return outcome
        monkeypatch.setattr(fi.urllib.request, "urlopen", urlopen)
        return calls

    def _record_body(self) -> io.BytesIO:
        return io.BytesIO(json.dumps({"files": [{
            "key": "a.txt", "size": 1, "checksum": "md5:" + "a" * 32,
            "links": {"self": "https://example.invalid/a.txt"}}]}).encode())

    def test_record_lookup_retries_on_429_and_honours_retry_after(
            self, monkeypatch: pytest.MonkeyPatch, naps: List[float]) -> None:
        calls = self._serve(monkeypatch, [
            _http_error(429, "7"), _http_error(503), self._record_body()])
        files = fi.fetch_record(1)
        assert list(files) == ["a.txt"]
        assert len(calls) == 3
        assert naps[0] == 7

    def test_retry_after_is_capped(
            self, monkeypatch: pytest.MonkeyPatch, naps: List[float]) -> None:
        self._serve(monkeypatch, [_http_error(429, "86400"), self._record_body()])
        fi.fetch_record(1)
        assert naps == [fi._MAX_WAIT]

    def test_record_lookup_does_not_retry_a_404(
            self, monkeypatch: pytest.MonkeyPatch, naps: List[float]) -> None:
        calls = self._serve(monkeypatch, [_http_error(404)])
        with pytest.raises(RuntimeError, match="could not read Zenodo record"):
            fi.fetch_record(1)
        assert len(calls) == 1 and naps == []

    def test_record_lookup_gives_up_after_the_attempts(
            self, monkeypatch: pytest.MonkeyPatch, naps: List[float]) -> None:
        self._serve(monkeypatch, [_http_error(503)] * fi._ATTEMPTS)
        with pytest.raises(RuntimeError, match="could not read Zenodo record"):
            fi.fetch_record(1)
        assert len(naps) == fi._ATTEMPTS - 1

    def test_part_download_honours_retry_after(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch, naps: List[float]) -> None:
        name = f"{INDEX}.tar.gz.part-01"
        real = zenodo.urlopen
        pending = [_http_error(429, "33")]

        def urlopen(req, timeout: int = 0):
            if req.full_url.endswith(name) and pending:
                raise pending.pop()
            return real(req, timeout)
        monkeypatch.setattr(fi.urllib.request, "urlopen", urlopen)
        fi.fetch_index(tmp_path)
        assert 33 in naps
        assert (tmp_path / INDEX / "PROVENANCE.json").exists()


class TestInterruptedUnpack:
    """C2: an index whose re-extraction died must not look finished."""

    def test_the_old_stamp_is_gone_before_unpacking_starts(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        fi.fetch_index(tmp_path, keep_archive=True)
        stamp = tmp_path / INDEX / "PROVENANCE.json"
        (tmp_path / INDEX / "SA").write_bytes(b"damaged")
        seen: List[bool] = []

        def dies(tar, out_dir, progress):
            seen.append(stamp.exists())
            raise OSError(errno.ENOSPC, "No space left on device")
        monkeypatch.setattr(fi, "_unpack", dies)
        with pytest.raises(OSError):
            fi.fetch_index(tmp_path, keep_archive=True)
        assert seen == [False]
        assert not stamp.exists()

    def test_hint_for_an_index_that_never_finished(
            self, zenodo: FakeZenodo, tmp_path: Path) -> None:
        fi.fetch_index(tmp_path)
        idx = tmp_path / INDEX
        assert fi.incomplete_fetch_hint(idx) is None
        (idx / "PROVENANCE.json").unlink()
        hint = fi.incomplete_fetch_hint(idx)
        assert hint is not None
        assert "index download did not finish" in hint
        assert f"rebveal fetch-index --out {tmp_path}" in hint

    def test_no_hint_for_a_hand_built_index(self, tmp_path: Path) -> None:
        idx = tmp_path / "my_index"
        idx.mkdir()
        (idx / "SA").write_bytes(b"x")
        assert fi.incomplete_fetch_hint(idx) is None
        assert fi.incomplete_fetch_hint(tmp_path / "absent") is None

    def test_preflight_reports_an_unfinished_fetch(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        fi.fetch_index(tmp_path)
        idx = tmp_path / INDEX
        (tmp_path / "cfg").mkdir()
        monkeypatch.setattr(_run, "check_tool", lambda tool, why: None)
        monkeypatch.setattr(_run, "check_python_imports", lambda: [])
        cfg = _good_cfg(tmp_path / "cfg")
        cfg["star_index"] = str(idx)
        assert _run.preflight_run_config(dict(cfg)) == []
        (idx / "PROVENANCE.json").unlink()
        with pytest.warns(UserWarning, match="index download did not finish"):
            after = _run.preflight_run_config(dict(cfg))
        # A warning, not a problem: a hand-unpacked index looks the same.
        assert after == []


class TestDiskSpace:
    """C4: stop unless the download still to come AND the unpacked index fit."""

    def _need(self, zenodo: FakeZenodo) -> int:
        total = sum(len(b) for n, b in zenodo.blobs.items() if ".part-" in n)
        return int(total + total * fi._UNPACK_RATIO)

    def test_stops_when_only_the_download_would_fit(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        total = sum(len(b) for n, b in zenodo.blobs.items() if ".part-" in n)
        _free(monkeypatch, total + 1)
        with pytest.raises(RuntimeError, match="--skip-space-check"):
            fi.fetch_index(tmp_path)
        assert not any(".part-" in n for n, _ in zenodo.requests)

    def test_proceeds_when_both_fit(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        _free(monkeypatch, self._need(zenodo) + 1)
        fi.fetch_index(tmp_path)
        assert (tmp_path / INDEX / "PROVENANCE.json").exists()

    def test_skip_space_check_goes_ahead_with_a_warning(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        _free(monkeypatch, 10)
        messages: List[str] = []
        fi.fetch_index(tmp_path, skip_space_check=True, progress=messages.append)
        assert any(m.startswith("WARNING") and "free" in m for m in messages)
        assert (tmp_path / INDEX / "PROVENANCE.json").exists()

    def test_bytes_already_unpacked_are_not_counted_twice(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        """A re-run over a damaged index overwrites it in place."""
        fi.fetch_index(tmp_path, keep_archive=True)
        (tmp_path / INDEX / "chrName.txt").write_bytes(b"damaged")
        _free(monkeypatch, 1)
        fi.fetch_index(tmp_path, keep_archive=True)
        assert (tmp_path / INDEX / "chrName.txt").read_bytes() == MEMBERS["chrName.txt"]

    def test_cli_flag_reaches_the_check(
            self, zenodo: FakeZenodo, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        _free(monkeypatch, 10)
        runner = CliRunner()
        stopped = runner.invoke(main, ["fetch-index", "--out", str(tmp_path)])
        assert stopped.exit_code != 0
        assert "--skip-space-check" in stopped.output
        forced = runner.invoke(
            main, ["fetch-index", "--out", str(tmp_path), "--skip-space-check"])
        assert forced.exit_code == 0, forced.output


class TestCliErrors:
    """C3: one line and a next step, whatever went wrong underneath."""

    @pytest.mark.parametrize("exc, expect", [
        (OSError(errno.ENOSPC, "No space left on device"), "ran out of disk space"),
        (PermissionError(errno.EACCES, "Permission denied"), "Permission denied"),
        (tarfile.ReadError("bad header"), "could not be unpacked"),
        (EOFError("Compressed file ended early"), "could not be unpacked"),
        (fi.http.client.IncompleteRead(b""), "connection"),
    ])
    def test_no_traceback_and_a_nonzero_exit(
            self, exc: BaseException, expect: str, tmp_path: Path,
            monkeypatch: pytest.MonkeyPatch) -> None:
        def boom(*a: object, **k: object) -> Path:
            raise exc
        monkeypatch.setattr(fi, "fetch_index", boom)
        result = CliRunner().invoke(main, ["fetch-index", "--out", str(tmp_path)])
        assert result.exit_code != 0
        assert isinstance(result.exception, SystemExit)
        assert "Traceback" not in result.output
        lines = [ln for ln in result.output.splitlines() if ln.strip()]
        assert len(lines) == 1, result.output
        assert lines[0].startswith("fetch-index failed: ")
        assert expect in lines[0]
        assert "re-run" in lines[0] or "Re-run" in lines[0]


@pytest.mark.usefixtures("stub_missing_external_tools")
class TestAlignWarnsOnAnUnfinishedFetch:
    """C2: `align` takes the index directly, so it needs the same warning."""

    def _align(self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
               stamped: bool) -> str:
        from rebveal import cli
        from tests.test_align import _fake_run_factory, _write_inputs

        monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory([]))
        r1, cdna, _, whitelist = _write_inputs(tmp_path)
        idx = tmp_path / INDEX
        idx.mkdir()
        (tmp_path / f"{INDEX}.md5").write_text("")
        if stamped:
            (idx / "PROVENANCE.json").write_text("{}")
        result = CliRunner().invoke(main, [
            "align", "--r1", r1, "--r2", cdna, "--star-index", str(idx),
            "--whitelist", whitelist, "--out-dir", str(tmp_path / "out"),
            "--umi-len", "12"])
        assert result.exit_code == 0, result.output
        return result.output

    def test_warns_without_the_stamp(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        out = self._align(tmp_path, monkeypatch, stamped=False)
        assert "index download did not finish" in out
        assert f"rebveal fetch-index --out {tmp_path}" in out

    def test_silent_with_the_stamp(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        out = self._align(tmp_path, monkeypatch, stamped=True)
        assert "did not finish" not in out
