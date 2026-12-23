"""Download and verify the packaged STAR index from Zenodo.

WHY THIS EXISTS
The index is ~29 GB unpacked. Building it needs the host FASTA, ~32 GB of RAM
and an hour, which is the single biggest barrier to anyone else running rebveal.
More importantly, a hand-built index is where the worst mistake gets made: an
EBV-ONLY index force-maps human reads onto the 172 kb viral genome and inflates
calls in proportion to plasmablast content. Fetching a known-good index removes
both the effort and the footgun.

VERIFICATION IS THE POINT, NOT CONVENIENCE
Two independent checks, because they catch different failures:

  1. The ARCHIVE md5, taken from Zenodo's own API rather than from anything we
     ship. That verifies TRANSPORT -- a truncated download that still returns
     HTTP 200.
  2. The PER-FILE md5 of every unpacked member, from the manifest inside the
     archive. That verifies the index ON DISK is the one we tested against.

Only the second matters for correctness. A subtly wrong reference does not raise
an error; it produces plausible numbers, which is how this project lost months.

DISK AND RESUME
The pinned record publishes the archive as ``.part-NN`` pieces. They are
downloaded one at a time (each resumable with an HTTP Range request and checked
against Zenodo's md5), then streamed in order straight into the tar extractor.
No reassembled copy of the archive is written, so peak disk use is the download
plus the unpacked index. Parts are deleted only after the unpacked index has
verified, which means an interrupted run restarts from the parts already on
disk instead of from zero.

An unfinished part lives in ``<name>.<md5[:8]>.partial``. The md5 prefix ties
it to one release of the file, so bytes from a different release are never
resumed. A partial that is still short is always kept; only a full-size file
with the wrong md5 is deleted.
"""
from __future__ import annotations

import email.utils
import errno
import hashlib
import http.client
import json
import logging
import shutil
import tarfile
import time
import zlib
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence

logger = logging.getLogger(__name__)

__all__ = ["ZENODO_RECORD", "ZenodoFile", "fetch_record", "download_verified",
           "verify_unpacked", "fetch_index", "incomplete_fetch_hint",
           "describe_failure", "CLI_ERRORS"]

#: Zenodo record for GRCh38-EBV1complete. Pinned so a given rebveal version
#: always fetches the index it was tested against; a mismatch should be a
#: deliberate override, never a silent drift.
ZENODO_RECORD: int = 21926075
#: All-versions DOI of the index record: the one to put in a reference list, so
#: citations of every index release are counted together.
INDEX_CITATION_DOI: str = "10.5281/zenodo.21926074"
INDEX_CITATION: str = (
    "If you use this index, cite it in your reference list: Courtney, Y. C. (2026). "
    "GRCh38-EBV1complete: a human + complete type 1 Epstein-Barr virus STAR index "
    f"[Data set]. Zenodo. https://doi.org/{INDEX_CITATION_DOI}"
)

_API = "https://zenodo.org/api/records/{record}"
_CHUNK = 8 * 1024 * 1024
_ARCHIVE = "GRCh38-EBV1complete.tar.gz"
_MANIFEST = "GRCh38-EBV1complete.md5"
_GB = 1e9
#: Attempts per file. Each retry resumes from the bytes already on disk.
_ATTEMPTS = 5
#: Seconds between progress lines while a transfer or unpack is running.
_PROGRESS_EVERY = 30.0
#: Unpacked size relative to the compressed archive, for the free-space
#: check only. A STAR index is mostly a suffix array and barely compresses.
_UNPACK_RATIO = 1.1
#: Longest single wait between attempts, in seconds, whatever Retry-After says.
_MAX_WAIT = 120.0
_STAMP = "PROVENANCE.json"
#: What the `fetch-index` command reports as one line instead of a traceback.
CLI_ERRORS = (RuntimeError, OSError, tarfile.TarError, EOFError, zlib.error,
              http.client.HTTPException)

Progress = Callable[[str], None]


@dataclass(frozen=True)
class ZenodoFile:
    """One file in a Zenodo record."""

    name: str
    url: str
    size: int
    md5: str


def _say(progress: Optional[Progress], message: str) -> None:
    """Send one status line to the log and to the caller's progress sink."""
    logger.info(message)
    if progress is not None:
        progress(message)


def _gb(n_bytes: float) -> str:
    return f"{n_bytes / _GB:.2f} GB"


def _sleep(seconds: float) -> None:
    """Wait between attempts. A seam so tests do not sleep."""
    time.sleep(seconds)


def _retryable(exc: BaseException) -> bool:
    """False only for an HTTP answer that will not change on a retry."""
    if isinstance(exc, urllib.error.HTTPError):
        return exc.code in (408, 429) or exc.code >= 500
    return True


def _retry_wait(exc: BaseException, attempt: int) -> float:
    """Seconds to wait before the next attempt, honouring ``Retry-After``."""
    wait = float(min(60, 5 * attempt))
    value = (getattr(exc, "headers", None) or {}).get("Retry-After")
    if value:
        try:
            wait = float(value)
        except ValueError:
            try:
                wait = email.utils.parsedate_to_datetime(value).timestamp() - time.time()
            except (TypeError, ValueError):
                pass
    return max(0.0, min(wait, _MAX_WAIT))


def fetch_record(record: int = ZENODO_RECORD,
                 timeout: int = 60) -> Dict[str, ZenodoFile]:
    """Return ``{filename: ZenodoFile}`` for a public Zenodo record.

    A 429 or 5xx answer is retried, waiting as long as ``Retry-After`` asks
    (capped at 120 s).

    Raises:
        RuntimeError: The record is unreachable or exposes no files. Callers
            must not fall back to an unverified download.
    """
    url = _API.format(record=record)
    for attempt in range(1, _ATTEMPTS + 1):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                payload = json.loads(resp.read())
            break
        except urllib.error.HTTPError as exc:
            if attempt == _ATTEMPTS or exc.code != 429 and exc.code < 500:
                raise RuntimeError(
                    f"could not read Zenodo record {record}: {exc}. Check "
                    f"https://zenodo.org/records/{record} in a browser, then "
                    "re-run the same command.") from exc
            logger.info("Zenodo answered HTTP %s; retry %s of %s",
                        exc.code, attempt, _ATTEMPTS - 1)
            _sleep(_retry_wait(exc, attempt))
        except (urllib.error.URLError, http.client.HTTPException, OSError,
                ValueError) as exc:
            raise RuntimeError(
                f"could not read Zenodo record {record}: {exc}. Check the "
                "network connection, then re-run the same command.") from exc

    out: Dict[str, ZenodoFile] = {}
    for entry in payload.get("files") or ():
        name = entry.get("key") or entry.get("filename")
        link = (entry.get("links") or {}).get("self")
        checksum = (entry.get("checksum") or "").replace("md5:", "")
        if name and link:
            out[name] = ZenodoFile(name, link, int(entry.get("size") or 0), checksum)
    if not out:
        raise RuntimeError(f"Zenodo record {record} lists no files")
    return out


def _md5(path: Path, chunk: int = _CHUNK) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def _partial_path(dest: Path, md5: str = "") -> Path:
    """Where an unfinished download of `dest` lives until it verifies.

    The name carries the first 8 characters of the expected md5, so a partial
    left by a different release of the same file is never resumed.
    """
    tag = f".{md5[:8]}" if md5 else ""
    return dest.with_name(f"{dest.name}{tag}.partial")


def _drop_stale_partials(dest: Path, keep: Path,
                         progress: Optional[Progress]) -> None:
    """Delete partials of `dest` that belong to another release of the file."""
    for old in dest.parent.glob(dest.name + "*.partial"):
        tag = old.name[len(dest.name):-len(".partial")]
        # Only `<name>.partial` and `<name>.<8 hex>.partial`; the glob alone
        # would also catch partials of `<name>.md5` or `<name>.part-NN`.
        if old != keep and (tag == "" or len(tag) == 9 and tag[0] == "."):
            _say(progress, f"  removing {old.name}: it belongs to a different "
                           "release of this file")
            old.unlink(missing_ok=True)


def _transfer(spec: ZenodoFile, tmp: Path, timeout: int,
              progress: Optional[Progress]) -> None:
    """One HTTP attempt at `spec`, appending to whatever `tmp` already holds."""
    have = tmp.stat().st_size if tmp.exists() else 0
    if spec.size and have > spec.size:
        have = 0
    if spec.size and have == spec.size:
        return
    request = urllib.request.Request(spec.url)
    if have:
        request.add_header("Range", f"bytes={have}-")
    with urllib.request.urlopen(request, timeout=timeout) as resp:
        # A server that ignores Range answers 200 with the whole file.
        if have and getattr(resp, "status", 200) != 206:
            have = 0
        if have:
            _say(progress, f"  resuming {spec.name} at {_gb(have)}")
        started, last, done = time.monotonic(), time.monotonic(), have
        with open(tmp, "ab" if have else "wb") as out:
            for block in iter(lambda: resp.read(_CHUNK), b""):
                out.write(block)
                done += len(block)
                now = time.monotonic()
                if now - last >= _PROGRESS_EVERY:
                    rate = (done - have) / max(now - started, 1e-9) / 1e6
                    pct = f" ({100 * done / spec.size:.0f}%)" if spec.size else ""
                    _say(progress, f"  {spec.name}: {_gb(done)} of "
                                   f"{_gb(spec.size)}{pct}, {rate:.1f} MB/s")
                    last = now


def download_verified(spec: ZenodoFile, dest: Path, timeout: int = 300,
                      progress: Optional[Progress] = None) -> Path:
    """Download `spec` to `dest`, verifying against Zenodo's own md5.

    An existing file whose md5 already matches is left alone, and an unfinished
    download is continued with an HTTP Range request, so re-running after an
    interruption does not re-transfer what is already on disk.

    Args:
        spec: The record entry to fetch.
        dest: Final path. Bytes land in ``<dest>.partial`` until they verify.
        timeout: Socket timeout in seconds.
        progress: Optional sink for one-line status messages.

    Raises:
        RuntimeError: Zenodo gives no md5 for the file, the transfer kept
            failing or stayed short (the partial is kept, so a re-run resumes
            it), or a full-size file does not match Zenodo's md5 (the file is
            removed).
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not spec.md5:
        raise RuntimeError(
            f"{spec.name}: the Zenodo record gives no md5 for this file, so it "
            "cannot be verified and will not be downloaded. Re-run later, or "
            "pass --record with a record that lists checksums.")
    if dest.exists():
        _say(progress, f"checking existing {spec.name}")
        if _md5(dest) == spec.md5:
            _say(progress, f"{spec.name} already present and verified, skipping")
            return dest

    tmp = _partial_path(dest, spec.md5)
    _drop_stale_partials(dest, tmp, progress)
    _say(progress, f"downloading {spec.name} ({_gb(spec.size)})")
    for attempt in range(1, _ATTEMPTS + 1):
        try:
            _transfer(spec, tmp, timeout, progress)
        except (urllib.error.URLError, http.client.HTTPException, OSError) as exc:
            if isinstance(exc, OSError) and exc.errno == errno.ENOSPC:
                raise
            if attempt == _ATTEMPTS or not _retryable(exc):
                raise RuntimeError(
                    f"{spec.name}: download failed after {attempt} "
                    f"attempt{'s' if attempt > 1 else ''} ({exc}). Re-run the "
                    "same command to resume; the bytes already transferred "
                    "are kept.") from exc
            _say(progress, f"  {spec.name}: {exc}; retry {attempt} of "
                           f"{_ATTEMPTS - 1}")
            _sleep(_retry_wait(exc, attempt))
            continue
        if not spec.size or tmp.stat().st_size >= spec.size:
            break
        # A short read with no error: the server closed early. Resume.

    have = tmp.stat().st_size if tmp.exists() else 0
    if have < spec.size:
        # Short is not corrupt. Deleting here would throw away gigabytes that
        # the next run can continue from.
        raise RuntimeError(
            f"{spec.name}: download incomplete ({_gb(have)} of "
            f"{_gb(spec.size)}); the connection kept closing early. Re-run the "
            "same command to resume; the bytes already transferred are kept.")
    got = _md5(tmp)
    if got != spec.md5:
        tmp.unlink(missing_ok=True)
        raise RuntimeError(
            f"{spec.name}: md5 mismatch after download "
            f"(got {got}, Zenodo reports {spec.md5}). The transfer was "
            "corrupted and the file has been removed; re-run the same command "
            "to download it again.")
    tmp.replace(dest)
    _say(progress, f"{spec.name} verified (md5 {got})")
    return dest


def verify_unpacked(root: Path, manifest: Path) -> int:
    """Check every member listed in `manifest` against its md5 under `root`.

    Args:
        root: Directory the archive was unpacked into, i.e. the parent of
            ``GRCh38-EBV1complete/``.
        manifest: ``md5sum``-format file shipped inside the archive.

    Returns:
        Number of files verified.

    Raises:
        RuntimeError: Any file is missing or has the wrong digest, or the
            manifest is empty or malformed. This is the check that matters:
            transport can be fine while the index on disk is still not the one
            we tested.
    """
    bad, missing, checked, listed = [], [], 0, 0
    for line in manifest.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        digest, _, rel = line.partition(" ")
        rel = rel.strip().lstrip("*")
        if len(digest) != 32 or not rel:
            raise RuntimeError(
                f"{manifest.name} is not in md5sum format (line: {line[:60]!r}), "
                "so the index cannot be verified; re-run without --record, or "
                "report the record as malformed.")
        listed += 1
        target = root / rel
        if not target.exists():
            missing.append(rel)
            continue
        if _md5(target) != digest:
            bad.append(rel)
        checked += 1

    if missing or bad:
        parts = []
        if missing:
            parts.append(f"{len(missing)} missing: {', '.join(missing[:4])}")
        if bad:
            parts.append(f"{len(bad)} corrupt: {', '.join(bad[:4])}")
        raise RuntimeError("unpacked index failed verification: "
                           + "; ".join(parts)
                           + ". Re-run the same command to unpack it again.")
    if not listed:
        raise RuntimeError(
            f"{manifest.name} lists no files, so the index cannot be verified; "
            "re-run without --record, or report the record as malformed.")
    return checked


class _PartStream:
    """Read split archive parts as one byte stream, hashing what passes.

    This is what lets the parts go straight into the tar extractor without a
    reassembled copy of the archive ever touching the disk.
    """

    def __init__(self, paths: Sequence[Path]) -> None:
        self._paths = list(paths)
        self._handle = None
        self._digest = hashlib.md5()
        self.bytes_read = 0

    def read(self, size: int = -1) -> bytes:
        """Return up to `size` bytes, crossing part boundaries as needed."""
        while True:
            if self._handle is None:
                if not self._paths:
                    return b""
                self._handle = open(self._paths.pop(0), "rb")
            block = self._handle.read(size if size and size > 0 else _CHUNK)
            if block:
                self._digest.update(block)
                self.bytes_read += len(block)
                return block
            self._handle.close()
            self._handle = None

    def finish(self) -> str:
        """Drain whatever the tar reader left unread; return the whole md5."""
        while self.read(_CHUNK):
            pass
        return self._digest.hexdigest()


def _unpack(tar: tarfile.TarFile, out_dir: Path, progress: Optional[Progress]) -> None:
    """Extract a streamed tar member by member, refusing anything unsafe."""
    kwargs = {"filter": "data"} if hasattr(tarfile, "data_filter") else {}
    for member in tar:
        name = member.name
        if name.startswith("/") or ".." in Path(name).parts:
            raise RuntimeError(f"refusing unsafe archive member: {name}")
        if not (member.isfile() or member.isdir()):
            raise RuntimeError(
                f"refusing unsafe archive member: {name} is a link or device, "
                "and a STAR index holds only plain files")
        if member.isfile():
            _say(progress, f"  unpacking {name} ({_gb(member.size)})")
        tar.extract(member, out_dir, **kwargs)


def _read_single_md5(path: Path) -> Optional[str]:
    """First md5 hex digest in a `md5sum`-style file, or None."""
    try:
        for line in path.read_text().split("\n"):
            tok = line.strip().split()
            if tok and len(tok[0]) == 32 and all(c in "0123456789abcdef" for c in tok[0].lower()):
                return tok[0].lower()
    except OSError:
        return None
    return None


def _split_parts(files: Dict[str, ZenodoFile]) -> List[str]:
    """Sorted `.part-NN` names, after checking the sequence has no gap.

    Raises:
        RuntimeError: A part is missing. That means a failed upload, and
            reading around the gap gives a corrupt tar with a confusing error.
    """
    parts = sorted(n for n in files if n.startswith(_ARCHIVE + ".part-"))
    want = [f"{_ARCHIVE}.part-{i:02d}" for i in range(len(parts))]
    if parts != want:
        raise RuntimeError(
            f"{_ARCHIVE} parts are not a complete 0..{len(parts) - 1} sequence: "
            f"got {', '.join(parts[:4])}...; refusing to concatenate")
    return parts


def _check_disk(out_dir: Path, index_dir: Path, names: Sequence[str],
                specs: Sequence[ZenodoFile], progress: Optional[Progress],
                skip: bool = False) -> None:
    """Stop before downloading unless the download AND the unpacked index fit.

    Needed = bytes still to download + estimated unpacked size (archive size
    x 1.1). Index files already on disk are overwritten in place, so their
    bytes are not counted a second time.

    Raises:
        RuntimeError: Free space is below what is needed and `skip` is False.
    """
    total = sum(s.size for s in specs)
    todo = 0
    for name, spec in zip(names, specs):
        if (out_dir / name).exists():
            continue
        tmp = _partial_path(out_dir / name, spec.md5)
        todo += max(0, spec.size - (tmp.stat().st_size if tmp.exists() else 0))
    on_disk = sum(f.stat().st_size for f in index_dir.rglob("*") if f.is_file())
    unpack = max(0.0, total * _UNPACK_RATIO - on_disk)
    free = shutil.disk_usage(out_dir).free
    if free >= todo + unpack:
        return
    detail = (f"{out_dir} has {_gb(free)} free but about {_gb(todo + unpack)} "
              f"is needed ({_gb(todo)} still to download plus about "
              f"{_gb(unpack)} for the unpacked index)")
    if skip:
        _say(progress, f"WARNING: {detail}; continuing because of "
                       "--skip-space-check.")
        return
    raise RuntimeError(
        f"{detail}. Free some space or choose another --out; pass "
        "--skip-space-check only if you are sure it fits.")


def _already_complete(index_dir: Path, out_dir: Path, manifest: Path,
                      record: int) -> bool:
    """True when a previous run of this record finished and still verifies."""
    stamp = index_dir / _STAMP
    try:
        if json.loads(stamp.read_text()).get("zenodo_record") != record:
            return False
        verify_unpacked(out_dir, manifest)
    except (OSError, ValueError, RuntimeError):
        return False
    return True


def incomplete_fetch_hint(star_index: "str | Path") -> Optional[str]:
    """One-line problem if `star_index` is a fetch that never finished.

    A fetched index sits next to the manifest it was verified against
    (``<out>/GRCh38-EBV1complete.md5``) and gets its ``PROVENANCE.json`` only
    after every file has verified. Manifest without stamp means the download or
    the unpack was interrupted, and the files on disk may be truncated.

    Returns:
        The message, or None for a finished fetch or an index built by hand.
    """
    index_dir = Path(star_index)
    manifest = index_dir.parent / f"{index_dir.name}.md5"
    if (index_dir.name != _MANIFEST[:-len(".md5")] or not index_dir.is_dir()
            or not manifest.is_file() or (index_dir / _STAMP).exists()):
        return None
    return (f"star_index: {index_dir} has no {_STAMP}: index download did not "
            f"finish; re-run `rebveal fetch-index --out {index_dir.parent}`")


def describe_failure(exc: BaseException, out_dir: Path) -> str:
    """One line, with a next step, for an error that stopped `fetch-index`."""
    again = f"re-run `rebveal fetch-index --out {out_dir}`"
    if isinstance(exc, RuntimeError):
        return str(exc)
    if isinstance(exc, (tarfile.TarError, EOFError, zlib.error)):
        return (f"the archive could not be unpacked ({exc}); {again}, the "
                "verified parts are kept and are not downloaded again.")
    if isinstance(exc, http.client.HTTPException):
        return (f"the connection to Zenodo broke ({exc!r}); {again} to resume "
                "from the bytes already on disk.")
    if isinstance(exc, OSError) and exc.errno == errno.ENOSPC:
        return (f"ran out of disk space under {out_dir}; free some space or "
                f"choose another --out, then {again} to resume.")
    return (f"{exc}; fix that, then {again} to resume from the bytes already "
            "on disk.")


def fetch_index(out_dir: Path, record: int = ZENODO_RECORD,
                keep_archive: bool = False,
                progress: Optional[Progress] = None,
                skip_space_check: bool = False) -> Path:
    """Download, unpack and verify the index.

    Args:
        out_dir: Directory to download into; the index lands in a
            ``GRCh38-EBV1complete/`` subdirectory.
        record: Zenodo record ID.
        keep_archive: Keep the downloaded archive (or its parts) afterwards.
        progress: Optional sink for one-line status messages.
        skip_space_check: Go ahead even when free space looks too small.

    Returns:
        The index directory.

    Raises:
        RuntimeError: The record is not what was expected, a transfer or a
            checksum failed, or there is not enough disk space.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    files = fetch_record(record)

    if _MANIFEST not in files:
        raise RuntimeError(
            f"Zenodo record {record} has no {_MANIFEST}; refusing to guess")

    # The archive may be published whole, or split into `.part-NN` pieces (the
    # pinned record is split: the tar is ~27 GB, uploaded as part-00..part-06).
    parts = _split_parts(files) if _ARCHIVE not in files else []
    if _ARCHIVE not in files and not parts:
        raise RuntimeError(
            f"Zenodo record {record} has neither {_ARCHIVE} nor "
            f"{_ARCHIVE}.part-NN pieces; refusing to guess")

    manifest = download_verified(files[_MANIFEST], out_dir / _MANIFEST,
                                 progress=progress)
    index_dir = out_dir / _ARCHIVE.replace(".tar.gz", "")
    if _already_complete(index_dir, out_dir, manifest, record):
        _say(progress, f"{index_dir} is already complete and verified")
        _say(progress, INDEX_CITATION)
        return index_dir

    names = parts or [_ARCHIVE]
    specs = [files[n] for n in names]
    _check_disk(out_dir, index_dir, names, specs, progress, skip_space_check)
    if parts:
        _say(progress, f"archive is split into {len(parts)} parts, "
                       f"{_gb(sum(s.size for s in specs))} in total")
    downloaded = [download_verified(files[n], out_dir / n, progress=progress)
                  for n in names]

    # From here the files on disk are being replaced. Drop any stamp from an
    # earlier run first, so an interrupted unpack cannot look finished.
    (index_dir / _STAMP).unlink(missing_ok=True)
    _say(progress, f"unpacking into {index_dir}")
    if parts:
        stream = _PartStream(downloaded)
        with tarfile.open(fileobj=stream, mode="r|gz") as tar:
            _unpack(tar, out_dir, progress)
        archive_md5 = stream.finish()
        whole = files.get(f"{_ARCHIVE}.md5")
        sidecar = out_dir / f"{_ARCHIVE}.md5"
        want = _read_single_md5(download_verified(
            whole, sidecar, progress=progress)) if whole else None
        if whole and not want:
            raise RuntimeError(
                f"{sidecar.name} holds no md5, so the reassembled archive "
                "cannot be verified; re-run without --record, or report the "
                "record as malformed.")
        if want and archive_md5 != want:
            raise RuntimeError(
                f"reassembled {_ARCHIVE}: md5 mismatch (expected {want}, got "
                f"{archive_md5}). Every part matched its own checksum, so this "
                "is an ordering problem in the record, not a transfer error; "
                "please report it.")
        sidecar.unlink(missing_ok=True)
    else:
        with tarfile.open(downloaded[0], "r|gz") as tar:
            _unpack(tar, out_dir, progress)
        archive_md5 = files[_ARCHIVE].md5

    _say(progress, "verifying the unpacked index against its manifest")
    n = verify_unpacked(out_dir, manifest)
    _say(progress, f"verified {n} files against the shipped manifest")

    (index_dir / _STAMP).write_text(json.dumps({
        "source": f"https://doi.org/10.5281/zenodo.{record}",
        "zenodo_record": record,
        "archive_md5": archive_md5,
        "archive_parts": {name: files[name].md5 for name in parts},
        "files_verified": n,
    }, indent=2))

    if not keep_archive:
        for path in downloaded:
            path.unlink(missing_ok=True)
    _say(progress, INDEX_CITATION)
    return index_dir
