"""Raw-FASTQ read extraction: all reads + R1-cDNA recovery.

*** HARD CUTOVER (user decision, 2026-07-27) ***
This replaces the old CellRanger-BAM `-f 4` (unmapped-only) extraction.
That path discarded every MAPPED read and, because a CellRanger BAM never
stores R1's cDNA (only the CR/UR tags reconstructed from it, plus R2), it
also discarded all of R1's cDNA. Raw R1/R2 FASTQs -- straight from the
sequencer, before Cell Ranger -- are the only place R1's cDNA lives, so
they are now the sole input to extraction.

R1 layout (5' 10x chemistry), fixed-offset relative to CB+UMI, 1-based
(v3 shown; v2 shifts everything after the UMI left by 2bp -- see below):
    [1-16]   cell barcode (CB, always 16bp)
    [17-28]  UMI (12bp for chemistry v3; 10bp for v2 -- CONFIGURABLE)
    [29-41]  TSO "TTTCTTATATGGG" (13bp, CONSTANT across v2/v3) -- discarded
    [42-end] cDNA

The CB is always 16bp; only the UMI length differs by chemistry (10x 5' v2:
10bp: 10x 5' v3: 12bp). Since the TSO sequence+length is identical across
both, a shorter UMI shifts the TSO and cDNA start by the same amount the UMI
shrank by: v2's layout is [1-16 CB][17-26 UMI][27-39 TSO][40-end cDNA].
`extract_reads` derives all of these offsets from its `cb_len`/`umi_len`
parameters (default 16/12, i.e. v3, preserving prior behavior) rather than
hardcoding the v3-only 28/41/42 bytes.

R2 is cDNA in its entirety in 5' 10x chemistry.

Every read pair therefore contributes up to TWO cDNA records (R2, and
R1[42:] when R1 is long enough to have cDNA past the barcode+TSO). Both
share the read's CB+UMI.

THE CORRECTNESS TRAP: STARsolo's ``CB_UMI_Simple`` mode pairs the barcode
FASTQ and the cDNA FASTQ by record POSITION, not by read name. Since one
read can now yield two cDNA records, the barcode FASTQ must emit the same
CB+UMI barcode record TWICE -- once per cDNA record -- so the two output
files stay strictly 1:1 in record count. Emitting one barcode per read but
two cDNA records per read would silently desynchronize every downstream
cell assignment.

*** PERFORMANCE (2026-07-29) ***
On a real 88GB paired FASTQ, the original pure-Python `gzip`-module
implementation ran at ~3 GB/hr, 98% CPU-bound decompressing/recompressing
on a single core (projecting 15-20 HOURS for one sample). De/compression,
not the per-read logic below, is what dominates the wall-clock time.

The fix therefore touches ONLY I/O, never the extraction logic: reading
and writing now go through `pigz` subprocesses (multi-core gzip, a drop-in
CLI-compatible replacement) when `pigz` is on PATH, piped into/out of the
SAME single-threaded record-processing loop that always existed. This is
provably order-preserving because the loop itself -- the only place read
order could change -- is untouched; only *how bytes reach and leave it*
changed. If `pigz` isn't installed, `_pigz_path()` returns `None` and
every code path here transparently falls back to the original Python
`gzip` behavior, so the package still works (just slower) anywhere.
"""
from __future__ import annotations

import gzip
import io
import logging
import shutil
import subprocess
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, TextIO, Tuple, Union

logger = logging.getLogger(__name__)

# v3 (default chemistry) constants -- kept as module-level values for
# backward-compat imports (e.g. `from rebveal._extract import CDNA_R1_START`)
# and as `extract_reads`'s default `cb_len`/`umi_len`. NOT used directly for
# offset math inside `extract_reads` -- that derives its own local offsets
# from whatever `cb_len`/`umi_len` it's called with (see module docstring).
CB_LEN = 16
UMI_LEN = 12
BARCODE_LEN = CB_LEN + UMI_LEN  # 28 (1-based bases 1-28)
TSO_SEQ = "TTTCTTATATGGG"  # 13bp, constant across v2/v3 (1-based bases 29-41 in v3)
TSO_START = BARCODE_LEN  # 0-based index 28 (v3)
TSO_END = TSO_START + len(TSO_SEQ)  # 0-based index 41 (v3)
CDNA_R1_START = TSO_END  # 0-based index 41 == 1-based base 42 (v3)

# Default worker/thread count for pigz subprocesses when the caller doesn't
# specify one (e.g. direct `extract_reads(...)` calls, as every existing
# caller/test does) -- matches the `extract` CLI's own `--threads` default.
DEFAULT_THREADS = 4

PathLike = Union[str, Path]
FastqRecord = Tuple[str, str, str]  # (read_name, sequence, quality)


def _pigz_path() -> Optional[str]:
    """Return the path to a `pigz` binary if one is on PATH, else `None`.

    Looked up fresh on every call (not cached at import time) so tests can
    monkeypatch `shutil.which` or this function itself to force either
    branch deterministically.
    """
    return shutil.which("pigz")


def _clamp_threads(threads: int) -> int:
    """pigz's `-p` wants a positive integer; a zero/negative --threads must
    not crash pigz or (worse) mean "unlimited" -- clamp to at least 1."""
    return threads if threads and threads > 0 else 1


def _pigz_decompress_argv(pigz_bin: str, path: PathLike, threads: int) -> List[str]:
    """argv for `pigz -dc -p <threads> <path>` (decompress to stdout)."""
    return [pigz_bin, "-dc", "-p", str(_clamp_threads(threads)), str(path)]


def _pigz_compress_argv(pigz_bin: str, threads: int) -> List[str]:
    """argv for `pigz -c -p <threads>` (compress stdin, write to stdout)."""
    return [pigz_bin, "-c", "-p", str(_clamp_threads(threads))]


class _PigzReader:
    """A `pigz -dc <path>` subprocess wrapped as a text-mode readable file.

    Reads from the subprocess's stdout pipe -- never writes to it -- so
    there is no dual-pipe deadlock risk (the classic subprocess deadlock
    needs the parent to both write to and read from a child across full
    pipe buffers; here the parent only ever reads).
    """

    def __init__(self, path: PathLike, pigz_bin: str, threads: int) -> None:
        self._path = path
        self._proc = subprocess.Popen(
            _pigz_decompress_argv(pigz_bin, path, threads),
            stdout=subprocess.PIPE,
        )
        assert self._proc.stdout is not None
        self._text = io.TextIOWrapper(self._proc.stdout, encoding="utf-8")
        self._eof = False

    def readline(self) -> str:
        line = self._text.readline()
        if line == "":
            self._eof = True
        return line

    def close(self) -> None:
        self._text.close()
        ret = self._proc.wait()
        # Only treat a nonzero exit as an error if we actually read to EOF.
        # An early close (e.g. the caller stops iterating before EOF) makes
        # pigz see a broken pipe on its NEXT write and exit nonzero -- that
        # nonzero status was caused BY the early close, not a real
        # decompression failure, so it must not raise (mirrors
        # `gzip.GzipFile`, which never validates the trailing CRC unless a
        # read actually reaches the end of the stream).
        if self._eof and ret != 0:
            raise RuntimeError(
                f"pigz -dc exited with status {ret} while decompressing {self._path}"
            )

    def __enter__(self) -> _PigzReader:
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()


class _PigzWriter:
    """A `pigz -c` subprocess wrapped as a text-mode writable file, with the
    subprocess's stdout redirected straight to `path` on disk (never piped
    back to this process) -- so pigz can always drain its output to disk
    regardless of how slowly the parent writes, which is what rules out the
    classic write-to-stdin/read-from-stdout deadlock.
    """

    def __init__(self, path: PathLike, pigz_bin: str, threads: int) -> None:
        self._path = path
        self._out_fh = open(path, "wb")
        self._proc = subprocess.Popen(
            _pigz_compress_argv(pigz_bin, threads),
            stdin=subprocess.PIPE,
            stdout=self._out_fh,
        )
        assert self._proc.stdin is not None
        self._text = io.TextIOWrapper(self._proc.stdin, encoding="utf-8")

    def write(self, s: str) -> None:
        self._text.write(s)

    def close(self) -> None:
        self._text.close()  # flushes + closes proc.stdin, signaling EOF
        ret = self._proc.wait()
        self._out_fh.close()
        if ret != 0:
            raise RuntimeError(f"pigz -c exited with status {ret} while writing {self._path}")

    def __enter__(self) -> _PigzWriter:
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()


def _open_text_in(path: PathLike, threads: int = DEFAULT_THREADS):
    """Open `path` for text reading, transparently gzip-decompressed if it
    ends in `.gz`. Uses a `pigz -dc` subprocess (multi-core-friendly: the
    decompression runs in a separate OS process, freeing this process's
    core for the record-processing loop) when `pigz` is on PATH; otherwise
    falls back to Python's `gzip` module, unchanged from before.
    """
    if str(path).endswith(".gz"):
        pigz_bin = _pigz_path()
        if pigz_bin:
            return _PigzReader(path, pigz_bin, threads)
        return gzip.open(path, "rt")
    return open(path, "r")


def _open_text_out(path: PathLike, threads: int = DEFAULT_THREADS):
    """Open `path` for text writing, transparently gzip-compressing if it
    ends in `.gz`. Uses a `pigz -c` subprocess (multi-core compression) when
    `pigz` is on PATH; otherwise falls back to Python's `gzip` module,
    unchanged from before.
    """
    if str(path).endswith(".gz"):
        pigz_bin = _pigz_path()
        if pigz_bin:
            return _PigzWriter(path, pigz_bin, threads)
        return gzip.open(path, "wt")
    return open(path, "w")


def _iter_fastq(path: PathLike, threads: int = DEFAULT_THREADS) -> Iterator[FastqRecord]:
    """Yield (read_name, sequence, quality) for every record in a FASTQ.

    `read_name` is the first whitespace-delimited token of the header
    line (Illumina convention: everything after the space is descriptive
    metadata, e.g. ``1:N:0:ATCACG``, not part of the read identity).
    """
    with _open_text_in(path, threads=threads) as f:
        while True:
            header = f.readline()
            if not header:
                return
            seq = f.readline().rstrip("\n")
            plus = f.readline()
            qual = f.readline().rstrip("\n")
            if not (header and seq and plus and qual):
                raise ValueError(f"Truncated FASTQ record near EOF in {path}")
            name = header[1:].strip().split()[0] if header.startswith("@") else header.strip()
            yield name, seq, qual


def _write_record(fh: TextIO, name: str, seq: str, qual: str) -> None:
    fh.write(f"@{name}\n{seq}\n+\n{qual}\n")


#: UMI lengths this detector will report, by 10x 5' chemistry version.
#: v2 = 10 bp, v3 = 12 bp. The CB is 16 bp in both.
KNOWN_UMI_LENS = (10, 12)


def detect_umi_len(
    r1_path: PathLike,
    cb_len: int = CB_LEN,
    max_reads: int = 2000,
    threads: int = DEFAULT_THREADS,
) -> Tuple[Optional[int], float, int]:
    """Infer this library's UMI length from where the TSO sits in R1.

    The TSO is the same 13 bp string in 5' v2 and v3, and the CB is 16 bp in
    both, so the TSO's offset pins the UMI length exactly: offset 26 means a
    10 bp UMI (v2), offset 28 means 12 bp (v3).

    Why detect rather than configure: `extract_reads` handles both chemistries
    correctly when told which one it is, but nothing works it out, and
    `_run.py` carries a single study-level default of 12. A cohort that mixes
    v2 and v3 samples -- which this estate has -- cannot express that, and
    getting it wrong fails quietly: cDNA comes from 2 bp off, every UMI gains
    the same 2 constant TSO bases, and the only signal is `n_tso_mismatch`,
    logged at DEBUG.

    Args:
        r1_path: Raw R1 FASTQ (optionally gzipped).
        cb_len: Cell barcode length, 16 for every 10x chemistry here.
        max_reads: How many reads to sample.
        threads: Forwarded to the FASTQ reader.

    Returns:
        ``(umi_len, confidence, n_sampled)``. ``umi_len`` is None when no TSO
        was found at any known offset -- a barcode-only R1, a 3' library, or a
        chemistry this does not cover. ``confidence`` is the winning offset's
        share of reads where a TSO was located at all; a genuinely mixed file
        scores near 0.5 and should not be acted on.
    """
    votes: Counter = Counter()
    n = 0
    for _name, seq, _qual in _iter_fastq(r1_path, threads=threads):
        n += 1
        for candidate in KNOWN_UMI_LENS:
            start = cb_len + candidate
            if seq[start:start + len(TSO_SEQ)] == TSO_SEQ:
                votes[candidate] += 1
                break
        if n >= max_reads:
            break

    total_votes = sum(votes.values())
    if not total_votes:
        return None, 0.0, n
    best, best_n = votes.most_common(1)[0]
    return best, best_n / total_votes, n


#: 10x 3' capture primer: 30 nt of poly(dT) directly after the UMI.
POLY_DT_LEN = 30

#: R1 layouts `detect_r1_layout` can report.
FIVE_PRIME = "five_prime"
THREE_PRIME = "three_prime"
BARCODE_ONLY = "barcode_only"
UNKNOWN_LAYOUT = "unknown"

#: Share of long reads that must carry a signature before it names the library.
_LAYOUT_MIN_FRACTION = 0.5


@dataclass(frozen=True)
class R1Layout:
    """What R1 says about the library it came from.

    Attributes:
        kind: `FIVE_PRIME` (TSO after the UMI), `THREE_PRIME` (poly(dT) after
            the UMI), `BARCODE_ONLY` (R1 stops at the barcode, so it carries no
            chemistry signal and nothing to mine), or `UNKNOWN_LAYOUT`.
        umi_len: UMI length the signature's offset implies, None if R1 does not
            pin it.
        confidence: Share of long reads carrying the winning signature.
        n_sampled: Reads examined.
    """

    kind: str
    umi_len: Optional[int]
    confidence: float
    n_sampled: int


def detect_r1_layout(
    r1_path: PathLike,
    cb_len: int = CB_LEN,
    max_reads: int = 2000,
    threads: int = DEFAULT_THREADS,
) -> R1Layout:
    """Classify a library's R1 as 5', 3', or too short to tell.

    10x 5' and 3' share the 16 nt CB and differ in what follows the UMI: the
    TSO (5') or a 30 nt poly(dT) primer (3'). Only the 5' layout has cDNA on
    R1 worth recovering, and the two chemistries need opposite `--soloStrand`,
    so everything downstream of extract depends on which one this is.

    A 3' v2 UMI is 10 nt and v3 is 12 nt. In v2 the two bases at UMI positions
    11-12 are already poly(dT), so they read `TT` in nearly every read; in v3
    they are UMI and read `TT` about 1 time in 16.

    Args:
        r1_path: Raw R1 FASTQ (optionally gzipped).
        cb_len: Cell barcode length.
        max_reads: How many reads to sample.
        threads: Forwarded to the FASTQ reader.

    Returns:
        The layout. `BARCODE_ONLY` when most reads end before the constant
        region would, which is the normal 28 nt R1 and is not an error.
    """
    probe_start = cb_len + max(KNOWN_UMI_LENS)
    min_long = probe_start + len(TSO_SEQ)
    tso_votes: Counter = Counter()
    n = n_long = n_poly_dt = n_tt = 0
    for _name, seq, _qual in _iter_fastq(r1_path, threads=threads):
        n += 1
        if len(seq) >= min_long:
            n_long += 1
            for candidate in KNOWN_UMI_LENS:
                start = cb_len + candidate
                if seq[start:start + len(TSO_SEQ)] == TSO_SEQ:
                    tso_votes[candidate] += 1
                    break
            else:
                window = seq[probe_start:min_long]
                if window.count("T") >= len(window) - 1:
                    n_poly_dt += 1
                    n_tt += seq[cb_len + min(KNOWN_UMI_LENS):probe_start] == "TT"
        if n >= max_reads:
            break

    if n == 0:
        return R1Layout(UNKNOWN_LAYOUT, None, 0.0, 0)
    if n_long < _LAYOUT_MIN_FRACTION * n:
        return R1Layout(BARCODE_ONLY, None, 1.0 - n_long / n, n)

    n_tso = sum(tso_votes.values())
    if n_tso >= _LAYOUT_MIN_FRACTION * n_long and n_tso >= n_poly_dt:
        best, best_n = tso_votes.most_common(1)[0]
        umi = best if best_n / n_tso >= 0.9 else None
        return R1Layout(FIVE_PRIME, umi, n_tso / n_long, n)
    if n_poly_dt >= _LAYOUT_MIN_FRACTION * n_long:
        tt = n_tt / n_poly_dt
        umi = min(KNOWN_UMI_LENS) if tt >= 0.9 else max(KNOWN_UMI_LENS) if tt <= 0.5 else None
        return R1Layout(THREE_PRIME, umi, n_poly_dt / n_long, n)
    return R1Layout(UNKNOWN_LAYOUT, None, max(n_tso, n_poly_dt) / n_long, n)


def extract_reads(
    r1_path: PathLike,
    r2_path: PathLike,
    out_r1_path: PathLike,
    out_cdna_path: PathLike,
    cb_len: int = CB_LEN,
    umi_len: int = UMI_LEN,
    threads: int = DEFAULT_THREADS,
    mine_r1: bool = True,
) -> Dict[str, int]:
    """Split raw R1/R2 FASTQs into a barcode FASTQ + a cDNA FASTQ.

    Processes ALL read pairs (not just CellRanger-unmapped reads -- the
    `-f 4` filter this replaces silently discarded every mapped read).
    For each read pair, in order:

    1. Emit R2 (the full read, which IS cDNA in 5' 10x chemistry) as one
       cDNA record, paired with one barcode record (R1's first
       ``cb_len + umi_len`` bp: e.g. 28bp = 16bp CB + 12bp UMI for the
       default 5' v3 chemistry, or 26bp = 16bp CB + 10bp UMI for 5' v2).
    2. If R1 is long enough to have cDNA past the barcode+TSO, ALSO emit
       R1's cDNA (1-based base ``cb_len + umi_len + len(TSO_SEQ) + 1``
       onward -- base 42 for v3, base 40 for v2) as a second cDNA record,
       paired with a SECOND, identical barcode record. This keeps the
       barcode and cDNA FASTQs positionally 1:1 even though this read now
       contributes two cDNA records (see module docstring: THE
       CORRECTNESS TRAP).

    All offsets (barcode length, TSO window, cDNA start) are DERIVED from
    ``cb_len``/``umi_len`` here, not hardcoded -- the TSO sequence and
    length are constant across chemistries, but a shorter/longer UMI
    shifts where the TSO and cDNA are found by the same amount.
    ``cb_len``/``umi_len`` default to 16/12 (5' v3), so calling this with
    no chemistry arguments preserves prior (v3) behavior exactly.

    Edge cases:
    - R1 shorter than ``cb_len + umi_len + len(TSO_SEQ)`` bp (no cDNA past
      the barcode+TSO): the R1-cDNA record is skipped for that read; only
      the R2 record is emitted, keeping barcode/cDNA counts equal (1 each,
      not 1 barcode / 0 cDNA).
    - R1's TSO window doesn't match the expected ``TTTCTTATATGGG``: the
      R1 cDNA is still taken at the FIXED offset. The TSO is a constant
      RT-primer sequence baked into the chemistry, not read content that
      gates where cDNA starts -- a sequencing error inside the TSO
      doesn't shift where the actual cDNA begins. Counted in
      ``n_tso_mismatch`` for QC visibility, never used to skip the read.

    ``threads`` controls the worker-thread count handed to `pigz` (both
    for decompressing the R1/R2 inputs and compressing the barcode/cDNA
    outputs) when `pigz` is on PATH (see `_pigz_path`). It is PURELY an
    I/O-parallelism knob -- de/compression runs in separate `pigz`
    subprocesses piped into/out of the SAME single-threaded
    record-processing loop below, so the extraction logic, and the order
    records are read and written in, are completely unaffected by this
    value. When `pigz` isn't installed, `threads` is simply unused (the
    Python `gzip` fallback is single-threaded, exactly as before).

    ``mine_r1=False`` emits the R2 record only. That is what a 10x 3' library
    needs: its R1 past the barcode is the poly(dT) capture primer, not cDNA
    (see `detect_r1_layout`).

    Returns a small stats dict: ``n_reads``, ``n_r1_cdna_recovered``,
    ``n_tso_mismatch``.
    """
    barcode_len = cb_len + umi_len
    tso_start = barcode_len
    tso_end = tso_start + len(TSO_SEQ)
    cdna_r1_start = tso_end

    n_reads = 0
    n_r1_cdna = 0
    n_tso_mismatch = 0

    with _open_text_out(out_r1_path, threads=threads) as bc_out, \
            _open_text_out(out_cdna_path, threads=threads) as cdna_out:
        for (r1_name, r1_seq, r1_qual), (_r2_name, r2_seq, r2_qual) in zip(
            _iter_fastq(r1_path, threads=threads), _iter_fastq(r2_path, threads=threads)
        ):
            n_reads += 1
            barcode_seq = r1_seq[:barcode_len]
            barcode_qual = r1_qual[:barcode_len]

            # Record 1: R2 cDNA (always present), + its paired barcode record.
            _write_record(bc_out, f"{r1_name}/r2", barcode_seq, barcode_qual)
            _write_record(cdna_out, f"{r1_name}/r2", r2_seq, r2_qual)

            # Record 2 (conditional): R1 cDNA (post barcode+TSO) + a SECOND
            # barcode record carrying the identical CB+UMI -- required for
            # 1:1 pairing.
            if mine_r1 and len(r1_seq) > cdna_r1_start:
                tso = r1_seq[tso_start:tso_end]
                if tso != TSO_SEQ:
                    n_tso_mismatch += 1
                    logger.debug(
                        "TSO mismatch on read %s (got %r, expected %r); "
                        "still extracting R1 cDNA at the fixed offset",
                        r1_name, tso, TSO_SEQ,
                    )
                r1_cdna_seq = r1_seq[cdna_r1_start:]
                r1_cdna_qual = r1_qual[cdna_r1_start:]
                _write_record(bc_out, f"{r1_name}/r1cdna", barcode_seq, barcode_qual)
                _write_record(cdna_out, f"{r1_name}/r1cdna", r1_cdna_seq, r1_cdna_qual)
                n_r1_cdna += 1

    # A high TSO-mismatch rate almost always means `umi_len` is wrong for this
    # library, and that failure is otherwise quiet: cDNA still gets extracted,
    # just from an offset shifted by however far the UMI length is off, with
    # the same constant TSO bases appended to every UMI. Wrong-but-plausible
    # output is the failure mode this project has been burned by most, so say
    # it at WARNING rather than leaving it in a DEBUG line and a stats key.
    if n_r1_cdna and n_tso_mismatch / n_r1_cdna > 0.5:
        detected, confidence, _n = detect_umi_len(r1_path, cb_len=cb_len)
        hint = (
            f" Detected UMI length {detected} (confidence {confidence:.0%}); "
            f"this run used {umi_len}."
            if detected is not None and detected != umi_len
            else ""
        )
        logger.warning(
            "%.1f%% of R1 reads (%d/%d) do not carry the TSO at the offset "
            "implied by umi_len=%d.%s",
            100.0 * n_tso_mismatch / n_r1_cdna, n_tso_mismatch, n_r1_cdna,
            umi_len, hint,
        )

    return {
        "n_reads": n_reads,
        "n_r1_cdna_recovered": n_r1_cdna,
        "n_tso_mismatch": n_tso_mismatch,
    }
