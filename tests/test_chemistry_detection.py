"""Chemistry (UMI length) must be detected per sample, not assumed per study.

WHY
---
10x 5' v2 uses a 10 bp UMI, v3 uses 12 bp. The CB is 16 bp in both and the TSO
is the same 13 bp string in both, so the TSO's offset in R1 identifies the
chemistry exactly: 26 for v2, 28 for v3.

`extract_reads` already handles both correctly *when told which one it is*. The
gap is that nothing works it out. `_run.py` sets one study-level default of 12,
so a cohort mixing v2 and v3 samples cannot express the difference, and getting
it wrong fails quietly rather than loudly:

  - cDNA is taken from 2 bp off, losing 2 bp of real sequence and gaining 2 bp
    of TSO
  - every UMI gains the same 2 constant TSO bases
  - the barcode FASTQ is 28 bp where the real CB+UMI is 26
  - `n_tso_mismatch` goes to ~100%, but is logged at DEBUG only

Both chemistries are in routine use: a 5' v2 library has the TSO at index 26,
while the packaged default is v3, so a mixed cohort is a normal case.
"""

from __future__ import annotations

import gzip
import random

import pytest

from rebveal._extract import TSO_SEQ, detect_umi_len

CB = "ACGTACGTACGTACGT"          # 16 bp
UMI_V2 = "TTTTAAAACC"            # 10 bp
UMI_V3 = "TTTTAAAACCGG"          # 12 bp
CDNA = "GATTACAGATTACAGATTACAGATTACA"


def _write_fastq(path, reads):
    with gzip.open(path, "wt") as handle:
        for i, seq in enumerate(reads):
            handle.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    return path


def test_tso_offset_identifies_v2(tmp_path):
    reads = [CB + UMI_V2 + TSO_SEQ + CDNA] * 200
    r1 = _write_fastq(tmp_path / "v2_R1.fastq.gz", reads)
    umi_len, conf, n = detect_umi_len(r1)
    assert umi_len == 10, f"v2 read should give a 10 bp UMI, got {umi_len}"
    assert conf > 0.9
    assert n == 200


def test_tso_offset_identifies_v3(tmp_path):
    reads = [CB + UMI_V3 + TSO_SEQ + CDNA] * 200
    r1 = _write_fastq(tmp_path / "v3_R1.fastq.gz", reads)
    umi_len, conf, _ = detect_umi_len(r1)
    assert umi_len == 12, f"v3 read should give a 12 bp UMI, got {umi_len}"
    assert conf > 0.9


def _instrument_like_v2_reads(n: int = 120, seed: int = 20) -> list:
    """Synthetic 60 nt R1 reads laid out the way a sequencer emits 5' v2.

    Every read has its own 16 nt barcode and 10 nt UMI, an `N` no-call at
    cycle 2, the TSO at index 26, the extra template-switch G after it, and
    random cDNA to the end of the read. Seeded, so the file is reproducible.
    """
    rng = random.Random(seed)

    def bases(k: int) -> str:
        return "".join(rng.choice("ACGT") for _ in range(k))

    reads = []
    for _ in range(n):
        barcode = bases(1) + "N" + bases(14)
        tail = "G" + bases(60 - 16 - 10 - len(TSO_SEQ) - 1)
        reads.append(barcode + bases(10) + TSO_SEQ + tail)
    return reads


def test_heterogeneous_60nt_reads_with_tso_at_26_are_v2(tmp_path):
    """Instrument-like R1 (distinct CB/UMI per read, an N call, 60 nt): v2.

    The two tests above repeat one clean read. This one checks that detection
    holds on a realistic 5' v2 layout, where the only thing the reads share
    is the TSO at index 26.
    """
    reads = _instrument_like_v2_reads()
    assert all(len(r) == 60 and r[26:26 + len(TSO_SEQ)] == TSO_SEQ for r in reads)
    r1 = _write_fastq(tmp_path / "v2_instrument_R1.fastq.gz", reads)
    umi_len, conf, _ = detect_umi_len(r1)
    assert umi_len == 10, (
        "A TSO at index 26 is 10x 5' v2. Running it under the packaged v3 "
        "default would take cDNA from the wrong offset and append 2 TSO bases "
        "to every UMI."
    )
    assert conf > 0.9


def test_mixed_chemistry_reports_low_confidence(tmp_path):
    """A file that is genuinely half v2 and half v3 must not be called cleanly.

    Confidence is what lets the caller refuse to guess, instead of silently
    picking the majority and mis-extracting the rest.
    """
    reads = [CB + UMI_V2 + TSO_SEQ + CDNA] * 100 + [CB + UMI_V3 + TSO_SEQ + CDNA] * 100
    r1 = _write_fastq(tmp_path / "mixed_R1.fastq.gz", reads)
    _umi_len, conf, _ = detect_umi_len(r1)
    assert conf <= 0.6, f"a 50/50 mix should not look confident, got {conf}"


def test_no_tso_found_returns_none(tmp_path):
    """Reads with no TSO at all (e.g. 3' chemistry, or a truncated R1)."""
    reads = ["ACGT" * 15] * 50
    r1 = _write_fastq(tmp_path / "none_R1.fastq.gz", reads)
    umi_len, conf, _ = detect_umi_len(r1)
    assert umi_len is None
    assert conf == 0.0


def test_short_r1_has_no_tso_to_find(tmp_path):
    """A 26 bp R1 is barcode-only; there is nothing to detect and that is fine."""
    reads = [CB + UMI_V2] * 50
    r1 = _write_fastq(tmp_path / "short_R1.fastq.gz", reads)
    umi_len, _conf, _ = detect_umi_len(r1)
    assert umi_len is None
