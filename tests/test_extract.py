"""Tests for raw-FASTQ extraction (Task 1.2): all reads, R1 cDNA recovery.

*** HARD CUTOVER (user decision, 2026-07-27) ***
`rebveal extract` takes raw R1/R2 FASTQs as its SOLE input. There is no
BAM path anymore: CellRanger's `possorted_genome_bam.bam` never contains
R1's cDNA (only CR/UR tags + R2), so recovering R1[42:] requires the
original sequencer FASTQs. This replaces the old `-f 4` unmapped-only
BAM extraction, which discarded both mapped reads AND all of R1's cDNA.

R1 layout (5' 10x): [1-16 CB][17-28 UMI][29-41 TSO "TTTCTTATATGGG"][42-end cDNA]
R2 is cDNA in its entirety in 5' 10x chemistry.

THE CORRECTNESS TRAP: STARsolo pairs the barcode FASTQ and the cDNA FASTQ
by record POSITION. Since a read now contributes up to two cDNA records
(R2, and R1[42:] when present), the barcode FASTQ must emit the same
barcode read TWICE -- once per cDNA record -- so the two files stay
positionally 1:1 with equal record counts.
"""
from __future__ import annotations

import gzip
from pathlib import Path

from click.testing import CliRunner

from rebveal._extract import CDNA_R1_START, TSO_SEQ, extract_reads

CB = "A" * 16
UMI = "C" * 12
CDNA1 = "GATTACA" * 5  # 35bp
CDNA2 = "TTGGCCAA" * 4  # 32bp
CDNA3 = "AAAAGGGGCCCCTTTT" * 3  # 48bp
R2_SEQ = "ACGTACGTAC" * 9  # 90bp


def _write_fastq(path: Path, records: list[tuple[str, str, str]]) -> None:
    with gzip.open(path, "wt") as f:
        for name, seq, qual in records:
            f.write(f"@{name}\n{seq}\n+\n{qual}\n")


def _read_fastq(path: Path) -> list[tuple[str, str, str]]:
    out = []
    with gzip.open(path, "rt") as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().rstrip("\n")
            f.readline()  # '+'
            qual = f.readline().rstrip("\n")
            out.append((header[1:].strip().split()[0], seq, qual))
    return out


def _r1(cdna: str = "", tso: str = TSO_SEQ) -> tuple[str, str]:
    seq = CB + UMI + tso + cdna
    qual = "I" * len(seq)
    return seq, qual


def test_extract_all_reads_both_cdna_sources(tmp_path):
    """3 read pairs (standing in for what the old BAM/-f4 path would have
    split into 2 mapped + 1 unmapped and silently dropped the mapped two)
    all get extracted -- the whole point of dropping `-f 4`. Every read
    also yields BOTH an R2 cDNA record and an R1[42:] cDNA record."""
    r1_records, r2_records = [], []
    for i, cdna in enumerate([CDNA1, CDNA2, CDNA3]):
        seq, qual = _r1(cdna)
        r1_records.append((f"read{i}", seq, qual))
        r2_records.append((f"read{i}", R2_SEQ, "J" * len(R2_SEQ)))

    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq(r1_path, r1_records)
    _write_fastq(r2_path, r2_records)

    out_bc = tmp_path / "S1_R1.fq.gz"
    out_cdna = tmp_path / "S1_cdna.fq.gz"
    stats = extract_reads(r1_path, r2_path, out_bc, out_cdna)

    assert stats["n_reads"] == 3
    assert stats["n_r1_cdna_recovered"] == 3  # every R1 has cDNA past base 41

    bc = _read_fastq(out_bc)
    cdna = _read_fastq(out_cdna)

    # THE CORRECTNESS TRAP: strict positional 1:1 pairing.
    assert len(bc) == len(cdna) == 6  # 3 reads x 2 cdna records each

    for (bc_name, bc_seq, _bc_qual), (cdna_name, _cdna_seq, _cdna_qual) in zip(bc, cdna):
        assert bc_name == cdna_name, "barcode/cdna records must pair by position+name"
        assert len(bc_seq) == 28
        assert bc_seq[:16] == CB
        assert bc_seq[16:28] == UMI

    # R2-derived cdna records are the full R2 read (5' 10x: R2 IS cDNA).
    r2_derived = [rec for rec in cdna if rec[0].endswith("/r2")]
    assert len(r2_derived) == 3
    assert all(seq == R2_SEQ for _, seq, _ in r2_derived)

    # R1-derived cdna records: TSO stripped, cDNA starts at 1-based base 42.
    r1_derived = [rec for rec in cdna if rec[0].endswith("/r1cdna")]
    assert len(r1_derived) == 3
    for (_, seq, _), exp in zip(r1_derived, [CDNA1, CDNA2, CDNA3]):
        assert seq == exp
    for (_, seq, _), (_, r1_seq, _) in zip(r1_derived, r1_records):
        assert r1_seq[CDNA_R1_START:] == seq  # base-42 landmark
        assert r1_seq[28:41] == TSO_SEQ  # TSO occupied 29-41 and was stripped


def test_extract_short_r1_skips_r1_cdna_keeps_1to1(tmp_path):
    """R1 <=41bp (no cDNA past barcode+TSO): only the R2 record is emitted
    for that read -- one barcode, one cdna record, still 1:1."""
    seq, qual = CB + UMI + TSO_SEQ, "I" * 41  # exactly 41bp: no cDNA left
    assert len(seq) == 41
    r1_records = [("shortread", seq, qual)]
    r2_records = [("shortread", R2_SEQ, "J" * len(R2_SEQ))]

    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq(r1_path, r1_records)
    _write_fastq(r2_path, r2_records)

    out_bc = tmp_path / "S1_R1.fq.gz"
    out_cdna = tmp_path / "S1_cdna.fq.gz"
    stats = extract_reads(r1_path, r2_path, out_bc, out_cdna)

    assert stats["n_reads"] == 1
    assert stats["n_r1_cdna_recovered"] == 0

    bc = _read_fastq(out_bc)
    cdna = _read_fastq(out_cdna)
    assert len(bc) == len(cdna) == 1  # still 1:1, no orphan barcode record
    assert cdna[0][1] == R2_SEQ
    assert cdna[0][0].endswith("/r2")


def test_extract_tso_mismatch_still_takes_fixed_offset(tmp_path):
    """A mutated/mismatched TSO doesn't move where cDNA starts: the offset
    is fixed by the 5' 10x chemistry design, not gated on TSO content."""
    bad_tso = "GGGGGGGGGGGGG"  # 13bp, does not match TTTCTTATATGGG
    seq, qual = _r1(CDNA1, tso=bad_tso)
    r1_records = [("mutread", seq, qual)]
    r2_records = [("mutread", R2_SEQ, "J" * len(R2_SEQ))]

    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq(r1_path, r1_records)
    _write_fastq(r2_path, r2_records)

    out_bc = tmp_path / "S1_R1.fq.gz"
    out_cdna = tmp_path / "S1_cdna.fq.gz"
    stats = extract_reads(r1_path, r2_path, out_bc, out_cdna)

    assert stats["n_tso_mismatch"] == 1
    assert stats["n_r1_cdna_recovered"] == 1  # still extracted at the fixed offset

    cdna = _read_fastq(out_cdna)
    r1_derived = [rec for rec in cdna if rec[0].endswith("/r1cdna")]
    assert r1_derived[0][1] == CDNA1


def test_extract_uncompressed_fastq_input(tmp_path):
    """Plain (non-.gz) FASTQ input is also accepted."""
    seq, qual = _r1(CDNA1)
    r1_path = tmp_path / "raw_R1.fastq"
    r2_path = tmp_path / "raw_R2.fastq"
    r1_path.write_text(f"@readA\n{seq}\n+\n{qual}\n")
    r2_path.write_text(f"@readA\n{R2_SEQ}\n+\n{'J' * len(R2_SEQ)}\n")

    out_bc = tmp_path / "S1_R1.fq.gz"
    out_cdna = tmp_path / "S1_cdna.fq.gz"
    stats = extract_reads(r1_path, r2_path, out_bc, out_cdna)
    assert stats["n_reads"] == 1
    assert len(_read_fastq(out_bc)) == len(_read_fastq(out_cdna)) == 2


def test_cli_extract_help_has_no_bam_option():
    """Hard cutover: --bam must be gone from the CLI entirely."""
    from rebveal import cli

    r = CliRunner().invoke(cli.main, ["extract", "--help"])
    assert r.exit_code == 0
    assert "--bam" not in r.output
    assert "--r1" in r.output and "--r2" in r.output


def test_cli_extract_end_to_end(tmp_path):
    from rebveal import cli

    seq, qual = _r1(CDNA1)
    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq(r1_path, [("readA", seq, qual)])
    _write_fastq(r2_path, [("readA", R2_SEQ, "J" * len(R2_SEQ))])

    out_dir = tmp_path / "out"
    result = CliRunner().invoke(
        cli.main,
        ["extract", "S1", "--r1", str(r1_path), "--r2", str(r2_path),
         "--out-dir", str(out_dir)],
    )
    assert result.exit_code == 0, result.output
    assert (out_dir / "S1_R1.fq.gz").exists()
    assert (out_dir / "S1_cdna.fq.gz").exists()

    bc = _read_fastq(out_dir / "S1_R1.fq.gz")
    cdna = _read_fastq(out_dir / "S1_cdna.fq.gz")
    assert len(bc) == len(cdna) == 2  # R2 + R1cdna for the one read pair
    for (bc_name, bc_seq, _), (cdna_name, _, _) in zip(bc, cdna):
        assert bc_name == cdna_name
        assert bc_seq == CB + UMI


# ---------------------------------------------------------------------------
# 10x 5' v2 chemistry (16bp CB + 10bp UMI, vs v3's 16bp CB + 12bp UMI).
#
# The TSO ("TTTCTTATATGGG", 13bp) and cDNA are at a FIXED offset relative to
# the barcode+UMI, so a 2bp-shorter UMI shifts both by 2bp: barcode R1[:26],
# TSO R1[26:39], cDNA R1[39:] (1-based base 40) -- NOT the v3 28/41/42.
# ---------------------------------------------------------------------------
UMI_V2 = "G" * 10


def _r1_v2(cdna: str = "", tso: str = TSO_SEQ) -> tuple[str, str]:
    seq = CB + UMI_V2 + tso + cdna
    qual = "I" * len(seq)
    return seq, qual


def test_extract_v2_chemistry_16cb_10umi(tmp_path):
    """`extract_reads(..., umi_len=10)` must derive the barcode/TSO/cDNA
    offsets from cb_len+umi_len (26/26-39/39), not the v3-hardcoded
    28/29-41/42. Asserts the EXACT barcode and cDNA sequences."""
    seq, qual = _r1_v2(CDNA1)
    r1_records = [("v2read", seq, qual)]
    r2_records = [("v2read", R2_SEQ, "J" * len(R2_SEQ))]

    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq(r1_path, r1_records)
    _write_fastq(r2_path, r2_records)

    out_bc = tmp_path / "S1_R1.fq.gz"
    out_cdna = tmp_path / "S1_cdna.fq.gz"
    stats = extract_reads(r1_path, r2_path, out_bc, out_cdna, umi_len=10)

    assert stats["n_reads"] == 1
    assert stats["n_r1_cdna_recovered"] == 1

    bc = _read_fastq(out_bc)
    cdna = _read_fastq(out_cdna)
    assert len(bc) == len(cdna) == 2  # R2 + R1cdna, still strictly 1:1

    for (bc_name, bc_seq, _), (cdna_name, _, _) in zip(bc, cdna):
        assert bc_name == cdna_name

    # barcode = R1[:26] (16 CB + 10 UMI), NOT the v3 28bp window.
    assert seq[:26] == CB + UMI_V2
    for _, bc_seq, _ in bc:
        assert bc_seq == CB + UMI_V2
        assert len(bc_seq) == 26

    r2_derived = [rec for rec in cdna if rec[0].endswith("/r2")]
    assert r2_derived[0][1] == R2_SEQ

    r1_derived = [rec for rec in cdna if rec[0].endswith("/r1cdna")]
    assert len(r1_derived) == 1
    assert r1_derived[0][1] == CDNA1
    # Landmark check on the raw R1 itself: TSO at 26-39 (0-based), cDNA from
    # 1-based base 40 (0-based index 39) -- 2bp earlier than v3's base 42.
    assert seq[26:39] == TSO_SEQ
    assert seq[39:] == CDNA1


def test_extract_v2_short_r1_skips_r1_cdna_keeps_1to1(tmp_path):
    """Short-R1 edge case re-verified under v2 offsets: exactly 39bp
    (16 CB + 10 UMI + 13 TSO, no cDNA left) must still emit exactly one
    barcode/cdna record pair, not an orphan barcode record."""
    seq, qual = CB + UMI_V2 + TSO_SEQ, "I" * 39
    assert len(seq) == 39
    r1_records = [("shortread_v2", seq, qual)]
    r2_records = [("shortread_v2", R2_SEQ, "J" * len(R2_SEQ))]

    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq(r1_path, r1_records)
    _write_fastq(r2_path, r2_records)

    out_bc = tmp_path / "S1_R1.fq.gz"
    out_cdna = tmp_path / "S1_cdna.fq.gz"
    stats = extract_reads(r1_path, r2_path, out_bc, out_cdna, umi_len=10)

    assert stats["n_reads"] == 1
    assert stats["n_r1_cdna_recovered"] == 0

    bc = _read_fastq(out_bc)
    cdna = _read_fastq(out_cdna)
    assert len(bc) == len(cdna) == 1  # still 1:1, no orphan barcode record
    assert cdna[0][1] == R2_SEQ
    assert cdna[0][0].endswith("/r2")
    assert bc[0][1] == CB + UMI_V2


def test_extract_v3_default_offsets_unchanged():
    """Regression guard: changing the v3 default arguments by accident
    (e.g. defaulting umi_len to something other than 12) must fail this."""
    assert CDNA_R1_START == 41
    assert TSO_SEQ == "TTTCTTATATGGG"


def test_cli_extract_umi_len_option_drives_v2_offsets(tmp_path):
    """`rebveal extract --umi-len 10` must actually drive the extraction
    offsets (not just be accepted and ignored) -- the emitted barcode FASTQ
    must be 26bp (16 CB + 10 UMI), not the v3-default 28bp."""
    from rebveal import cli

    seq, qual = _r1_v2(CDNA1)
    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq(r1_path, [("readA", seq, qual)])
    _write_fastq(r2_path, [("readA", R2_SEQ, "J" * len(R2_SEQ))])

    out_dir = tmp_path / "out"
    result = CliRunner().invoke(
        cli.main,
        ["extract", "S1", "--r1", str(r1_path), "--r2", str(r2_path),
         "--out-dir", str(out_dir), "--umi-len", "10"],
    )
    assert result.exit_code == 0, result.output

    bc = _read_fastq(out_dir / "S1_R1.fq.gz")
    cdna = _read_fastq(out_dir / "S1_cdna.fq.gz")
    assert len(bc) == len(cdna) == 2
    assert bc[0][1] == CB + UMI_V2
    r1_derived = [rec for rec in cdna if rec[0].endswith("/r1cdna")]
    assert r1_derived[0][1] == CDNA1


def test_cli_extract_umi_len_default_still_v3(tmp_path):
    """Omitting --umi-len must preserve v3 behavior (28bp barcode) -- a
    None default must map to 12, not silently break existing v3 callers."""
    from rebveal import cli

    seq, qual = _r1(CDNA1)
    r1_path = tmp_path / "raw_R1.fq.gz"
    r2_path = tmp_path / "raw_R2.fq.gz"
    _write_fastq(r1_path, [("readA", seq, qual)])
    _write_fastq(r2_path, [("readA", R2_SEQ, "J" * len(R2_SEQ))])

    out_dir = tmp_path / "out"
    result = CliRunner().invoke(
        cli.main,
        ["extract", "S1", "--r1", str(r1_path), "--r2", str(r2_path),
         "--out-dir", str(out_dir)],
    )
    assert result.exit_code == 0, result.output
    bc = _read_fastq(out_dir / "S1_R1.fq.gz")
    assert bc[0][1] == CB + UMI  # 28bp, v3 default preserved
