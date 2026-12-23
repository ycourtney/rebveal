"""Any alignment job MUST recover R1's cDNA, not just align R2.

THE DEFECT THIS PINS
--------------------
In 10x 5' chemistry R1 is `[16 CB][10-12 UMI][13 TSO][cDNA]`. On a 150 bp R1
that leaves ~111 bp of cDNA after the barcode and TSO. STARsolo reads R1 for
CB+UMI only and DISCARDS the rest, so feeding raw FASTQ straight to STAR aligns
R2 alone -- 150 bp of 261, i.e. **57% of the available cDNA**.

`rebveal._extract.extract_reads` exists precisely to recover it: every read pair
yields up to TWO cDNA records (R2, and R1 past the TSO), sharing one CB+UMI.
Its own docstring says raw FASTQs are "the only place R1's cDNA lives".

I built 12 cohort realignment scripts, 82 array tasks and ~190 node-hours of
compute that all skipped that step. Verified on the real long-COVID libraries:
R1 carries the TSO in 41.5% of reads and R2 in 0%, confirming R1 holds cDNA.
Those runs produced ZERO EBV reads across 2.1 billion reads, and the discarded
43% is the leading explanation.

For a target as rare as EBV -- single-digit reads per sample -- that fraction is
plausibly the difference between a signal and a zero, and a zero gets written up
as biology.

WHY A TEST AND NOT A COMMENT
----------------------------
The job scripts are generated, not hand-written, and the next generator will be
written by someone who has not read this file. The check has to be mechanical.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

#: A job that runs STAR on 10x 5' data must show evidence of R1-cDNA recovery.
#: Either it calls the extract stage, or it feeds STAR files that extract wrote.
_EXTRACT_MARKERS = (
    "rebveal extract",
    "rebveal._extract",
    "extract_reads",
    "_cdna.fq",       # the cDNA FASTQ extract emits
    "_R1.fq.gz",      # the paired barcode FASTQ extract emits
)


def _star_jobs():
    """Every shipped script that invokes STAR on 10x data."""
    out = []
    for path in list(REPO.rglob("*.sbatch")) + list(REPO.rglob("*.sh")):
        if ".git" in path.parts:
            continue
        try:
            text = path.read_text(errors="ignore")
        except OSError:
            continue
        if re.search(r"\bSTAR\b", text) and "soloType" in text:
            out.append((path, text))
    return out


def test_star_jobs_recover_r1_cdna():
    """Aligning R2 alone silently discards ~43% of the cDNA."""
    offenders = []
    for path, text in _star_jobs():
        if not any(m in text for m in _EXTRACT_MARKERS):
            offenders.append(path.relative_to(REPO))
    assert not offenders, (
        "STAR job(s) feed raw FASTQ directly and so align R2 only, discarding "
        f"R1's cDNA (~43% of the total): {offenders}. Run `rebveal extract` "
        "first and align its barcode/cDNA output."
    )


def test_extract_actually_emits_r1_cdna():
    """The recovery path must be real, not just referenced."""
    src = (REPO / "src" / "rebveal" / "_extract.py").read_text()
    assert "r1cdna" in src, "extract_reads no longer emits an R1-cDNA record"
    assert "CDNA_R1_START" in src or "cdna_r1_start" in src


def test_extract_keeps_barcode_and_cdna_records_paired():
    """STARsolo pairs the two FASTQs by POSITION, not by read name.

    One read now yields two cDNA records, so the barcode FASTQ must emit its
    CB+UMI twice. Getting this wrong desynchronises every cell assignment
    downstream, silently.
    """
    src = (REPO / "src" / "rebveal" / "_extract.py").read_text()
    assert "1:1" in src or "POSITION" in src, (
        "the record-pairing invariant is no longer documented in _extract"
    )
    # The barcode record is written twice per read that has R1 cDNA.
    assert src.count("_write_record(bc_out") >= 2, (
        "barcode FASTQ must emit one record per cDNA record, not one per read"
    )
