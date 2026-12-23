"""The reference FASTA `_build` picks must describe the contig the reads are on.

WHY
---
Splice-motif strand assignment is the only way to separate BART (`+`) from
BALF5/4/3 (`-`) in an effectively-unstranded library, and it is keyed on contig
name: `count_bam` looks the read's contig up in the FASTA it loaded and skips
the motif path when there is no sequence for it.

Both packaged references exist -- `NC_007605.fna` (contig `NC_007605.1`) and
`V01555.2.fna` (contig `V01555.2`) -- and every real BAM in this study is on
`V01555.2` / `EBV_DEL` / `V01555_TRJUNC`, the star_RESCUE substrate. Resolving
the FASTA by filename alone therefore handed `count_bam` a reference for a
contig no read is on, and the motif path silently never ran.

Measured on the real substrate before this was fixed:

    LCL2.bam, GTF on V01555.2, `_build` default FASTA resolution
      -> reference_fasta = NC_007605.fna, n_strand_from_motif = 0
    LCL2.bam, same GTF, FASTA forced to V01555.2.fna
      -> n_strand_from_motif = 46,195   (library is 54.0% stranded = UNSTRANDED)

Same BAM, 2,097 reads change gene assignment between those two runs. A silent
zero here is indistinguishable from "this library had no spliced reads", which
is why the mismatch has to be loud rather than merely correct.
"""
from __future__ import annotations

import logging
from pathlib import Path

import pysam
import pytest

from rebveal._build_pickle import (
    _load_contig_seqs,
    count_bam,
    load_gtf_intervals,
)


# --------------------------------------------------------------------------- #
# Fixtures: a spliced read on a named contig, and a matching FASTA.
# --------------------------------------------------------------------------- #

# One GT..AG intron at 0-based [100, 140). Exons either side are 60 bp, so each
# read block clears DEFAULT_MIN_M = 50.
_CONTIG_SEQ = (
    "A" * 100          # exon 1, 0..100
    + "GT" + "C" * 36 + "AG"   # intron 100..140
    + "T" * 100        # exon 2, 140..240
)


def _write_fasta(path: Path, name: str, seq: str) -> Path:
    path.write_text(f">{name} some description\n{seq}\n")
    return path


def _write_spliced_bam(path: Path, contig: str) -> Path:
    """One primary read spanning the GT..AG intron, with CB/UB tags."""
    header = {"HD": {"VN": "1.6"},
              "SQ": [{"SN": contig, "LN": len(_CONTIG_SEQ)}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        a = pysam.AlignedSegment()
        a.query_name = "spliced"
        a.reference_id = 0
        a.reference_start = 40          # 60M 40N 60M -> blocks (40,100),(140,200)
        a.mapping_quality = 255
        a.cigartuples = [(0, 60), (3, 40), (0, 60)]
        a.query_sequence = "ACGT" * 30
        a.flag = 0
        a.set_tag("CB", "AAACCCAAAGAAACCC")
        a.set_tag("UB", "TTTTGGGGCCCC")
        out.write(a)
    pysam.index(str(path))
    return path


def _write_gtf(path: Path, contig: str) -> Path:
    """One `-` gene covering both exons, so a `+` motif call is visible."""
    path.write_text(
        f'{contig}\ttest\texon\t41\t100\t.\t+\t.\tgene_id "PLUSGENE"; gene_name "PLUSGENE";\n'
        f'{contig}\ttest\texon\t141\t200\t.\t+\t.\tgene_id "PLUSGENE"; gene_name "PLUSGENE";\n'
    )
    return path


# --------------------------------------------------------------------------- #
# 1. count_bam must say so when the FASTA describes a different contig
# --------------------------------------------------------------------------- #


def test_count_bam_fires_the_motif_path_when_the_fasta_matches(tmp_path: Path):
    """Control: right contig, motif fires. Without this the next test is vacuous."""
    bam = _write_spliced_bam(tmp_path / "s.bam", "V01555.2")
    gtf = _write_gtf(tmp_path / "s.gtf", "V01555.2")
    fa = _write_fasta(tmp_path / "s.fna", "V01555.2", _CONTIG_SEQ)

    _counts, stats = count_bam(
        bam, load_gtf_intervals(gtf), ebv_contigs=["V01555.2"],
        reference_fasta=fa,
    )
    assert stats["n_strand_from_motif"] == 1, (
        "the control case must fire the motif path, else the mismatch test "
        f"below proves nothing. stats={stats}"
    )
    assert stats.get("n_motif_no_contig_seq", 0) == 0


def test_count_bam_counts_reads_whose_contig_has_no_sequence(tmp_path: Path):
    """A FASTA for the wrong contig must leave a countable trace, not a zero.

    `n_strand_from_motif == 0` alone cannot distinguish "no spliced reads" from
    "loaded a reference for a contig nothing is aligned to".
    """
    bam = _write_spliced_bam(tmp_path / "s.bam", "V01555.2")
    gtf = _write_gtf(tmp_path / "s.gtf", "V01555.2")
    # Right sequence, WRONG name -- exactly the packaged-NC_007605 situation.
    fa = _write_fasta(tmp_path / "wrong.fna", "NC_007605.1", _CONTIG_SEQ)

    _counts, stats = count_bam(
        bam, load_gtf_intervals(gtf), ebv_contigs=["V01555.2"],
        reference_fasta=fa,
    )
    assert stats["n_strand_from_motif"] == 0
    assert stats["n_motif_no_contig_seq"] == 1, (
        "a read whose contig is absent from the reference FASTA must be "
        f"counted, so the silent zero is diagnosable. stats={stats}"
    )


def test_count_bam_warns_when_the_fasta_covers_no_annotated_contig(
    tmp_path: Path, caplog
):
    bam = _write_spliced_bam(tmp_path / "s.bam", "V01555.2")
    gtf = _write_gtf(tmp_path / "s.gtf", "V01555.2")
    fa = _write_fasta(tmp_path / "wrong.fna", "NC_007605.1", _CONTIG_SEQ)

    with caplog.at_level(logging.WARNING, logger="rebveal._build_pickle"):
        count_bam(bam, load_gtf_intervals(gtf), ebv_contigs=["V01555.2"],
                  reference_fasta=fa)

    text = caplog.text
    assert "V01555.2" in text and "NC_007605.1" in text, (
        "the warning must name both what the annotation expects and what the "
        f"FASTA actually provides. Got: {text!r}"
    )


# --------------------------------------------------------------------------- #
# 2. count_bam must accept more than one FASTA
# --------------------------------------------------------------------------- #


def test_count_bam_accepts_several_reference_fastas(tmp_path: Path):
    """The rescue substrate is three contigs in three packaged files."""
    bam = _write_spliced_bam(tmp_path / "s.bam", "V01555.2")
    gtf = _write_gtf(tmp_path / "s.gtf", "V01555.2")
    other = _write_fasta(tmp_path / "other.fna", "EBV_DEL", "ACGT" * 10)
    right = _write_fasta(tmp_path / "right.fna", "V01555.2", _CONTIG_SEQ)

    _counts, stats = count_bam(
        bam, load_gtf_intervals(gtf), ebv_contigs=["V01555.2"],
        reference_fasta=[other, right],
    )
    assert stats["n_strand_from_motif"] == 1, (
        f"both FASTAs should be loaded and merged. stats={stats}"
    )


# --------------------------------------------------------------------------- #
# 3. _build must resolve a FASTA that covers the GTF's contig
# --------------------------------------------------------------------------- #


def test_build_resolves_a_fasta_covering_the_v01555_gtf(tmp_path: Path, monkeypatch):
    """The real substrate is V01555.2. `_build` must not hand back NC_007605."""
    import rebveal._run as R
    from rebveal._build_pickle import DEFAULT_GTF

    seen = {}
    monkeypatch.setattr(
        "rebveal._build_pickle.build_cohort_pickle",
        lambda samples, intervals, out_path, **kw: seen.update(kw) or {},
    )
    v_gtf = DEFAULT_GTF.parent / "ebv_v01555.2.gtf"
    assert v_gtf.exists(), "packaged V01555.2 GTF is missing"

    R._build([("S1", str(tmp_path / "s.bam"))], str(tmp_path / "o.pkl"), False,
             gtf=str(v_gtf))

    chosen = seen.get("reference_fasta")
    assert chosen is not None, "no reference FASTA resolved at all"
    paths = chosen if isinstance(chosen, (list, tuple)) else [chosen]
    covered = set()
    for p in paths:
        covered |= set(_load_contig_seqs(Path(p)))
    assert "V01555.2" in covered, (
        "_build resolved a reference FASTA that does not contain the contig "
        f"the GTF annotates. resolved={paths}, contigs={sorted(covered)}"
    )


def test_build_resolves_nc007605_for_the_packaged_default_gtf(tmp_path: Path, monkeypatch):
    """The default path must keep working: NC_007605 GTF -> NC_007605 sequence."""
    import rebveal._run as R

    seen = {}
    monkeypatch.setattr(
        "rebveal._build_pickle.build_cohort_pickle",
        lambda samples, intervals, out_path, **kw: seen.update(kw) or {},
    )
    R._build([("S1", str(tmp_path / "s.bam"))], str(tmp_path / "o.pkl"), False)

    chosen = seen.get("reference_fasta")
    assert chosen is not None
    paths = chosen if isinstance(chosen, (list, tuple)) else [chosen]
    covered = set()
    for p in paths:
        covered |= set(_load_contig_seqs(Path(p)))
    assert "NC_007605.1" in covered, f"resolved={paths}, contigs={sorted(covered)}"


def test_build_prefers_an_explicit_ref_fasta(tmp_path: Path, monkeypatch):
    import rebveal._run as R

    seen = {}
    monkeypatch.setattr(
        "rebveal._build_pickle.build_cohort_pickle",
        lambda samples, intervals, out_path, **kw: seen.update(kw) or {},
    )
    mine = _write_fasta(tmp_path / "mine.fna", "NC_007605.1", "ACGT" * 10)
    R._build([("S1", str(tmp_path / "s.bam"))], str(tmp_path / "o.pkl"), False,
             ref_fasta=str(mine))
    assert Path(seen["reference_fasta"]) == mine


def test_build_pickle_cli_also_resolves_a_reference_fasta(tmp_path, monkeypatch):
    """The standalone builder is what the BAM builder demo and cluster jobs call.

    Wiring only `rebveal run` is how splice-motif strand became dead code the
    first time; two entry points that resolve differently is the same defect.
    """
    import rebveal._build_pickle as BP

    bam = _write_spliced_bam(tmp_path / "s.bam", "V01555.2")
    gtf = _write_gtf(tmp_path / "s.gtf", "V01555.2")

    seen = {}
    real = BP.build_cohort_pickle
    monkeypatch.setattr(
        BP, "build_cohort_pickle",
        lambda **kw: seen.update(kw) or real(**{k: v for k, v in kw.items()}),
    )
    rc = BP.main([
        "--bam", str(bam), "--sample-id", "S1",
        "--out", str(tmp_path / "o.pkl"), "--gtf", str(gtf),
        "--ebv-contig", "V01555.2",
    ])
    assert rc == 0, "the standalone builder should exit 0 on a valid BAM"
    chosen = seen.get("reference_fasta")
    assert chosen, "the standalone builder resolved no reference FASTA at all"
    covered = set()
    for p in (chosen if isinstance(chosen, (list, tuple)) else [chosen]):
        covered |= set(_load_contig_seqs(Path(p)))
    assert "V01555.2" in covered, f"resolved={chosen}, contigs={sorted(covered)}"


def test_build_pickle_cli_honours_an_explicit_reference_fasta(tmp_path, monkeypatch):
    import rebveal._build_pickle as BP

    bam = _write_spliced_bam(tmp_path / "s.bam", "V01555.2")
    gtf = _write_gtf(tmp_path / "s.gtf", "V01555.2")
    mine = _write_fasta(tmp_path / "mine.fna", "V01555.2", _CONTIG_SEQ)

    seen = {}
    real = BP.build_cohort_pickle
    monkeypatch.setattr(
        BP, "build_cohort_pickle",
        lambda **kw: seen.update(kw) or real(**kw),
    )
    BP.main([
        "--bam", str(bam), "--sample-id", "S1",
        "--out", str(tmp_path / "o.pkl"), "--gtf", str(gtf),
        "--ebv-contig", "V01555.2", "--reference-fasta", str(mine),
    ])
    assert [Path(p) for p in seen["reference_fasta"]] == [mine]


# --------------------------------------------------------------------------- #
# 4. The strand decision has to be visible in the log
# --------------------------------------------------------------------------- #


def test_build_cohort_pickle_logs_the_strand_decision(tmp_path: Path, caplog):
    """`n_strand_from_motif` was computed and then thrown away.

    Nothing logged it and nothing persisted it, so "is the motif path firing?"
    was unanswerable from a run's output.
    """
    from rebveal._build_pickle import build_cohort_pickle

    bam = _write_spliced_bam(tmp_path / "s.bam", "V01555.2")
    gtf = _write_gtf(tmp_path / "s.gtf", "V01555.2")
    fa = _write_fasta(tmp_path / "s.fna", "V01555.2", _CONTIG_SEQ)

    with caplog.at_level(logging.INFO, logger="rebveal._build_pickle"):
        build_cohort_pickle(
            [("S1", bam)], load_gtf_intervals(gtf), tmp_path / "o.pkl",
            ebv_contigs=["V01555.2"], reference_fasta=fa,
        )

    assert "motif_strand=1" in caplog.text, (
        "the per-sample log must report HOW MANY reads got their strand from "
        "the splice motif -- a bare 'loaded N contig sequences' line does not "
        f"answer whether the path fired. Got: {caplog.text!r}"
    )
    assert "strand_filter=" in caplog.text, (
        f"the strand filter actually applied must be logged. Got: {caplog.text!r}"
    )


# --------------------------------------------------------------------------- #
# 5. The packaged references must actually cover the study's contigs
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("contig", ["NC_007605.1", "V01555.2", "EBV_DEL",
                                    "V01555_TRJUNC"])
def test_every_default_ebv_contig_has_a_packaged_sequence(contig):
    """Otherwise the motif path is structurally unreachable for that contig."""
    from rebveal._run import _packaged_contig_fastas

    covered = {}
    for name, path in _packaged_contig_fastas().items():
        covered[name] = path
    assert contig in covered, (
        f"no packaged FASTA provides {contig!r}; splice-motif strand can "
        f"never fire for reads on it. Have: {sorted(covered)}"
    )
