"""A UMI copied from the reference is counted, reported, and collapsed.

Some R1 reads hold the cell barcode followed directly by transcript sequence.
The bases `rebveal extract` takes as the UMI are then the reference sequence
13 bases (one TSO length) upstream of the recovered R1 cDNA. The build counts
those molecules per library, writes the count to the sidecar and warns once.
"""
from __future__ import annotations

import json
import logging
import random
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pysam
import pytest

from rebveal._build_pickle import build_cohort_pickle, count_bam, load_gtf_intervals, sidecar_path
from rebveal._templated_umi import (
    SIDECAR_KEY,
    TSO_SLOT_LEN,
    TemplatedUmiScan,
    chance_match_rate,
    collapse_templated,
    count_molecules,
    upstream_reference,
    warn_if_templated,
)

CONTIG = "NC_007605.1"
CONTIG_LEN = 6_000
GENE_START, GENE_END = 0, 6_000
BARCODE = "ACGTACGTACGTACGT"
UMI_LEN = 10
R2_LEN = 150
R1_LEN = R2_LEN - len(BARCODE) - UMI_LEN - TSO_SLOT_LEN      # 111
REVERSE = 0x10
M, S = 0, 4

_rng = random.Random(42)
SEQ = "".join(_rng.choice("ACGT") for _ in range(CONTIG_LEN))
_COMP = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _templated_umi(start: int, end: int, reverse: bool, clip: int = 0) -> str:
    """The reference bases a barcode-then-transcript R1 would yield as UMI."""
    if reverse:
        lo = end + clip + TSO_SLOT_LEN
        return _rc(SEQ[lo:lo + UMI_LEN])
    hi = start - clip - TSO_SLOT_LEN
    return SEQ[hi - UMI_LEN:hi]


def _other_umi(umi: str) -> str:
    """A UMI 2 or more mismatches away from `umi` (here, every base changed)."""
    return umi.translate(str.maketrans("ACGT", "CATG"))


#: (name, start, flag, cigartuples, umi)
Aln = Tuple[str, int, int, List[Tuple[int, int]], str]


def _r1(name: str, start: int, umi: str, flag: int = 0,
        cigar: Optional[List[Tuple[int, int]]] = None) -> Aln:
    return (name, start, flag, cigar or [(M, R1_LEN)], umi)


def _r2(name: str, start: int, umi: str, flag: int = REVERSE) -> Aln:
    return (name, start, flag, [(M, R2_LEN)], umi)


def _write_inputs(tmp_path: Path, alns: Sequence[Aln]) -> Tuple[Path, Path, Path]:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">{CONTIG}\n{SEQ}\n")
    gtf = tmp_path / "mini.gtf"
    gtf.write_text(f'{CONTIG}\ttest\texon\t{GENE_START + 1}\t{GENE_END}\t.\t+\t.\t'
                   'gene_id "EBER1"; gene_name "EBER1";\n')
    bam = tmp_path / "mini.bam"
    header = {"HD": {"VN": "1.6", "SO": "unsorted"},
              "SQ": [{"SN": CONTIG, "LN": CONTIG_LEN}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for name, start, flag, cigar, umi in alns:
            a = pysam.AlignedSegment()
            a.query_name = name
            a.reference_id = 0
            a.reference_start = start
            a.mapping_quality = 255
            a.cigartuples = cigar
            a.query_sequence = "A" * sum(n for _op, n in cigar)
            a.flag = flag
            a.set_tag("CB", BARCODE + "-1")
            a.set_tag("UB", umi)
            out.write(a)
    return bam, gtf, fasta


def _count(tmp_path: Path, alns: Sequence[Aln], with_reference: bool = True
           ) -> Tuple[Dict, Dict]:
    bam, gtf, fasta = _write_inputs(tmp_path, alns)
    return count_bam(bam, load_gtf_intervals(gtf), mask_bed=None,
                     strand_mode="unstranded",
                     reference_fasta=fasta if with_reference else None)


# --------------------------------------------------------------------------
# the upstream window
# --------------------------------------------------------------------------
def test_upstream_window_on_the_forward_strand() -> None:
    got = upstream_reference(SEQ, 1000, 1111, [(M, 111)], False, 13, 10)
    assert got == SEQ[977:987]


def test_upstream_window_on_the_reverse_strand_is_reverse_complemented() -> None:
    got = upstream_reference(SEQ, 1000, 1111, [(M, 111)], True, 13, 10)
    assert got == _rc(SEQ[1124:1134])


def test_a_soft_clip_at_the_5_prime_end_moves_the_window_outward() -> None:
    fwd = upstream_reference(SEQ, 1000, 1106, [(S, 5), (M, 106)], False, 13, 10)
    assert fwd == SEQ[972:982]
    rev = upstream_reference(SEQ, 1000, 1106, [(M, 106), (S, 5)], True, 13, 10)
    assert rev == _rc(SEQ[1124:1134])


def test_a_soft_clip_at_the_3_prime_end_is_ignored() -> None:
    fwd = upstream_reference(SEQ, 1000, 1106, [(M, 106), (S, 5)], False, 13, 10)
    assert fwd == SEQ[977:987]
    rev = upstream_reference(SEQ, 1000, 1106, [(S, 5), (M, 106)], True, 13, 10)
    assert rev == _rc(SEQ[1119:1129])


def test_a_window_past_either_contig_edge_is_none() -> None:
    assert upstream_reference(SEQ, 22, 133, [(M, 111)], False, 13, 10) is None
    assert upstream_reference(SEQ, 23, 134, [(M, 111)], False, 13, 10) == SEQ[:10]
    end = CONTIG_LEN - 22
    assert upstream_reference(SEQ, end - 111, end, [(M, 111)], True, 13, 10) is None
    end = CONTIG_LEN - 23
    assert upstream_reference(SEQ, end - 111, end, [(M, 111)], True, 13, 10) == _rc(SEQ[-10:])


def test_chance_rate_for_a_10_base_umi_with_1_mismatch() -> None:
    assert chance_match_rate(10, 1) == pytest.approx(31 / 4 ** 10)
    assert chance_match_rate(0) == 0.0


# --------------------------------------------------------------------------
# counting through the build
# --------------------------------------------------------------------------
def test_positive_a_templated_umi_is_counted(tmp_path: Path) -> None:
    umi = _templated_umi(1000, 1000 + R1_LEN, False)
    _counts, stats = _count(tmp_path, [_r1("f1", 1000, umi), _r2("f1", 1040, umi)])
    got = stats[SIDECAR_KEY]
    assert got["measured"] is True
    assert got["r1_derived_identified"] is True
    assert got["r1_cdna_length"] == R1_LEN
    assert got["n_alignments_tested"] == 1
    assert got["n_templated_alignments"] == 1
    assert got["n_templated_molecules"] == 1
    assert got["n_molecules"] == 1
    assert got["fraction_templated"] == 1.0


def test_negative_a_random_umi_is_not_counted(tmp_path: Path) -> None:
    umi = _other_umi(_templated_umi(1000, 1000 + R1_LEN, False))
    _counts, stats = _count(tmp_path, [_r1("f1", 1000, umi), _r2("f1", 1040, umi)])
    got = stats[SIDECAR_KEY]
    assert got["measured"] is True
    assert got["n_templated_molecules"] == 0
    assert got["fraction_templated"] == 0.0


def test_minus_strand_templated_umi_is_counted(tmp_path: Path) -> None:
    umi = _templated_umi(2000, 2000 + R1_LEN, True)
    _counts, stats = _count(tmp_path, [_r1("f1", 2000, umi, flag=REVERSE),
                                       _r2("f1", 1900, umi, flag=0)])
    assert stats[SIDECAR_KEY]["n_templated_molecules"] == 1
    # the forward-strand window at the same place does not match
    wrong = _templated_umi(2000, 2000 + R1_LEN, False)
    assert wrong != umi


def test_soft_clipped_templated_umi_is_counted(tmp_path: Path) -> None:
    cigar = [(S, 4), (M, R1_LEN - 4)]
    umi = _templated_umi(1004, 1004 + R1_LEN - 4, False, clip=4)
    assert umi == _templated_umi(1000, 1000 + R1_LEN, False)
    _counts, stats = _count(tmp_path, [_r1("f1", 1004, umi, cigar=cigar),
                                       _r2("f1", 1040, umi)])
    assert stats[SIDECAR_KEY]["n_templated_molecules"] == 1


def test_one_mismatch_still_matches_and_two_do_not(tmp_path: Path) -> None:
    umi = _templated_umi(1000, 1000 + R1_LEN, False)
    flip = {"A": "C", "C": "G", "G": "T", "T": "A"}
    one = flip[umi[0]] + umi[1:]
    two = flip[umi[0]] + flip[umi[1]] + umi[2:]
    _counts, stats = _count(tmp_path, [
        _r1("f1", 1000, one), _r2("f1", 1040, one),
        _r1("f2", 1000, two), _r2("f2", 1040, two)])
    got = stats[SIDECAR_KEY]
    assert got["n_templated_molecules"] == 1
    assert got["n_molecules"] == 2
    assert got["fraction_templated"] == 0.5


def test_contig_edge_alignment_is_not_tested(tmp_path: Path) -> None:
    # 10 bases upstream of the UMI window would start before base 0.
    umi = "ACGTACGTAC"
    _counts, stats = _count(tmp_path, [_r1("f1", 5, umi), _r2("f1", 60, umi)])
    got = stats[SIDECAR_KEY]
    assert got["n_alignments_tested"] == 0
    assert got["n_templated_molecules"] == 0
    assert got["n_molecules"] == 1


def test_an_r2_alignment_that_matches_by_position_is_not_counted(tmp_path: Path) -> None:
    """With R1-derived reads identified, a full-length read is never a hit."""
    r2_umi = SEQ[1000 - TSO_SLOT_LEN - UMI_LEN:1000 - TSO_SLOT_LEN]
    r1_umi = _other_umi(_templated_umi(3000, 3000 + R1_LEN, False))
    _counts, stats = _count(tmp_path, [
        _r2("f1", 1000, r2_umi, flag=0),
        _r1("f2", 3000, r1_umi), _r2("f2", 3040, r1_umi)])
    got = stats[SIDECAR_KEY]
    assert got["r1_derived_identified"] is True
    assert got["n_templated_molecules"] == 0


def test_without_a_second_read_length_every_alignment_is_tested(tmp_path: Path) -> None:
    umi = _templated_umi(1000, 1000 + R1_LEN, False)
    _counts, stats = _count(tmp_path, [_r1("f1", 1000, umi)])
    got = stats[SIDECAR_KEY]
    assert got["r1_derived_identified"] is False
    assert got["r1_cdna_length"] is None
    assert got["n_templated_molecules"] == 1


def test_all_fragments_of_one_molecule_count_one_molecule(tmp_path: Path) -> None:
    umi = _templated_umi(1000, 1000 + R1_LEN, False)
    alns = [a for i in range(3) for a in (_r1(f"f{i}", 1000, umi),
                                          _r2(f"f{i}", 1040 + i, umi))]
    _counts, stats = _count(tmp_path, alns)
    got = stats[SIDECAR_KEY]
    assert got["n_templated_molecules"] == 1
    assert got["n_templated_alignments"] == 3


def test_without_a_reference_the_diagnostic_is_not_measured(tmp_path: Path) -> None:
    umi = _templated_umi(1000, 1000 + R1_LEN, False)
    _counts, stats = _count(tmp_path, [_r1("f1", 1000, umi)], with_reference=False)
    assert stats[SIDECAR_KEY] is None


def test_the_diagnostic_changes_no_count(tmp_path: Path) -> None:
    umi = _templated_umi(1000, 1000 + R1_LEN, False)
    clean = _other_umi(umi)
    alns = [_r1("f1", 1000, umi), _r2("f1", 1040, umi),
            _r1("f2", 1000, clean), _r2("f2", 1040, clean), _r2("f3", 1500, clean)]
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    with_ref, stats = _count(tmp_path / "a", alns, with_reference=True)
    without_ref, _ = _count(tmp_path / "b", alns, with_reference=False)
    assert stats[SIDECAR_KEY]["n_templated_molecules"] == 1
    assert with_ref == without_ref
    assert with_ref[0.1][BARCODE]["EBER1"] == {umi: 1, clean: 2}


# --------------------------------------------------------------------------
# sidecar and warning
# --------------------------------------------------------------------------
def _build(tmp_path: Path, alns: Sequence[Aln]) -> Path:
    bam, gtf, fasta = _write_inputs(tmp_path, alns)
    out = tmp_path / "rebveal_cell_genes.pkl"
    build_cohort_pickle([("S1", bam)], load_gtf_intervals(gtf), out, mask_bed=None,
                        strand_mode="unstranded", reference_fasta=fasta)
    return out


def test_the_sidecar_records_count_and_fraction(tmp_path: Path) -> None:
    umi = _templated_umi(1000, 1000 + R1_LEN, False)
    clean = _other_umi(umi)
    out = _build(tmp_path, [_r1("f1", 1000, umi), _r2("f1", 1040, umi),
                            _r1("f2", 1000, clean), _r2("f2", 1040, clean)])
    rec = json.loads(sidecar_path(out).read_text())["libraries"]["S1"][SIDECAR_KEY]
    assert rec["n_templated_molecules"] == 1
    assert rec["n_molecules"] == 2
    assert rec["fraction_templated"] == 0.5
    assert rec["umi_to_cdna_gap"] == 13


def test_one_warning_line_when_non_zero(tmp_path: Path,
                                        caplog: pytest.LogCaptureFixture) -> None:
    umi = _templated_umi(1000, 1000 + R1_LEN, False)
    with caplog.at_level(logging.WARNING, logger="rebveal._templated_umi"):
        _build(tmp_path, [_r1("f1", 1000, umi), _r2("f1", 1040, umi)])
    lines = [r for r in caplog.records if r.name == "rebveal._templated_umi"]
    assert len(lines) == 1
    assert "1 of 1 molecules" in lines[0].getMessage()
    assert "counted as a single molecule" in lines[0].getMessage()


def test_no_warning_when_zero(tmp_path: Path,
                              caplog: pytest.LogCaptureFixture) -> None:
    umi = _other_umi(_templated_umi(1000, 1000 + R1_LEN, False))
    with caplog.at_level(logging.WARNING, logger="rebveal._templated_umi"):
        _build(tmp_path, [_r1("f1", 1000, umi), _r2("f1", 1040, umi)])
    assert not [r for r in caplog.records if r.name == "rebveal._templated_umi"]


# --------------------------------------------------------------------------
# the scan object
# --------------------------------------------------------------------------
def test_scan_with_no_alignments_reports_not_measured() -> None:
    got = TemplatedUmiScan().summary(0)
    assert got["measured"] is False
    assert got["n_templated_molecules"] == 0
    assert got["fraction_templated"] == 0.0
    assert warn_if_templated("lib", got) is False


def test_scan_skips_a_contig_with_no_sequence() -> None:
    scan = TemplatedUmiScan()
    assert scan.add(BARCODE, "ACGTACGTAC", None, 1000, 1111, [(M, 111)], False, 111) is False
    assert scan.summary(1)["n_alignments_tested"] == 0


def test_count_molecules_counts_a_umi_under_two_genes_once() -> None:
    counts = {"C1": {"BART": {"AAA": 2, "CCC": 1}, "BALF3": {"AAA": 2}},
              "C2": {"EBER1": {"AAA": 1}}}
    assert count_molecules(counts) == 3


class TestCollapseTemplated:
    """Collapsing a cell's templated UMIs of one gene to a single molecule."""

    def test_group_of_three_becomes_one_and_keeps_best_support(self):
        counts = {"BC": {"BART": {"a": 9, "b": 8, "c": 2}}}
        out, groups = collapse_templated(
            counts, {("BC", "a"), ("BC", "b"), ("BC", "c")})
        assert out == {"BC": {"BART": {"a": 9}}}
        assert groups[0]["n_removed"] == 2
        assert groups[0]["kept"] == "a"
        assert groups[0]["read_support"] == 9

    def test_read_support_is_the_max_not_the_sum(self):
        # Summing would let a group of one-read molecules clear a read floor
        # that no molecule in it clears on its own.
        out, _ = collapse_templated(
            {"BC": {"BART": {"a": 1, "b": 1, "c": 1}}},
            {("BC", "a"), ("BC", "b"), ("BC", "c")})
        assert out == {"BC": {"BART": {"c": 1}}}  # tie, so sort order decides
        assert sum(out["BC"]["BART"].values()) == 1

    def test_lone_flagged_molecule_is_left_alone(self):
        # This is what protects the screen's chance hits: a real UMI matches
        # the reference about once per thousand tested alignments.
        counts = {"BC": {"BART": {"only": 3, "other": 4}}}
        out, groups = collapse_templated(counts, {("BC", "only")})
        assert out == {"BC": {"BART": {"only": 3, "other": 4}}}
        assert groups == []

    def test_genuine_umis_of_the_same_gene_survive(self):
        out, _ = collapse_templated(
            {"BC": {"BART": {"t1": 5, "t2": 4, "real": 7}}},
            {("BC", "t1"), ("BC", "t2")})
        assert out["BC"]["BART"]["real"] == 7
        assert len(out["BC"]["BART"]) == 2

    def test_groups_are_per_gene_not_per_cell(self):
        out, groups = collapse_templated(
            {"BC": {"BART": {"a": 2, "b": 3}, "BILF1": {"c": 4, "d": 5}}},
            {("BC", x) for x in "abcd"})
        assert out == {"BC": {"BART": {"b": 3}, "BILF1": {"d": 5}}}
        assert len(groups) == 2

    def test_groups_are_per_cell_not_pooled(self):
        out, groups = collapse_templated(
            {"BC1": {"BART": {"a": 2}}, "BC2": {"BART": {"b": 3}}},
            {("BC1", "a"), ("BC2", "b")})
        assert out == {"BC1": {"BART": {"a": 2}}, "BC2": {"BART": {"b": 3}}}
        assert groups == []

    def test_no_flags_returns_the_input_unchanged(self):
        counts = {"BC": {"BART": {"a": 1}}}
        out, groups = collapse_templated(counts, set())
        assert out is counts
        assert groups == []

    def test_input_is_not_mutated(self):
        counts = {"BC": {"BART": {"a": 9, "b": 8}}}
        collapse_templated(counts, {("BC", "a"), ("BC", "b")})
        assert counts == {"BC": {"BART": {"a": 9, "b": 8}}}

    def test_tie_on_support_breaks_by_sort_order(self):
        # Dict order must not decide which UMI survives.
        forward, _ = collapse_templated(
            {"BC": {"BART": {"a": 4, "z": 4}}}, {("BC", "a"), ("BC", "z")})
        reverse, _ = collapse_templated(
            {"BC": {"BART": {"z": 4, "a": 4}}}, {("BC", "a"), ("BC", "z")})
        assert forward == reverse == {"BC": {"BART": {"z": 4}}}

    def test_scan_reports_the_molecules_summary_counts(self):
        scan = TemplatedUmiScan()
        assert scan.templated_molecules() == set()
