"""Unit tests for the universal rebveal pickle builder.

These tests cover the pure-Python helpers in `rebveal._build_pickle`:
GTF parsing, the quality filters, match-fraction computation, cumulative
threshold binning, and manifest loading. A small pysam-based section at
the bottom (Task 2.1) exercises `count_bam`'s contig guard directly
against a synthetic COMBINED host+EBV BAM -- the broader end-to-end smoke
test against a tiny bundled BAM under `examples/bam_demo/` remains a
separate follow-up.

All tests should run in under a second and require only the packaged
default GTF at `rebveal/reference/ebv_nc007605.gtf` (Task 0.2 repointed
`DEFAULT_GTF` here from the legacy `ebv_v01555.2.gtf`) and stdlib + numpy
(+ pysam for the contig-guard section).
"""
from __future__ import annotations

import csv
from pathlib import Path

import pysam
import pytest

from rebveal._build_pickle import (
    DEFAULT_GTF,
    DEFAULT_LOWCOMPLEXITY_BED,
    DEFAULT_MIN_M,
    DEFAULT_MAX_SPLICE,
    EBV_CONTIG,
    MATCH_FRAC_THRESHOLDS,
    _qualifying_thresholds,
    _read_entirely_masked,
    assign_genes_cigar_aware,
    compute_match_frac,
    count_bam,
    load_gtf_intervals,
    load_lowcomplexity_bed,
    load_manifest,
    passes_quality_filters,
)


# --------------------------------------------------------------------------- #
# GTF
# --------------------------------------------------------------------------- #


def test_default_gtf_exists():
    """The packaged GTF should be shipped with the wheel."""
    assert DEFAULT_GTF.exists(), f"Bundled GTF missing: {DEFAULT_GTF}"


def test_default_gtf_is_nc007605():
    """Task 0.2: the standard build/index path must default to the
    canonical NC_007605 reference, not the legacy V01555.2 GTF."""
    assert DEFAULT_GTF.name == "ebv_nc007605.gtf"
    with open(DEFAULT_GTF) as f:
        contig = next(
            line.split("\t", 1)[0]
            for line in f
            if line.strip() and not line.startswith("#")
        )
    assert contig == "NC_007605.1"


def test_default_gtf_parses():
    intervals = load_gtf_intervals(DEFAULT_GTF)
    # Curated NC_007605 has 89 unique gene_ids across 139 exon intervals
    # (legacy V01555.2 had 72 unique gene_ids across ~97 exon intervals).
    assert len(intervals) >= 90, f"Expected >= 90 intervals, got {len(intervals)}"
    genes = {iv[2] for iv in intervals}
    # Core latency + lytic genes MUST be present.
    for required in ("EBNA1", "EBER1", "EBER2", "LMP1", "LMP2A", "BZLF1", "BRLF1"):
        assert required in genes, f"Missing canonical gene {required!r} in bundled GTF"


def test_gtf_missing_raises(tmp_path: Path):
    bogus = tmp_path / "does_not_exist.gtf"
    with pytest.raises(FileNotFoundError):
        load_gtf_intervals(bogus)


def test_gtf_empty_raises(tmp_path: Path):
    empty = tmp_path / "empty.gtf"
    empty.write_text("# only comments\n")
    with pytest.raises(ValueError):
        load_gtf_intervals(empty)


# --------------------------------------------------------------------------- #
# compute_match_frac
# --------------------------------------------------------------------------- #


def test_match_frac_all_matched():
    # 91M covers the full read
    assert compute_match_frac([(0, 91)], 91) == pytest.approx(1.0)


def test_match_frac_with_splice():
    # 50M - 100N - 41M on a 91bp read → 91/91 = 1.0
    assert compute_match_frac([(0, 50), (3, 100), (0, 41)], 91) == pytest.approx(1.0)


def test_match_frac_partial_match():
    # 60M - 31S (soft clip) on a 91bp read → 60/91
    assert compute_match_frac([(0, 60), (4, 31)], 91) == pytest.approx(60 / 91)


def test_match_frac_empty_cigar():
    assert compute_match_frac([], 91) == 0.0


def test_match_frac_zero_length():
    assert compute_match_frac([(0, 50)], 0) == 0.0


# --------------------------------------------------------------------------- #
# passes_quality_filters  (max_M + n_splice)
# --------------------------------------------------------------------------- #


def test_filter_accepts_long_match_no_splice():
    assert passes_quality_filters(
        [(0, 91)], min_M=DEFAULT_MIN_M, max_splice=DEFAULT_MAX_SPLICE
    )


def test_filter_accepts_long_match_two_splices():
    # 50M - N - 20M - N - 21M, max_M = 50, n_splice = 2 → pass
    cigar = [(0, 50), (3, 100), (0, 20), (3, 100), (0, 21)]
    assert passes_quality_filters(cigar, min_M=50, max_splice=2)


def test_filter_rejects_short_max_M():
    # 49M is below the 50bp floor
    assert not passes_quality_filters([(0, 49), (3, 100), (0, 42)], 50, 2)


def test_filter_rejects_hyper_splice():
    # 50M + 3 splice junctions
    cigar = [(0, 50), (3, 100), (0, 10), (3, 100), (0, 10), (3, 100), (0, 21)]
    assert not passes_quality_filters(cigar, min_M=50, max_splice=2)


def test_filter_rejects_chimeric_short_blocks():
    # 4 short M blocks, none >= 50, but total bases could still look plausible
    cigar = [(0, 20), (3, 100), (0, 20), (3, 100), (0, 20), (3, 100), (0, 31)]
    assert not passes_quality_filters(cigar, min_M=50, max_splice=2)


def test_filter_rejects_empty_cigar():
    assert not passes_quality_filters([], 50, 2)


# --------------------------------------------------------------------------- #
# _qualifying_thresholds  (cumulative binning -- the critical bug fix)
# --------------------------------------------------------------------------- #


def test_qualifying_full_read_hits_every_bin():
    """A match_frac of 1.0 (fully matched read) must appear in every
    match_frac bin -- this is the cumulative semantics the v10 caller
    relies on. A non-cumulative implementation would return only the
    highest bin and leave lower bins empty."""
    assert _qualifying_thresholds(1.0) == list(MATCH_FRAC_THRESHOLDS)


def test_qualifying_boundary_0_5():
    assert _qualifying_thresholds(0.5) == [0.1, 0.2, 0.3, 0.4, 0.5]
    assert _qualifying_thresholds(0.4999) == [0.1, 0.2, 0.3, 0.4]


def test_qualifying_midrange():
    assert _qualifying_thresholds(0.35) == [0.1, 0.2, 0.3]
    assert _qualifying_thresholds(0.25) == [0.1, 0.2]


def test_qualifying_below_floor():
    assert _qualifying_thresholds(0.09) == []
    assert _qualifying_thresholds(0.0) == []


def test_qualifying_max_M_filter_floor():
    """With the gold-standard max_M >= 50 filter on a 91bp read, every
    passing read has match_frac >= 50/91 ≈ 0.549. Verify that the
    minimum-passing match_frac still lands in every bin under cumulative
    semantics."""
    mf = 50 / 91
    assert mf >= 0.5
    assert _qualifying_thresholds(mf) == [0.1, 0.2, 0.3, 0.4, 0.5]


# --------------------------------------------------------------------------- #
# assign_genes_cigar_aware
#
# Task 2.1: intervals now carry a 4th field (contig), from
# load_gtf_intervals's (start, end, gene, contig) tuples. The tests below
# use a placeholder contig ("chr1") and don't pass `read_contig`, so they
# exercise the back-compat numeric-overlap-only path (contig unchecked).
# The dedicated contig-guard tests further down cover the new behavior.
# --------------------------------------------------------------------------- #


def test_assign_genes_no_overlap():
    intervals = [(100, 200, "A", "chr1"), (300, 400, "B", "chr1")]
    assert assign_genes_cigar_aware([(250, 280)], intervals) == []


def test_assign_genes_single_block_single_gene():
    intervals = [(100, 200, "A", "chr1")]
    result = assign_genes_cigar_aware([(120, 180)], intervals)
    assert result == ["A"]


def test_assign_genes_spanning_intron():
    """CIGAR-aware assignment must walk block by block, not the full
    reference_start..reference_end span. A read with blocks at (100,150)
    and (300,350) crosses an intronic region where an unrelated gene C
    lives -- C should NOT be assigned."""
    intervals = [
        (100, 200, "A", "chr1"),
        (200, 280, "C", "chr1"),  # intronic gene that should NOT be hit
        (300, 400, "A", "chr1"),  # same gene, distal exon
    ]
    blocks = [(100, 150), (300, 350)]
    result = sorted(assign_genes_cigar_aware(blocks, intervals))
    assert result == ["A"]


def test_assign_genes_multiple_genes_in_block():
    intervals = [(100, 200, "A", "chr1"), (150, 250, "B", "chr1")]
    result = sorted(assign_genes_cigar_aware([(120, 220)], intervals))
    assert result == ["A", "B"]


def test_assign_genes_empty_intervals():
    assert assign_genes_cigar_aware([(100, 200)], []) == []


# --------------------------------------------------------------------------- #
# assign_genes_cigar_aware -- contig guard (Task 2.1)
#
# Numeric overlap alone must not be sufficient once `read_contig` is
# supplied: an interval on one contig must never match a read known to be
# on a different contig, even if their coordinates coincide. This is the
# fix for the "contig-blind _build_pickle" bug -- on a combined host+EBV
# BAM, a host read's coordinate can numerically fall inside an EBV gene's
# exon window.
# --------------------------------------------------------------------------- #


def test_assign_genes_contig_mismatch_rejected():
    intervals = [(100, 200, "EBNA1", EBV_CONTIG)]
    # Same numeric block as a hit, but the read is on a host contig ->
    # must NOT be assigned, despite the coordinate overlap.
    assert assign_genes_cigar_aware([(120, 180)], intervals, read_contig="chrHOST") == []


def test_assign_genes_contig_match_accepted():
    intervals = [(100, 200, "EBNA1", EBV_CONTIG)]
    assert assign_genes_cigar_aware([(120, 180)], intervals, read_contig=EBV_CONTIG) == ["EBNA1"]


def test_assign_genes_no_read_contig_is_back_compat_numeric_only():
    """When `read_contig` is omitted (default None), behavior is
    unchanged from pre-Task-2.1: numeric overlap alone decides, no
    contig check. Preserves the existing hand-rolled interval tests
    above."""
    intervals = [(100, 200, "EBNA1", EBV_CONTIG)]
    assert assign_genes_cigar_aware([(120, 180)], intervals) == ["EBNA1"]


# --------------------------------------------------------------------------- #
# load_manifest
# --------------------------------------------------------------------------- #


def test_manifest_tsv_loads(tmp_path: Path):
    mani = tmp_path / "manifest.tsv"
    mani.write_text(
        "sample_id\tbam_path\textra\n"
        "s1\t/path/to/s1.bam\tignored\n"
        "s2\t/path/to/s2.bam\tignored\n"
    )
    rows = load_manifest(mani)
    assert len(rows) == 2
    assert rows[0] == ("s1", Path("/path/to/s1.bam"))
    assert rows[1] == ("s2", Path("/path/to/s2.bam"))


def test_manifest_csv_loads(tmp_path: Path):
    mani = tmp_path / "manifest.csv"
    mani.write_text("sample_id,bam_path\ns1,/p/s1.bam\n")
    rows = load_manifest(mani)
    assert rows == [("s1", Path("/p/s1.bam"))]


def test_manifest_skips_blank_rows(tmp_path: Path):
    mani = tmp_path / "manifest.tsv"
    mani.write_text("sample_id\tbam_path\ns1\t/p/s1.bam\n\t\ns2\t/p/s2.bam\n")
    rows = load_manifest(mani)
    assert len(rows) == 2


def test_manifest_missing_required_column_raises(tmp_path: Path):
    mani = tmp_path / "manifest.tsv"
    mani.write_text("sample_id\textra\ns1\tfoo\n")
    with pytest.raises(ValueError):
        load_manifest(mani)


def test_manifest_missing_file_raises(tmp_path: Path):
    with pytest.raises(FileNotFoundError):
        load_manifest(tmp_path / "no_such.tsv")


# --------------------------------------------------------------------------- #
# count_bam -- contig guard on a COMBINED host+EBV BAM (Task 2.1)
#
# Phase 1 made rebveal align against a combined host+EBV reference. That
# means a BAM handed to count_bam can legitimately contain reads on BOTH a
# host contig and the EBV contig (NC_007605.1). Before this task, count_bam
# assigned genes purely by numeric coordinate, with no check on which
# contig a read actually aligned to -- so a host read whose position
# happened to fall inside an EBV gene's exon window (pure coincidence on a
# ~3.2Gb host genome vs a ~172kb EBV genome, but real on any long-running
# cohort) would get silently miscounted as that EBV gene. This is the
# "contig-blind _build_pickle" bug referenced in the consolidation plan.
# --------------------------------------------------------------------------- #


def _write_combined_bam(path: Path, reads: list) -> None:
    """Write a small BAM whose header declares TWO contigs: a host contig
    and the EBV contig. ``reads``: list of
    ``(name, contig, pos0, cigartuples, seq, cb, ub)``.
    """
    header = {
        "HD": {"VN": "1.6"},
        "SQ": [
            {"SN": "chrHOST", "LN": 1_000_000},
            {"SN": EBV_CONTIG, "LN": 200_000},
        ],
    }
    contig_tid = {"chrHOST": 0, EBV_CONTIG: 1}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, contig, pos0, cig, seq, cb, ub in reads:
            a = pysam.AlignedSegment()
            a.query_name = name
            a.reference_id = contig_tid[contig]
            a.reference_start = pos0
            a.mapping_quality = 255
            a.cigartuples = cig
            a.query_sequence = seq
            a.flag = 0
            a.set_tag("CB", cb)
            a.set_tag("UB", ub)
            out.write(a)
    pysam.index(str(path))


def _write_single_gene_gtf(path: Path, contig: str, start_1based: int, end_1based: int, gene: str) -> None:
    path.write_text(
        f'{contig}\ttest\texon\t{start_1based}\t{end_1based}\t.\t+\t.\t'
        f'gene_id "{gene}"; gene_name "{gene}";\n'
    )


def test_count_bam_excludes_host_read_numerically_inside_ebv_gene_window(tmp_path: Path):
    """The core Task 2.1 regression test: a synthetic COMBINED BAM with a
    HOST read placed at a genomic position that numerically falls inside a
    known EBV gene's window, plus a genuine EBV read (same position) on
    NC_007605.1 inside that same gene. The host read must NOT be counted
    toward the EBV gene; only the real EBV read may contribute."""
    gtf = tmp_path / "mini.gtf"
    # 1-based [1001, 1100] -> 0-based half-open [1000, 1100)
    _write_single_gene_gtf(gtf, EBV_CONTIG, 1001, 1100, "EBNA1")
    intervals = load_gtf_intervals(gtf)

    # 91bp read, single 91M block (>= DEFAULT_MIN_M=50, no splice) -> passes
    # the gold-standard quality filters regardless of contig.
    seq = ("ACGT" * 25)[:91]
    cig = [(0, 91)]

    # Same numeric position (0-based 1010) on both contigs, inside EBNA1's
    # [1000, 1100) window -- only the EBV-contig read is a real EBV read.
    host_read = ("host_read", "chrHOST", 1010, cig, seq, "AAACCCAAAGAAACCC", "HOSTUMI00001")
    ebv_read = ("ebv_read", EBV_CONTIG, 1010, cig, seq, "AAACCCAAAGAAACCC", "EBVUMI000001")

    bam = tmp_path / "combined.bam"
    _write_combined_bam(bam, [host_read, ebv_read])

    per_thr, stats = count_bam(bam, intervals)

    umis_by_gene = {
        gene: set(umi_map)
        for bc_map in per_thr[0.1].values()
        for gene, umi_map in bc_map.items()
    }
    assert "EBNA1" in umis_by_gene, f"EBNA1 missing entirely; got {umis_by_gene}"
    assert "EBVUMI000001" in umis_by_gene["EBNA1"], "the real EBV read must be counted"
    assert "HOSTUMI00001" not in umis_by_gene["EBNA1"], (
        "a host-contig read was counted toward an EBV gene purely from "
        "numeric coordinate overlap -- the contig guard is not working"
    )
    # Only the one true EBV-contig read should have reached gene assignment;
    # the host read must be excluded before it gets that far.
    assert stats["n_gene_assigned"] == 1
    assert stats["n_primary"] == 1


def test_count_bam_host_only_bam_yields_no_genes(tmp_path: Path):
    """A read on the host contig alone, even squarely inside the EBV gene
    window, must never be assigned to that gene."""
    gtf = tmp_path / "mini.gtf"
    _write_single_gene_gtf(gtf, EBV_CONTIG, 1001, 1100, "EBNA1")
    intervals = load_gtf_intervals(gtf)

    seq = ("ACGT" * 25)[:91]
    cig = [(0, 91)]
    host_read = ("host_read", "chrHOST", 1010, cig, seq, "AAACCCAAAGAAACCC", "HOSTUMI00001")

    bam = tmp_path / "host_only.bam"
    _write_combined_bam(bam, [host_read])

    per_thr, stats = count_bam(bam, intervals)

    all_genes = {g for bc_map in per_thr[0.1].values() for g in bc_map}
    assert all_genes == set()
    assert stats["n_gene_assigned"] == 0
    assert stats["n_primary"] == 0


# --------------------------------------------------------------------------- #
# count_bam -- low-complexity mask (Task 2.2)
#
# The counting path's contig guard (Task 2.1) already restricts count_bam to
# EBV_CONTIG reads before any counting; this task composes a second guard
# after it: a read whose ENTIRE aligned footprint sits inside a masked
# low-complexity window (the EBNA2 polyproline/polyC island at
# NC_007605.1:36387-36516, from the packaged
# reference/ebv_nc007605_lowcomplexity.bed) is a host/ambient
# sequence-composition artifact -- not real EBV signal -- and must be
# dropped. A read that ALSO has aligned sequence outside every masked span
# keeps its real signal and must be KEPT; over-masking would delete it.
#
# `count_bam`'s new `mask_bed` parameter defaults to the packaged BED (mask
# ON), with `mask_bed=None` as the legacy/tests escape hatch.
# --------------------------------------------------------------------------- #


def test_default_lowcomplexity_bed_exists():
    """The packaged low-complexity mask BED should ship with the wheel."""
    assert DEFAULT_LOWCOMPLEXITY_BED.exists(), f"Bundled BED missing: {DEFAULT_LOWCOMPLEXITY_BED}"


def test_load_lowcomplexity_bed_parses_ebna2_island():
    intervals = load_lowcomplexity_bed(DEFAULT_LOWCOMPLEXITY_BED)
    assert EBV_CONTIG in intervals
    assert (36_387, 36_516) in intervals[EBV_CONTIG]


def test_read_entirely_masked_true_for_fully_contained_block():
    spans = [(36_387, 36_516)]
    # [36400, 36460) sits fully inside [36387, 36516).
    assert _read_entirely_masked([(36_400, 36_460)], spans) is True


def test_read_entirely_masked_false_for_straddling_block():
    spans = [(36_387, 36_516)]
    # [36480, 36571) starts inside but ends 55bp past the mask's edge --
    # not entirely inside any single span -> must be kept.
    assert _read_entirely_masked([(36_480, 36_571)], spans) is False


def test_read_entirely_masked_false_for_block_outside_every_span():
    spans = [(36_387, 36_516)]
    assert _read_entirely_masked([(40_000, 40_060)], spans) is False


def test_read_entirely_masked_false_unless_every_block_is_masked():
    """A spliced read with one block inside the island and one block clearly
    outside it must be KEPT -- it carries real signal outside the
    low-complexity region even though one of its blocks is masked."""
    spans = [(36_387, 36_516)]
    assert _read_entirely_masked([(36_400, 36_460), (40_000, 40_060)], spans) is False


def test_count_bam_default_mask_drops_read_entirely_inside_lowcomplexity(tmp_path: Path):
    """Task 2.2 core regression: a read whose aligned block falls ENTIRELY
    inside the NC_007605 EBNA2 polyC low-complexity island (36387-36516)
    must be dropped by count_bam's default (mask ON) behavior."""
    gtf = tmp_path / "mini.gtf"
    # 1-based [36001, 37000] -> 0-based half-open [36000, 37000), covers both
    # the inside and straddling test reads below.
    _write_single_gene_gtf(gtf, EBV_CONTIG, 36_001, 37_000, "EBNA2")
    intervals = load_gtf_intervals(gtf)

    seq = ("ACGT" * 25)[:91]
    cig = [(0, 91)]
    # 91bp single-M-block read at 0-based 36400 -> span [36400, 36491),
    # entirely inside the masked [36387, 36516) island.
    inside_read = ("inside", EBV_CONTIG, 36_400, cig, seq, "AAACCCAAAGAAACCC", "INSIDEUMI001")

    bam = tmp_path / "mask_inside.bam"
    _write_combined_bam(bam, [inside_read])

    per_thr, stats = count_bam(bam, intervals)  # mask_bed defaults ON

    all_genes = {g for bc_map in per_thr[0.1].values() for g in bc_map}
    assert all_genes == set(), (
        "a read entirely inside the EBNA2 polyC mask was counted -- the "
        "default low-complexity mask is not being applied"
    )
    assert stats["n_gene_assigned"] == 0
    assert stats.get("n_dropped_lowcomplexity", 0) == 1


def test_count_bam_default_mask_keeps_read_partially_outside(tmp_path: Path):
    """A read that overlaps the mask but has aligned sequence extending
    outside it must be KEPT -- only a read with EVERY block entirely inside
    a masked span is dropped. Dropping this read would over-mask and delete
    real signal."""
    gtf = tmp_path / "mini.gtf"
    _write_single_gene_gtf(gtf, EBV_CONTIG, 36_001, 37_000, "EBNA2")
    intervals = load_gtf_intervals(gtf)

    seq = ("ACGT" * 25)[:91]
    cig = [(0, 91)]
    # Starts inside the mask (36480) but the 91bp block runs to 36571, 55bp
    # past the mask's 36516 edge -> NOT entirely inside -> kept in full.
    straddling_read = ("straddle", EBV_CONTIG, 36_480, cig, seq, "AAACCCAAAGAAACCC", "STRADDLEUMI1")

    bam = tmp_path / "mask_keep.bam"
    _write_combined_bam(bam, [straddling_read])

    per_thr, stats = count_bam(bam, intervals)  # mask_bed defaults ON

    umis_by_gene = {
        gene: set(umi_map)
        for bc_map in per_thr[0.1].values()
        for gene, umi_map in bc_map.items()
    }
    assert "EBNA2" in umis_by_gene, f"straddling read wrongly dropped; got {umis_by_gene}"
    assert "STRADDLEUMI1" in umis_by_gene["EBNA2"]
    assert stats["n_gene_assigned"] == 1
    assert stats.get("n_dropped_lowcomplexity", 0) == 0


def test_count_bam_mask_bed_none_disables_mask_legacy(tmp_path: Path):
    """mask_bed=None restores pre-Task-2.2 behavior: even a read entirely
    inside the low-complexity island is counted (legacy/tests escape hatch)."""
    gtf = tmp_path / "mini.gtf"
    _write_single_gene_gtf(gtf, EBV_CONTIG, 36_001, 37_000, "EBNA2")
    intervals = load_gtf_intervals(gtf)

    seq = ("ACGT" * 25)[:91]
    cig = [(0, 91)]
    inside_read = ("inside", EBV_CONTIG, 36_400, cig, seq, "AAACCCAAAGAAACCC", "INSIDEUMI001")

    bam = tmp_path / "mask_off.bam"
    _write_combined_bam(bam, [inside_read])

    per_thr, stats = count_bam(bam, intervals, mask_bed=None)

    all_genes = {g for bc_map in per_thr[0.1].values() for g in bc_map}
    assert "EBNA2" in all_genes
    assert stats["n_gene_assigned"] == 1
