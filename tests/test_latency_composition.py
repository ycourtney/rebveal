"""Tests for rebveal._latency_composition -- the per-cell sensitivity tier.

Covers:
- score_cell tier assignment across the score space
- classify_latency_program heuristic labels
- normalize_gene_umi v1/v2 input handling
- load_metadata dispatch for the generic and two-column formats
- score_cohort end-to-end with a tiny synthetic pickle
- per-sample baseline correction math
"""
from __future__ import annotations

import csv
import pickle
from pathlib import Path

import pytest

from rebveal._latency_composition import (
    lytic_exceeds_ambient,
    estimate_ambient_profile,
    bart_is_admissible,
    CellCall,
    CLEAN_LATENCY_GENES,
    CHIMERA_PRONE_LATENCY,
    DEFAULT_HIGH_N_GENES,
    DEFAULT_MIN_UMI,
    classify_latency_program,
    dedup_cross_gene_umis,
    load_metadata,
    normalize_gene_umi,
    score_cell,
    score_cohort,
)


# --------------------------------------------------------------------------- #
# score_cell
# --------------------------------------------------------------------------- #


def test_score_cell_below_threshold_is_rejected():
    assert score_cell({"EBER1": 2})[0] == "BELOW"  # total_umi < 3


def test_score_cell_two_clean_latency_genes_is_high():
    tier, n, genes = score_cell({"EBER1": 2, "LMP2B": 1})
    assert tier == "HIGH_latency_coherent"
    assert n == 2
    assert genes == {"EBER1", "LMP2B"}


def test_score_cell_one_clean_latency_gene_is_medium():
    tier, n, genes = score_cell({"LMP2B": 1, "BYRF1_EBNA2": 2})
    assert tier == "MEDIUM_latency_single"
    assert n == 1
    assert genes == {"LMP2B"}


def test_score_cell_ebna2_only_is_below_even_at_high_umi():
    """The whole point of this module: BYRF1_EBNA2 alone cannot call a cell
    because it's a polyproline chimera hotspot."""
    tier, n, _ = score_cell({"BYRF1_EBNA2": 20})
    assert tier == "BELOW"
    assert n == 0


def test_score_cell_ebna1_only_is_medium_not_high():
    """EBNA1 is MARGINAL (Gly-Ala repeat) -- eligible for MEDIUM but NOT
    for HIGH. It's the essential core latency gene, so excluding it
    entirely would lose Latency 0/I sensitivity."""
    tier, n, genes = score_cell({"EBNA1": 10})
    assert tier == "MEDIUM_latency_single"
    assert n == 1
    assert genes == {"EBNA1"}


def test_score_cell_ebna1_only_cannot_reach_high():
    """Even with many EBNA1 UMIs, one gene is not HIGH."""
    tier, _, _ = score_cell({"EBNA1": 50})
    assert tier == "MEDIUM_latency_single"


# --------------------------------------------------------------------------- #
# Lone-EBNA1 corroboration gate (Task 3.1)
# --------------------------------------------------------------------------- #


def test_score_cell_ebna1_only_at_ambient_level_is_below():
    """Task 3.1 case (b): a lone-EBNA1 cell sitting exactly at the
    min_umi floor (== DEFAULT_MIN_UMI) is indistinguishable from a single
    ambient/chimeric EBNA1 read -- no 2nd clean gene, no splice anchor, no
    supra-ambient abundance -- so it must NOT reach MEDIUM."""
    tier, n, genes = score_cell({"EBNA1": DEFAULT_MIN_UMI})
    assert tier == "BELOW"
    assert n == 0
    assert genes == set()


def test_score_cell_ebna1_only_supra_ambient_is_medium():
    """Same lone-EBNA1 cell, but total_umi is strictly above min_umi
    (supra-ambient abundance) is corroboration enough on its own. This is
    consistent with test_score_cell_ebna1_only_is_medium_not_high (umi=10)
    and test_score_cell_ebna1_only_cannot_reach_high (umi=50) above, which
    both sit well above the ambient floor and are unaffected by this
    gate."""
    tier, n, genes = score_cell({"EBNA1": DEFAULT_MIN_UMI + 1})
    assert tier == "MEDIUM_latency_single"
    assert genes == {"EBNA1"}


def test_score_cell_ebna1_only_ambient_with_qp_quk_splice_is_medium():
    """Task 3.1 case (d): a lone-EBNA1 cell at the ambient floor (no 2nd
    gene, no supra-ambient abundance) IS callable when corroborated by a
    real Qp Q-U-K spliced read. junction_coords "55362-95653" (NC_007605.1)
    matches the Qp_to_EBNA1 anchor pattern in
    rebveal/splice/references/nc_007605.yaml, classified via the SAME
    shared splice classifier (get_default_classifier) _call_internal.py
    uses for T1/T2 -- not a stubbed/hand-rolled predicate."""
    tier, n, genes = score_cell(
        {"EBNA1": DEFAULT_MIN_UMI},
        junction_coords="55362-95653",
    )
    assert tier == "MEDIUM_latency_single"
    assert genes == {"EBNA1"}


def test_score_cell_ebna1_only_ambient_with_unrelated_splice_stays_below():
    """A splice junction that does NOT classify as ebna1_active (e.g. the
    canonical EBNA2 W-repeat junction) must not corroborate a lone-EBNA1
    cell. Guards against a corroboration check that is too loose (any
    canonical splice, rather than an EBNA1-specific out-of-GAr anchor)."""
    tier, n, genes = score_cell(
        {"EBNA1": DEFAULT_MIN_UMI},
        junction_coords="5000-36097",  # W_to_EBNA2_acceptor, not EBNA1
    )
    assert tier == "BELOW"
    assert n == 0


def test_score_cell_ebna1_plus_one_clean_is_still_medium():
    """EBNA1 counts for MEDIUM eligibility but does NOT contribute to
    the HIGH threshold. So 1 CLEAN + EBNA1 → MEDIUM, not HIGH."""
    tier, _, _ = score_cell({"EBNA1": 2, "LMP2B": 1})
    assert tier == "MEDIUM_latency_single"


def test_score_cell_two_clean_plus_ebna1_is_high():
    """Two CLEAN genes is enough for HIGH; EBNA1 adds nothing but doesn't
    hurt."""
    tier, _, _ = score_cell({"EBNA1": 1, "LMP2B": 1, "EBER1": 1})
    assert tier == "HIGH_latency_coherent"


def test_score_cell_ebna2_plus_one_clean_is_medium():
    tier, n, genes = score_cell({"BYRF1_EBNA2": 5, "EBNA3B": 1, "BPLF1": 2})
    assert tier == "MEDIUM_latency_single"
    assert genes == {"EBNA3B"}


def test_score_cell_ebna2_plus_two_clean_is_high():
    tier, n, genes = score_cell({"BYRF1_EBNA2": 1, "EBER1": 2, "LMP2A": 1})
    assert tier == "HIGH_latency_coherent"
    assert genes == {"EBER1", "LMP2A"}


def test_score_cell_custom_high_n_genes_3():
    """User can tighten HIGH to require 3 distinct clean genes."""
    tier, _, _ = score_cell(
        {"EBER1": 1, "LMP2B": 1, "EBNA3C": 1}, high_n_genes=3
    )
    assert tier == "HIGH_latency_coherent"
    # Same 2 clean genes but add BYRF1_EBNA2 UMI to meet min_umi=3 threshold
    tier, _, _ = score_cell(
        {"EBER1": 1, "LMP2B": 1, "BYRF1_EBNA2": 1}, high_n_genes=3
    )
    assert tier == "MEDIUM_latency_single"


def test_score_cell_custom_min_umi_higher():
    """Raising min_umi pushes borderline cells below the floor."""
    tier, _, _ = score_cell({"EBER1": 2, "LMP2B": 1}, min_umi=5)
    assert tier == "BELOW"  # total 3 < 5


# --------------------------------------------------------------------------- #
# classify_latency_program
# --------------------------------------------------------------------------- #


def test_classify_lytic_plus_latent_is_mixed():
    label = classify_latency_program({"EBNA3B": 1, "LMP2B": 1, "BZLF1": 2})
    assert label == "Mixed_latent_lytic"


def test_classify_lmp_only_is_latency_ii():
    assert classify_latency_program({"LMP1": 2, "LMP2A": 1}) == "Latency_II"


def test_classify_ebna3_plus_lmp_is_latency_iii():
    label = classify_latency_program({"EBNA3C": 1, "LMP1": 1, "LMP2A": 1})
    assert label == "Latency_III"


def test_classify_eber_only_is_latency_0_or_i():
    """EBER alone without LMP/EBNA3 → Latency I / 0 / ambient-sparse."""
    assert classify_latency_program({"EBER1": 3}) in ("Latency_I", "Latency_0_I")


def test_classify_pure_lytic_is_abortive_lytic():
    assert classify_latency_program({"BZLF1": 2, "BRLF1": 1}) == "Abortive_lytic"


def test_classify_unresolved_when_no_hit():
    """EBNA1 is expressed in EVERY latency programme, so it alone places a cell
    in none of them. Lone EBNA2 used to be the example here, but EBNA2 without
    an LMP is latency IIb (Messinger 2019, PMID 31266868) -- a named state, not
    an unknown -- and is now classified as such."""
    assert classify_latency_program({"EBNA1": 5}) == "Unresolved"
    assert classify_latency_program({"BYRF1_EBNA2": 5}) == "Latency_IIb"


# --------------------------------------------------------------------------- #
# normalize_gene_umi -- v1 / v2 compat
# --------------------------------------------------------------------------- #


def test_normalize_v1_inner_is_passthrough():
    v1 = {"EBNA1": 3, "LMP1": 1}
    assert normalize_gene_umi(v1) == {"EBNA1": 3, "LMP1": 1}


def test_normalize_v2_inner_collapses_to_umi_count():
    v2 = {
        "EBNA1": {"U1": 5, "U2": 1, "U3": 3},  # 3 UMIs
        "LMP1": {"U4": 4},                      # 1 UMI
    }
    assert normalize_gene_umi(v2) == {"EBNA1": 3, "LMP1": 1}


# --------------------------------------------------------------------------- #
# load_metadata
# --------------------------------------------------------------------------- #


def test_load_metadata_generic_format(tmp_path: Path):
    p = tmp_path / "meta.csv"
    p.write_text(
        "sample_id,barcode,celltype,disease_status\n"
        "sample1,sample1_sample1_AAAC...-1,B_cell,disease_A\n"
        "sample1,sample1_sample1_AAAG...-1,non_B,disease_A\n"
    )
    ct, disease = load_metadata(p, fmt="generic")
    assert ct[("sample1", "AAAC...")] == "B_cell"
    assert ct[("sample1", "AAAG...")] == "non_B"
    assert disease["sample1"] == "disease_A"


def test_load_metadata_minimal_format(tmp_path: Path):
    p = tmp_path / "minimal_meta.csv"
    p.write_text(
        "cell,is_b_cell\n"
        "sampleG4_AAACCAAAGAACAGGT,TRUE\n"
        "sampleG4_a_AAACCAGCAAATCCCG,FALSE\n"
    )
    ct, _ = load_metadata(p, fmt="minimal")
    assert ct[("sampleG4", "AAACCAAAGAACAGGT")] == "B_cell"
    assert ct[("sampleG4_a", "AAACCAGCAAATCCCG")] == "non_B"


def test_load_metadata_unknown_format_raises(tmp_path: Path):
    with pytest.raises(ValueError):
        load_metadata(tmp_path / "x.csv", fmt="invalid")


# --------------------------------------------------------------------------- #
# score_cohort -- end-to-end on a tiny synthetic pickle
# --------------------------------------------------------------------------- #


def _write_v1_pickle(tmp_path: Path) -> Path:
    """Build a synthetic cohort pickle exercising all four score outcomes."""
    data = {
        "S1": {
            0.1: {
                "BC_high":           {"EBER1": 2, "LMP2B": 1, "BYRF1_EBNA2": 2},
                "BC_medium":         {"LMP2B": 1, "BYRF1_EBNA2": 3},
                "BC_ebna2_only":     {"BYRF1_EBNA2": 10},
                "BC_below_threshold":{"EBER1": 1, "LMP2B": 1},  # total=2 < 3
                "BC_ambient_nB":     {"LMP2B": 1, "BYRF1_EBNA2": 2},
            }
        }
    }
    p = tmp_path / "synthetic.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    return p


def test_score_cohort_end_to_end(tmp_path: Path):
    pickle_path = _write_v1_pickle(tmp_path)
    celltype = {
        ("S1", "BC_high"):            "B_cell",
        ("S1", "BC_medium"):          "B_cell",
        ("S1", "BC_ebna2_only"):      "B_cell",
        ("S1", "BC_below_threshold"): "B_cell",
        ("S1", "BC_ambient_nB"):      "non_B",
        # A B cell in metadata but not in pickle (should still be counted in totals)
        ("S1", "BC_not_in_pickle"):   "B_cell",
    }
    result = score_cohort(pickle_path, celltype)

    # Tiers
    high_barcodes = {c.barcode for c in result.high_confidence_cells}
    med_barcodes = {c.barcode for c in result.medium_confidence_cells}
    assert high_barcodes == {"BC_high"}
    # BC_medium (B cell, 1 clean gene) + BC_ambient_nB (non-B, 1 clean gene)
    assert med_barcodes == {"BC_medium", "BC_ambient_nB"}

    # Per-sample stats
    assert "S1" in result.per_sample_stats
    s = result.per_sample_stats["S1"]
    assert s.n_b_cells == 5  # 5 B cells total including the not-in-pickle one
    assert s.n_nonb_cells == 1
    assert s.b_high == 1
    assert s.b_medium_raw == 1
    assert s.nonb_medium == 1
    # Baseline correction: 1 nB MEDIUM out of 1 total = 100% rate
    #                     → expected 5 B ambient out of 5 B total
    # → real B medium = max(0, 1 - 5) = 0
    assert s.b_medium_real == 0
    assert s.total_real == 1  # just the HIGH cell


def test_score_cohort_lone_ebna1_ambient_excluded_from_medium(tmp_path: Path):
    """Task 3.1 case (b), end-to-end via score_cohort: an uncorroborated
    lone-EBNA1 cell sitting exactly at the ambient floor (min_umi) must
    not appear in medium_confidence_cells -- the list the CLI writes to
    latency_composition_medium.csv."""
    data = {
        "S1": {
            0.1: {
                "BC_lone_ebna1_ambient": {"EBNA1": DEFAULT_MIN_UMI},
            }
        }
    }
    p = tmp_path / "lone_ebna1.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    ct = {("S1", "BC_lone_ebna1_ambient"): "B_cell"}
    result = score_cohort(p, ct)
    assert result.high_confidence_cells == []
    assert result.medium_confidence_cells == []


def test_score_cohort_lone_ebna1_with_qp_splice_reaches_medium(tmp_path: Path):
    """Task 3.1 case (d), end-to-end via score_cohort: the same
    ambient-floor lone-EBNA1 cell, corroborated by a real Qp Q-U-K splice
    junction supplied through junction_coords_by_sample_bc, reaches
    MEDIUM and would be written to latency_composition_medium.csv."""
    data = {
        "S1": {
            0.1: {
                "BC_lone_ebna1_splice": {"EBNA1": DEFAULT_MIN_UMI},
            }
        }
    }
    p = tmp_path / "lone_ebna1_splice.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    ct = {("S1", "BC_lone_ebna1_splice"): "B_cell"}
    result = score_cohort(
        p, ct,
        junction_coords_by_sample_bc={("S1", "BC_lone_ebna1_splice"): "55362-95653"},
    )
    med_barcodes = {c.barcode for c in result.medium_confidence_cells}
    assert med_barcodes == {"BC_lone_ebna1_splice"}


def test_score_cohort_zero_nonb_cells_no_correction(tmp_path: Path):
    """When a sample has no non-B cells (B-sorted cohort), baseline correction
    is zero and all B MEDIUMs count as real."""
    data = {
        "S_bsort": {
            0.1: {
                "BC1": {"EBER1": 3},
                "BC2": {"LMP2B": 2, "EBNA3C": 1},  # HIGH
            }
        }
    }
    p = tmp_path / "bsort.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    ct = {
        ("S_bsort", "BC1"): "B_cell",
        ("S_bsort", "BC2"): "B_cell",
    }
    result = score_cohort(p, ct)
    s = result.per_sample_stats["S_bsort"]
    assert s.n_b_cells == 2
    assert s.n_nonb_cells == 0
    assert s.expected_b_ambient == 0.0
    assert s.b_medium_real == 1.0
    assert s.total_real == 2.0  # 1 HIGH + 1 MEDIUM real


def test_score_cohort_counts_only_annotated_cells(tmp_path: Path):
    """Barcodes in the pickle but not in metadata should be ignored -- they
    could be empty droplets or debris."""
    data = {
        "S1": {
            0.1: {
                "annotated_b":   {"EBER1": 2, "LMP2B": 1},  # HIGH
                "unannotated":   {"EBER1": 2, "LMP2B": 1},  # would be HIGH
            }
        }
    }
    p = tmp_path / "c.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    ct = {("S1", "annotated_b"): "B_cell"}
    result = score_cohort(p, ct)
    assert len(result.high_confidence_cells) == 1
    assert result.high_confidence_cells[0].barcode == "annotated_b"


def test_score_cohort_v2_pickle_format(tmp_path: Path):
    """Same scoring logic should work on v2 (inner is {umi: reads}) pickles."""
    data = {
        "S1": {
            0.1: {
                "BC_high": {
                    "EBER1": {"U1": 5, "U2": 1},  # 2 UMIs
                    "LMP2B": {"U3": 3},            # 1 UMI
                },
            }
        }
    }
    p = tmp_path / "v2.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    ct = {("S1", "BC_high"): "B_cell"}
    result = score_cohort(p, ct)
    assert len(result.high_confidence_cells) == 1
    call = result.high_confidence_cells[0]
    assert call.total_umi == 3
    assert call.n_clean_lat_genes == 2


# --------------------------------------------------------------------------- #
# Cohort calibration + per-sample Fisher (Lump 2 of v1.0 sprint)
# --------------------------------------------------------------------------- #


def test_cohort_calibration_attached_to_result(tmp_path: Path):
    """Every CohortResult should have a calibration field populated."""
    data = {
        "S1": {
            0.1: {
                "BC1": {"EBER1": 2, "LMP2B": 1},
                "BC2": {"LMP2A": 2, "EBNA3B": 1},
                "BC3": {"LMP2B": 5},
                "nB1": {"BYRF1_EBNA2": 10},  # excluded as sole
                "nB2": {"LMP2B": 3},          # MEDIUM false positive
            }
        }
    }
    p = tmp_path / "cal.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    ct = {
        ("S1", "BC1"): "B_cell",
        ("S1", "BC2"): "B_cell",
        ("S1", "BC3"): "B_cell",
        ("S1", "nB1"): "non_B",
        ("S1", "nB2"): "non_B",
    }
    result = score_cohort(p, ct)
    cal = result.calibration
    assert cal is not None
    assert cal.n_b_total == 3
    assert cal.n_nb_total == 2
    assert cal.b_high == 2      # BC1, BC2 have 2 clean genes
    assert cal.b_medium == 1    # BC3 has 1 clean gene
    assert cal.nb_high == 0
    assert cal.nb_medium == 1   # nB2 has 1 clean gene


def test_cohort_calibration_zero_nonb_positives_rule_of_three(tmp_path: Path):
    """With zero non-B positives, the rule-of-three upper bound is 3/n_nb."""
    data = {
        "S1": {
            0.1: {
                "BC1": {"EBER1": 2, "LMP2B": 1},
                "nB1": {"BYRF1_EBNA2": 10},  # excluded, doesn't count
                "nB2": {"BYRF1_EBNA2": 5},   # excluded
            }
        }
    }
    p = tmp_path / "zeronb.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    ct = {
        ("S1", "BC1"): "B_cell",
        ("S1", "nB1"): "non_B",
        ("S1", "nB2"): "non_B",
    }
    result = score_cohort(p, ct)
    cal = result.calibration
    assert cal.nb_high == 0
    assert cal.nb_medium == 0
    assert cal.nb_high_rate == 0.0
    # rule of three: 3 / 2 non-B cells = 1.5 (clamped rate CI)
    assert abs(cal.nb_high_rate_ci95 - 1.5) < 1e-9


def test_per_sample_fisher_one_sided(tmp_path: Path):
    """per-sample fisher_p_b_vs_nb is populated and respects direction."""
    data = {
        "S1": {
            0.1: {
                "BC1": {"EBER1": 2, "LMP2B": 1},
                "BC2": {"LMP2A": 2, "EBNA3B": 1},
                "BC3": {"LMP2B": 5},
                # 50 non-B cells, none called positive
                **{f"nB{i}": {"BYRF1_EBNA2": 1} for i in range(50)},
            }
        }
    }
    p = tmp_path / "fish.pkl"
    with p.open("wb") as f:
        pickle.dump(data, f)
    ct = {("S1", "BC1"): "B_cell",
          ("S1", "BC2"): "B_cell",
          ("S1", "BC3"): "B_cell"}
    for i in range(50):
        ct[("S1", f"nB{i}")] = "non_B"
    result = score_cohort(p, ct)
    stats = result.per_sample_stats["S1"]
    assert stats.b_high + stats.b_medium_raw == 3
    assert stats.nonb_high + stats.nonb_medium == 0
    # 3/3 B positive, 0/50 non-B positive → clearly significant
    assert stats.fisher_p_b_vs_nb < 0.01
    assert stats.fisher_odds_ratio > 1 or stats.fisher_odds_ratio == float("inf")


# --------------------------------------------------------------------------- #
# dedup_cross_gene_umis -- polyproline chimera correction
# --------------------------------------------------------------------------- #


def test_dedup_cross_gene_v1_passthrough():
    """v1 pickle format (int counts) has no UMI sequence identity and must
    pass through unchanged."""
    v1_map = {"EBER1": 2, "LMP2B": 1}
    assert dedup_cross_gene_umis(v1_map) == v1_map


def test_dedup_cross_gene_no_shared_umis_passthrough():
    """Cells with distinct UMI sequences per gene are not modified."""
    v2_map = {
        "EBER1": {"CAGCTGGGGGAG": 7, "CCTGATGTCAAT": 9},
        "LMP2B": {"GCTAGCTAGCTA": 3},
    }
    result = dedup_cross_gene_umis(v2_map)
    assert result == v2_map


def test_dedup_cross_gene_ebna2_anchor_wins():
    """When BYRF1_EBNA2 is among the candidates, the UMI is attributed to
    EBNA2 regardless of relative read counts. This is the polyproline
    chimera signature: EBNA2 is the dominant chimera anchor on V01555.2.
    """
    # Real failure mode from Younis SRR35978528 / CTACCCAGTGCTAGCC
    v2_map = {
        "BYRF1_EBNA2": {"TTTCCACGCA": 14},
        "LMP2B":       {"TTTCCACGCA": 11},
        "BBRF3":       {"TTTCCACGCA": 1},
    }
    result = dedup_cross_gene_umis(v2_map)
    assert "TTTCCACGCA" in result["BYRF1_EBNA2"]
    assert result["BYRF1_EBNA2"]["TTTCCACGCA"] == 14
    assert "LMP2B" not in result
    assert "BBRF3" not in result


def test_dedup_cross_gene_no_ebna2_uses_max_reads():
    """When BYRF1_EBNA2 is not among the candidates, attribute the shared
    UMI to the gene with the most supporting reads."""
    # A non-EBNA2 chimera shaped like one seen in a primer-enriched library
    v2_map = {
        "BALF5": {"CAGTCTGCGCCG": 10},
        "RPMS1": {"CAGTCTGCGCCG": 10},
        "BGLF2": {"CAGTCTGCGCCG": 10},
    }
    result = dedup_cross_gene_umis(v2_map)
    # All three tie at 10 reads; alphabetical tie-break → BALF5
    total_locations = sum(1 for g in result if "CAGTCTGCGCCG" in result.get(g, {}))
    assert total_locations == 1


def test_dedup_cross_gene_one_umi_ten_genes():
    """A single UMI painted onto ten genes via fake splices must collapse
    to one UMI under one gene. Real failure mode: Younis SRR35978549 /
    CCACTACTCCGCGTTT, UMI AATACATGGC, 10 genes."""
    v2_map = {
        "BYRF1_EBNA2": {"AATACATGGC": 37},
        "BMLF1": {"AATACATGGC": 31},
        "BPLF1": {"AATACATGGC": 21},
        "EBNA3C": {"AATACATGGC": 1},
        "BBRF3": {"AATACATGGC": 2},
        "BALF5": {"AATACATGGC": 1},
        "LMP2B": {"AATACATGGC": 1},
        "BGLF2": {"AATACATGGC": 1},
        "EBNA3B": {"AATACATGGC": 1},
        "BARF0": {"AATACATGGC": 1},
    }
    result = dedup_cross_gene_umis(v2_map)
    # Whole cloud collapses to BYRF1_EBNA2
    assert list(result.keys()) == ["BYRF1_EBNA2"]
    assert result["BYRF1_EBNA2"] == {"AATACATGGC": 37}


def test_dedup_cross_gene_preserves_distinct_umis_in_same_gene():
    """Multiple UMIs under the same gene are independent observations and
    must all survive dedup."""
    v2_map = {
        "EBER1": {"CAGCTGGGGGAG": 7, "CCTGATGTCAAT": 9},
    }
    result = dedup_cross_gene_umis(v2_map)
    assert result["EBER1"] == {"CAGCTGGGGGAG": 7, "CCTGATGTCAAT": 9}


def test_dedup_cross_gene_mixed_legitimate_and_chimeric():
    """One enriched-library cell: 2 legitimate EBER1 UMIs + one chimera
    shared across 3 non-EBNA2 lytic genes. EBER1 must stay intact, the
    shared UMI collapses to one gene. Cell should still have 2 distinct
    EBER1 UMIs intact."""
    v2_map = {
        "EBER1": {"CAGCTGGGGGAG": 7, "CCTGATGTCAAT": 9},
        "BALF5": {"CAGTCTGCGCCG": 10},
        "RPMS1": {"CAGTCTGCGCCG": 10},
        "BGLF2": {"CAGTCTGCGCCG": 10},
    }
    result = dedup_cross_gene_umis(v2_map)
    # Both EBER1 UMIs preserved
    assert result["EBER1"] == {"CAGCTGGGGGAG": 7, "CCTGATGTCAAT": 9}
    # Shared UMI landed in exactly one non-EBER1 gene
    shared_locations = [g for g in result if "CAGTCTGCGCCG" in result.get(g, {})]
    assert len(shared_locations) == 1


def test_score_cohort_dedup_flag_removes_chimera_cloud_from_high_tier():
    """End-to-end: a Younis-style chimera cell should NOT hit HIGH tier
    with dedup on (single UMI painted on 10 genes), but WOULD hit HIGH
    with dedup off (legacy behavior)."""
    import tempfile
    # SRR35978549 CCACTACTCCGCGTTT: 1 UMI, 10 genes, 90+ reads total
    chimera_cell = {
        "BYRF1_EBNA2": {"AATACATGGC": 37},
        "EBNA3B": {"AATACATGGC": 1},
        "EBNA3C": {"AATACATGGC": 1},
        "LMP2B": {"AATACATGGC": 1},
        "BMLF1": {"AATACATGGC": 31},
        "BPLF1": {"AATACATGGC": 21},
    }
    data = {"S1": {0.1: {"BC1": chimera_cell}}}
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "test.pkl"
        with p.open("wb") as f:
            pickle.dump(data, f)
        ct = {("S1", "BC1"): "B_cell"}

        result_dedup_on = score_cohort(p, ct, dedup_cross_gene=True)
        result_dedup_off = score_cohort(p, ct, dedup_cross_gene=False)

    # With dedup: all non-EBNA2 evidence collapses, cell becomes BYRF1_EBNA2
    # only → BELOW (no CLEAN latency gene).
    assert len(result_dedup_on.high_confidence_cells) == 0
    assert len(result_dedup_on.medium_confidence_cells) == 0

    # Without dedup (legacy): EBNA3B + EBNA3C + LMP2B → HIGH tier (3 clean
    # latency genes) and the cell gets called as it did pre-fix.
    assert len(result_dedup_off.high_confidence_cells) == 1
    assert result_dedup_off.high_confidence_cells[0].tier == "HIGH_latency_coherent"


def test_score_cohort_dedup_preserves_legitimate_multi_umi_cell():
    """End-to-end: a cell with independently distinct UMIs under different
    genes (real multi-gene latency) must still be called HIGH after dedup."""
    import tempfile
    # Synthetic real Latency III: 3 CLEAN latency genes, independent UMIs
    real_cell = {
        "EBER1": {"UMI_EBER1_A": 5},
        "LMP2B": {"UMI_LMP2B_A": 4},
        "EBNA3B": {"UMI_EBNA3B_A": 3},
    }
    data = {"S1": {0.1: {"BC1": real_cell}}}
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "test.pkl"
        with p.open("wb") as f:
            pickle.dump(data, f)
        ct = {("S1", "BC1"): "B_cell"}
        result = score_cohort(p, ct, dedup_cross_gene=True)
    assert len(result.high_confidence_cells) == 1
    call = result.high_confidence_cells[0]
    assert call.tier == "HIGH_latency_coherent"
    assert call.n_clean_lat_genes == 3


class TestBartIsLatencyZeroOneOnly:
    """BART may make a cell visible. It may never make it look like Latency II/III.

    BART is transcribed in every latency programme AND during lytic replication,
    so it discriminates no programme on its own. What makes it worth scoring is
    that it is the only polyadenylated EBV transcript in latency 0/I -- the
    population per-cell calling is otherwise blind to. So it is admitted as
    Latency_I evidence and excluded from the Latency_II and Latency_III profiles.
    """

    def test_bart_alone_calls_latency_zero_one(self):
        assert classify_latency_program({"BART": 6}) == "Latency_0_I"

    def test_bart_appears_in_no_latency_ii_or_iii_profile(self):
        from rebveal._call_internal import LATENCY_PROGRAM_GENES as profiles
        assert "BART" in profiles["Latency_I"]
        assert "BART" not in profiles["Latency_II"]
        assert "BART" not in profiles["Latency_III"]

    def test_bart_never_produces_a_latency_ii_or_iii_label(self):
        """BART may make an invisible cell visible at 0/I. It may never manufacture
        a II or III label that the cell's own LMP/EBNA3 evidence did not earn.

        Note {"EBNA1": 4} goes Unresolved -> Latency_0_I when BART is added. That
        is the intended sensitivity gain, not a lift: 0/I is the ceiling BART can
        reach, never II or III.
        """
        for base in ({"EBER1": 4}, {"EBNA1": 4}, {"LMP1": 3}, {"LMP1": 3, "EBNA3B": 3}):
            without = classify_latency_program(dict(base))
            with_bart = classify_latency_program({**base, "BART": 6})
            if with_bart in ("Latency_II", "Latency_III"):
                assert without == with_bart, (
                    f"{base}: BART manufactured {with_bart} from {without}")
            else:
                assert with_bart in (without, "Latency_0_I"), (
                    f"{base}: BART changed {without} -> {with_bart}")

    def test_real_latency_iii_still_wins_over_bart(self):
        assert classify_latency_program({"BART": 6, "LMP1": 2, "EBNA3B": 2}) == "Latency_III"


class TestBartAntisenseLyticIsNotLatencyEvidence:
    """The BARTs run antisense to the BALF region. That is EBV architecture.

    BART's 3,829 exonic bases on V01555.2 are overlapped by BALF3 (1,688 bp),
    BALF5 (1,148), BALF4 (770) and LF1 (133). When a library is not
    strand-resolved, `assign_genes_cigar_aware` returns every overlap and
    `count_bam` credits all of them, so a BART count and a BALF count are the
    same reads. Measured on the Raji fixture: 267 of 268 reads assigned BART are
    also assigned one of these; exactly 1 is BART alone.

    Before this guard, a purely lytic BALF3+ cell classified as Latency_0_I at
    tier MEDIUM_latency_single -- a lytic cell called latent.
    """

    def test_phantom_lf1_is_not_in_the_guard_set(self):
        """LF1's rescue-GTF record was 1,257 bases of the BART promoter region
        mislifted by +458 (100.0% identity to NC 138,454-139,710, 25.0% to real
        LF1). Guarding on it suppressed real BART evidence using a gene that is
        94.6% absent from B95-8."""
        from rebveal._latency_composition import BART_ANTISENSE_LYTIC
        assert "LF1" not in BART_ANTISENSE_LYTIC
        assert "LF2" in BART_ANTISENSE_LYTIC
        assert bart_is_admissible({"BART", "LF1"})

    @pytest.mark.parametrize("partner", ["BALF3", "BALF4", "BALF5", "LF2"])
    def test_bart_with_its_antisense_partner_is_not_latency(self, partner):
        cell = {"BART": 6, partner: 6}
        assert classify_latency_program(cell) != "Latency_0_I"
        assert score_cell(cell)[0] == "BELOW"

    @pytest.mark.parametrize("partner", ["BALF3", "BALF4", "BALF5", "LF2"])
    def test_bart_does_not_count_as_a_clean_gene_when_ambiguous(self, partner):
        _tier, _n, genes = score_cell({"BART": 6, partner: 6, "LMP1": 3})
        assert "BART" not in genes

    def test_unambiguous_bart_is_still_admitted(self):
        """The guard must not cost the sensitivity it was added to gain."""
        assert bart_is_admissible({"BART"})
        assert score_cell({"BART": 6})[0] == "MEDIUM_latency_single"

    def test_bart_with_a_non_antisense_lytic_gene_is_still_admissible(self):
        """BZLF1 is nowhere near the BART locus; it carries no ambiguity."""
        assert bart_is_admissible({"BART", "BZLF1"})


class TestLatencyTwoVersusThreeDiscriminator:
    """Latency II is the Qp-driven default programme: EBNA1 + LMPs, and BY
    DEFINITION no EBNA2, no EBNA3, no EBNA-LP. Latency III is Cp/Wp-driven and
    adds exactly those three. So any of them alongside an LMP means III.

    Before this, only EBNA3A/B/C counted. `{LMP1, EBNA2}` -- the most
    definitional latency III profile there is -- returned Latency_II, and the
    EBNA-LP rule was shadowed by the `lmps and not ebna3s` branch above it. On
    the Raji fixture (a latency III line) that left 87 cells in Latency_II while
    0 carried EBNA3, 7 carried EBNA2 and 6 carried EBNA-LP.
    """

    @pytest.mark.parametrize("marker", ["BYRF1_EBNA2", "EBNA3A", "EBNA3B", "EBNA3C",
                                        "EBNA-LP_locus", "EBNA-LP_exon"])
    def test_any_latency_iii_marker_with_an_lmp_gives_iii(self, marker):
        assert classify_latency_program({"LMP1": 3, marker: 3}) == "Latency_III"

    @pytest.mark.parametrize("lmp", ["LMP1", "LMP2A", "LMP2B", "LMP2_TRfusion"])
    def test_lmp_without_a_iii_marker_stays_ii(self, lmp):
        assert classify_latency_program({lmp: 3}) == "Latency_II"

    def test_qp_profile_is_latency_ii_not_iii(self):
        """EBNA1 is expressed in every programme, so it must not upgrade a call."""
        assert classify_latency_program({"LMP1": 3, "EBNA1": 5}) == "Latency_II"

    def test_ebna2_alone_does_not_upgrade(self):
        """EBNA2 is CHIMERA_PRONE (polyC tract); it may corroborate, not carry."""
        assert classify_latency_program({"BYRF1_EBNA2": 3}) != "Latency_III"

    def test_lytic_still_wins_over_a_iii_marker(self):
        assert classify_latency_program(
            {"LMP1": 3, "BYRF1_EBNA2": 3, "BZLF1": 2}) == "Mixed_latent_lytic"


class TestAmbientRelativeLyticCall:
    """A cell is lytic when it MAKES lytic RNA, not when it sits next to a cell
    that burst.

    Every droplet inherits free RNA from cells lysed in processing, so in an
    EBV-rich library presence of a lytic transcript carries no information: in
    one LCL spike-in library the MEDIAN cell holds zero BMRF1, the top 1% of cells hold
    90.8% of it, and only 48 cells (0.2%) exceed 10% BMRF1 -- yet presence-based
    calling labelled 8,240 cells lytic. Measured against each library's own
    ambient, that becomes 482 / 177 / 11 on LCL1 / LCL2 / Raji.
    """

    #: Roughly LCL1's measured ambient: switch genes ~10% of ambient EBV.
    AMBIENT = {"BMRF1": 0.0114, "BMLF1": 0.0102, "BHRF1": 0.0343, "BZLF1": 0.0008,
               "BRLF1": 0.0006, "BALF2": 0.004, "BALF5": 0.003, "BHLF1": 0.002,
               "BSLF1": 0.001, "BBLF2_BBLF3": 0.001}

    def test_a_single_ambient_molecule_is_not_lytic(self):
        """1 BMRF1 in a 38-UMI cell is BELOW what the soup predicts."""
        assert not lytic_exceeds_ambient({"LMP2A": 30, "LMP1": 7, "BMRF1": 1}, self.AMBIENT)

    def test_a_reactivating_cell_is_lytic(self):
        cell = {"LMP2A": 300, "BMRF1": 72, "BMLF1": 40, "LMP1": 20}
        assert lytic_exceeds_ambient(cell, self.AMBIENT)

    def test_depth_is_handled_without_a_threshold(self):
        """The same molecule count means different things at different depths."""
        assert not lytic_exceeds_ambient({"LMP2A": 600, "LMP1": 98, "BMRF1": 2}, self.AMBIENT)
        assert lytic_exceeds_ambient({"LMP2A": 5, "BZLF1": 3}, self.AMBIENT)

    def test_no_profile_falls_back_rather_than_calling_nothing_lytic(self):
        """Absent a profile the caller MUST use the presence rule; returning
        False here would silently make every library non-lytic."""
        assert not lytic_exceeds_ambient({"BZLF1": 50}, None)
        assert classify_latency_program({"LMP1": 5, "BZLF1": 3}) == "Mixed_latent_lytic"

    def test_latency_iii_survives_an_ambient_lytic_molecule(self):
        cell = {"LMP1": 20, "EBNA3B": 8, "BYRF1_EBNA2": 5, "LMP2A": 10, "BMRF1": 1}
        assert classify_latency_program(cell) == "Mixed_latent_lytic"      # presence
        assert classify_latency_program(
            cell, ambient_profile=self.AMBIENT) == "Latency_III"           # ambient-relative


class TestAmbientProfileEstimation:
    """The profile must come from EMPTY DROPLETS, and refuse rather than guess."""

    def test_missing_raw_matrix_returns_empty_not_a_fabricated_profile(self, tmp_path):
        assert estimate_ambient_profile(tmp_path, set(), {"BMRF1"}) == {}

    def test_profile_excludes_called_cells_and_high_umi_barcodes(self, tmp_path):
        raw = tmp_path / "raw"
        raw.mkdir()
        (raw / "features.tsv").write_text("BMRF1\tBMRF1\tGene\nLMP1\tLMP1\tGene\n")
        (raw / "barcodes.tsv").write_text("CELL\nEMPTY\nLARGEDROP\n")
        # gene, barcode, count. CELL is called; LARGEDROP exceeds max_empty_umi.
        (raw / "matrix.mtx").write_text(
            "%%MatrixMarket matrix coordinate integer general\n%\n2 3 4\n"
            "1 1 900\n2 2 10\n1 2 5\n1 3 5000\n")
        prof = estimate_ambient_profile(tmp_path, {"CELL"}, {"BMRF1", "LMP1"},
                                        max_empty_umi=1000)
        assert set(prof) == {"BMRF1", "LMP1"}
        assert abs(prof["LMP1"] - 10 / 15) < 1e-9, "CELL and LARGEDROP must be excluded"


class TestLatencyIIbAndWpRestricted:
    """EBNA2/EBNA3 or EBNA-LP without an LMP are NAMED states, not unknowns.

    Both labels already existed -- Latency_IIb in the README (Messinger 2019,
    PMID 31266868), Wp_restricted in the splice cascade -- while the composition
    classifier had no branch for either. On one LCL spike-in library that sent 98.5% of the
    Unresolved bucket (3,378 of 3,430 cells, all carrying a CLEAN latency gene)
    into a label that means "we do not know".
    """

    def test_ebna2_without_an_lmp_is_latency_iib(self):
        assert classify_latency_program({"BYRF1_EBNA2": 3}) == "Latency_IIb"

    def test_ebna3_without_an_lmp_is_latency_iib(self):
        assert classify_latency_program({"EBNA3B": 3}) == "Latency_IIb"

    def test_ebna_lp_without_ebna2_or_lmp_is_wp_restricted(self):
        """EBNA-LP is Cp/Wp-driven, so it cannot be Qp-driven latency I/II."""
        assert classify_latency_program({"EBNA-LP_locus": 5}) == "Wp_restricted"

    def test_adding_an_lmp_still_gives_latency_iii(self):
        """The new branches must not intercept a genuine latency III call."""
        assert classify_latency_program({"BYRF1_EBNA2": 3, "LMP1": 4}) == "Latency_III"
        assert classify_latency_program({"EBNA-LP_locus": 5, "LMP1": 4}) == "Latency_III"

    def test_lytic_still_wins(self):
        assert classify_latency_program({"BYRF1_EBNA2": 3, "BZLF1": 2}) != "Latency_IIb"
