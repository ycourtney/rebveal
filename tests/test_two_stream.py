"""Two-stream merge: molecules must be counted ONCE, with arm provenance kept.

Both arms come from the same RT reaction (EBVseq primers spiked at RT), so a
(barcode, UMI) is the same physical molecule in both libraries. Counting it per
arm double-counts. Measured overlap on the 2026-09 cohort is 0.7% -- small, but
5 real molecules that must not be counted twice.
"""
import pytest

from rebveal._two_stream import (POOLABLE_ARMS, Molecule, arm_summary,
                                 merge_arms, per_cell)


def _arm(*triples):
    return {(bc, umi): (reads, frozenset(genes))
            for bc, umi, reads, genes in triples}


def test_a_molecule_in_both_arms_is_counted_once():
    m = merge_arms({
        "gex":  _arm(("bc1", "AAA", 3, ["EBER1"])),
        "eber": _arm(("bc1", "AAA", 9, ["EBER1"])),
    })
    assert len(m) == 1
    assert m[0].arms == {"gex", "eber"}
    assert m[0].corroborated is True
    assert m[0].reads == {"gex": 3, "eber": 9}
    assert m[0].total_reads == 12


def test_complementary_arms_union_rather_than_collide():
    m = merge_arms({
        "gex":  _arm(("bc1", "AAA", 2, ["BARF0"])),
        "eber": _arm(("bc1", "BBB", 2, ["EBER1"])),
    })
    assert len(m) == 2
    assert all(not x.corroborated for x in m)
    assert per_cell(m)["bc1"]["molecules"] == 2


def test_gene_sets_union_across_arms():
    m = merge_arms({
        "gex":  _arm(("bc1", "AAA", 2, ["BALF3"])),
        "eber": _arm(("bc1", "AAA", 2, ["BARF0"])),
    })
    assert m[0].genes == {"BALF3", "BARF0"}


def test_a_non_poolable_arm_raises_rather_than_warns():
    """TWIST on gDNA/saliva has no cell barcodes. Merging it is a category error."""
    with pytest.raises(ValueError, match="not poolable"):
        merge_arms({"twist_gdna": _arm(("bc1", "AAA", 2, ["EBNA1"]))})


def test_twist_cdna_is_poolable():
    assert "twist_cdna" in POOLABLE_ARMS
    m = merge_arms({"twist_cdna": _arm(("bc1", "AAA", 2, ["LMP2A"]))})
    assert len(m) == 1


def test_arm_summary_reports_the_overlap_fraction():
    m = merge_arms({
        "gex":  _arm(("bc1", "AAA", 2, []), ("bc1", "CCC", 2, [])),
        "eber": _arm(("bc1", "AAA", 2, []), ("bc2", "DDD", 2, [])),
    })
    s = arm_summary(m)
    assert s["molecules_pooled"] == 3
    assert s["molecules_by_arm"] == {"gex": 2, "eber": 2}
    assert s["molecules_corroborated"] == 1
    assert s["overlap_fraction"] == pytest.approx(1 / 3)


def test_pooled_never_exceeds_the_sum_of_arms():
    """The property that makes double-counting impossible."""
    m = merge_arms({
        "gex":  _arm(("b", "1", 2, []), ("b", "2", 2, []), ("b", "3", 2, [])),
        "eber": _arm(("b", "2", 2, []), ("b", "3", 2, []), ("b", "4", 2, [])),
    })
    s = arm_summary(m)
    assert s["molecules_pooled"] == 4
    assert s["molecules_pooled"] <= sum(s["molecules_by_arm"].values())
    assert s["molecules_pooled"] == 6 - s["molecules_corroborated"]


def test_per_cell_keeps_every_rung_available():
    m = merge_arms({
        "gex":  _arm(("bc1", "AAA", 2, ["BARF0"]), ("bc1", "BBB", 2, ["BALF3"])),
        "eber": _arm(("bc1", "AAA", 2, ["EBER1"]), ("bc2", "CCC", 2, ["EBER1"])),
    })
    c = per_cell(m)
    assert c["bc1"]["molecules"] == 2
    assert c["bc1"]["corroborated"] == 1
    assert c["bc1"]["by_arm"] == {"gex": 2, "eber": 1}
    assert c["bc2"]["by_arm"] == {"eber": 1}
    assert set(c["bc1"]["genes"]) == {"BARF0", "BALF3", "EBER1"}


def test_empty_input_is_not_an_error():
    assert merge_arms({}) == []
    assert arm_summary([])["overlap_fraction"] == 0.0
