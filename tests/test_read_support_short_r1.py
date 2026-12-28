"""A 28 bp R1 library counts exactly as it did before 1.18.0.

On a 28 bp R1 nothing is recovered from R1, so a read pair reaches the BAM as
1 record with its own query name. Counting fragments and counting alignments
must then give the same per-UMI numbers at every match threshold.

The alignment counter is restated here as a drop-in for `FragmentTally`, with
the loop `count_bam` ran before 1.18.0: one increment per qualifying alignment,
at each threshold it qualifies for. `count_bam` is run twice on one BAM, once
with each tally, and the two outputs are compared.

Synthetic reads only. The same comparison on a real 28 bp R1 library has not
been done in this repository.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pytest

from rebveal import _build_pickle
from rebveal._build_pickle import (MATCH_FRAC_THRESHOLDS, count_bam,
                                   load_gtf_intervals)
from tests._synthetic_bam import (REVERSE, SECONDARY, SUPPLEMENTARY, Read,
                                  read_pair, write_bam, write_gtf)

GENES = ("EBER1", "LMP1", "EBNA1")
Counts = Dict[float, Dict[str, Dict[str, Dict[str, int]]]]


class AlignmentTally:
    """The pre-1.18.0 rule: every qualifying alignment adds 1."""

    def __init__(self, thresholds: Sequence[float]) -> None:
        self._thresholds: Tuple[float, ...] = tuple(thresholds)
        self._per: Dict[float, Dict[str, Dict[str, Counter]]] = {
            t: defaultdict(lambda: defaultdict(Counter)) for t in self._thresholds}

    def add(self, barcode: str, gene: str, umi: str, query_name: Optional[str],
            n_levels: int) -> None:
        for threshold in self._thresholds[:max(n_levels, 0)]:
            self._per[threshold][barcode][gene][umi] += 1

    def counts(self) -> Counts:
        return {t: {bc: {g: dict(u) for g, u in genes.items()}
                    for bc, genes in cells.items()}
                for t, cells in self._per.items()}


def _both(tmp_path: Path, reads: List[Read],
          monkeypatch: pytest.MonkeyPatch) -> Tuple[Counts, Counts]:
    """(fragment-counted, alignment-counted) output of `count_bam`."""
    gtf = write_gtf(tmp_path / "mini.gtf", GENES)
    bam = write_bam(tmp_path / "mini.bam", GENES, reads)
    intervals = load_gtf_intervals(gtf)
    by_fragment, _ = count_bam(bam, intervals, mask_bed=None, strand_mode="unstranded")
    monkeypatch.setattr(_build_pickle, "FragmentTally", AlignmentTally)
    by_alignment, _ = count_bam(bam, intervals, mask_bed=None, strand_mode="unstranded")
    return by_fragment, by_alignment


def _short_r1_library() -> List[Read]:
    """One record per read pair, both strands, some clipped, some not primary."""
    clipped = [(0, 50), (4, 70)]       # 50 of 120 bases match: misses the top bin
    reads: List[Read] = []
    n = 0
    for cell, depth in (("CELLA", 1), ("CELLB", 2), ("CELLC", 5)):
        for g, gene in enumerate(GENES):
            for u in range(3):
                seed = 7919 * (depth * 100 + g * 10 + u) + 104729
                umi = "".join("ACGT"[(seed >> (2 * k)) & 3] for k in range(10))
                for i in range(depth + u):
                    n += 1
                    flag = REVERSE if n % 2 else 0
                    reads.append((f"read{n}", gene, cell, umi, flag,
                                  clipped if n % 5 == 0 else None))
    # Never counted by either rule.
    reads.append(("sec1", "EBER1", "CELLA", "ACGTACGTAC", SECONDARY, None))
    reads.append(("sup1", "EBER1", "CELLA", "ACGTACGTAC", SUPPLEMENTARY, None))
    return reads


def test_single_record_pairs_count_the_same_under_both_rules(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    reads = _short_r1_library()
    assert len({r[0] for r in reads}) == len(reads), "one record per query name"
    by_fragment, by_alignment = _both(tmp_path, reads, monkeypatch)
    assert set(by_fragment) == set(MATCH_FRAC_THRESHOLDS)
    assert by_fragment == by_alignment
    # The fixture is not trivial: supports above 1 exist, and the clipped
    # alignments make the thresholds differ.
    supports = {n for cell in by_fragment[min(MATCH_FRAC_THRESHOLDS)].values()
                for umis in cell.values() for n in umis.values()}
    assert max(supports) >= 5 and 1 in supports
    assert by_fragment[min(MATCH_FRAC_THRESHOLDS)] != by_fragment[max(MATCH_FRAC_THRESHOLDS)]


def test_the_alignment_rule_is_live_on_a_long_r1_library(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Same harness, long-R1 reads: the two rules must disagree, 1 against 2."""
    reads = read_pair("frag1", "EBER1", "CELLA", "ACGTACGTAC")
    by_fragment, by_alignment = _both(tmp_path, reads, monkeypatch)
    for threshold in MATCH_FRAC_THRESHOLDS:
        assert by_fragment[threshold]["CELLA"]["EBER1"] == {"ACGTACGTAC": 1}
        assert by_alignment[threshold]["CELLA"]["EBER1"] == {"ACGTACGTAC": 2}
