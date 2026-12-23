"""Tests for the NC_007605 rebveal-compatible GTF.

Asserts that every caller latency/lytic gene resolves to at least one exon
feature in the emitted GTF, and spot-checks the biological placement of a
few landmark genes against known NC_007605 coordinates.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Dict, List, Tuple

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
GTF_PATH = REPO_ROOT / "src" / "rebveal" / "reference" / "ebv_nc007605.gtf"

CALLER_GENES = [
    "EBNA1",
    "BYRF1_EBNA2",
    "EBNA-LP_exon",
    "EBNA3B",
    "EBNA3C",
    "LMP1",
    "LMP2A",
    "LMP2B",
    "EBER1",
    "EBER2",
    "BZLF1",
    "BRLF1",
]

_GENE_ID_RE = re.compile(r'gene_id "([^"]+)"')


def _load_features() -> Dict[str, List[Tuple[int, int, str]]]:
    """Map gene_id -> list of (start, end, strand) from GTF exon lines."""
    assert GTF_PATH.exists(), f"GTF not found: {GTF_PATH}"
    features: Dict[str, List[Tuple[int, int, str]]] = {}
    for line in GTF_PATH.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] != "exon":
            continue
        match = _GENE_ID_RE.search(cols[8])
        assert match, f"no gene_id in line: {line}"
        gene_id = match.group(1)
        start, end, strand = int(cols[3]), int(cols[4]), cols[6]
        features.setdefault(gene_id, []).append((start, end, strand))
    return features


@pytest.fixture(scope="module")
def features() -> Dict[str, List[Tuple[int, int, str]]]:
    return _load_features()


@pytest.mark.parametrize("gene_id", CALLER_GENES)
def test_caller_gene_resolves(features, gene_id):
    """Every caller gene must have >= 1 exon feature."""
    assert gene_id in features, f"{gene_id} missing from GTF"
    assert len(features[gene_id]) >= 1


def test_ebna3b_and_3c_are_separate(features):
    """EBNA3B and EBNA3C must occupy distinct (non-identical) spans."""
    b_spans = {(s, e) for s, e, _ in features["EBNA3B"]}
    c_spans = {(s, e) for s, e, _ in features["EBNA3C"]}
    assert b_spans, "EBNA3B has no spans"
    assert c_spans, "EBNA3C has no spans"
    assert b_spans != c_spans, "EBNA3B and EBNA3C map to identical spans"
    # EBNA3B lies upstream (lower coords) of EBNA3C on NC_007605.
    assert min(s for s, _ in b_spans) < min(s for s, _ in c_spans)


def _span(feats: List[Tuple[int, int, str]]) -> Tuple[int, int]:
    return min(s for s, _, _ in feats), max(e for _, e, _ in feats)


def test_lmp1_near_right_end(features):
    """LMP1 sits toward the right end of NC_007605 (~166,000-169,500)."""
    lo, hi = _span(features["LMP1"])
    assert 166000 <= lo <= 169500, (lo, hi)
    assert 166000 <= hi <= 169500, (lo, hi)
    assert all(strand == "-" for _, _, strand in features["LMP1"])


def test_ebna_lp_in_w_repeat_region(features):
    """EBNA-LP_exon lies in the W-repeat region (~14,000-40,000)."""
    lo, hi = _span(features["EBNA-LP_exon"])
    assert lo >= 14000, (lo, hi)
    assert hi <= 40000, (lo, hi)


def test_bzlf1_brlf1_near_90kb(features):
    """BZLF1 and BRLF1 sit in the immediate-early ~90 kb region, minus strand."""
    for gene in ("BZLF1", "BRLF1"):
        lo, hi = _span(features[gene])
        assert 88000 <= lo <= 95000, (gene, lo, hi)
        assert 88000 <= hi <= 95000, (gene, lo, hi)
        assert all(strand == "-" for _, _, strand in features[gene])


def test_byrf1_ebna2_placement(features):
    """BYRF1_EBNA2 (EBNA-2) lies around ~36,000-37,700."""
    lo, hi = _span(features["BYRF1_EBNA2"])
    assert 35000 <= lo <= 38000, (lo, hi)
