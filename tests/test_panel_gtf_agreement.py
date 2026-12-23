"""Every panel gene must exist in the GTF, or the caller scores a name silently.

THE DEFECT, and why a preflight and not just a rename
-----------------------------------------------------
The latency panel names `EBNA-LP_exon`. The packaged GTFs use that name. The
star_RESCUE GTF -- which is what many per-cell calls actually run on --
names the same locus `EBNA-LP_locus`, and carries 36 exons under it.

So on the cohort's own substrate the panel asked for a gene that did not exist,
matched nothing, and reported no error. Measured cost: 4.2% of true positives.

Renaming fixes this instance. A preflight fixes the class: any panel gene absent
from the GTF in use is a silent zero for that gene, and silent zeros are the
failure mode this project has been burned by more than any other. The run must
say so.

Both names are carried in the panel because only one of them exists in any given
GTF -- the same reasoning as the legacy BART ORF names -- so the union can never
double-count. The preflight asserts that too.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

from rebveal._run import _DEF_LATENCY, check_panel_against_gtf

from rebveal._reference_set import BUILDS

REF = Path(__file__).resolve().parents[1] / "src" / "rebveal" / "reference"
#: Every packaged build, straight from the registry -- never a hand-kept list.
GTFS = sorted({spec["gtf"] for spec in BUILDS.values()})
_GENE_RE = re.compile(r'gene_name "([^"]+)"')

# Imported, never redefined: a test that keeps its own copy of the production
# alias groups silently stops testing them the moment they diverge.
from rebveal._run import _EXCLUSIVE_NAME_ALIASES, _PANEL_ALIAS_GROUPS

EBNA_LP_ALIASES = next(g for g in _EXCLUSIVE_NAME_ALIASES if "EBNA-LP_exon" in g)
BART_ALIASES = next(g for g in _EXCLUSIVE_NAME_ALIASES if "BART" in g)


def _genes(gtf: Path) -> set:
    out = set()
    with gtf.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            m = _GENE_RE.search(f[8])
            if m:
                out.add(m.group(1))
    return out


def test_panel_carries_both_ebna_lp_names():
    """Otherwise the rescue substrate scores no EBNA-LP at all."""
    assert EBNA_LP_ALIASES <= set(_DEF_LATENCY), (
        f"panel must tolerate both EBNA-LP spellings; has "
        f"{sorted(EBNA_LP_ALIASES & set(_DEF_LATENCY))}"
    )


@pytest.mark.parametrize("gtf", GTFS, ids=lambda p: p.name)
def test_no_gtf_contains_two_names_for_one_locus(gtf):
    """The union is only safe while exactly one alias is present per GTF."""
    genes = _genes(gtf)
    for aliases in _EXCLUSIVE_NAME_ALIASES:
        label = sorted(aliases)[0]
        present = aliases & genes
        assert len(present) <= 1, (
            f"{gtf.name} carries {sorted(present)} for {label}; the panel lists "
            "all aliases and would double-count this locus"
        )


@pytest.mark.parametrize("gtf", GTFS, ids=lambda p: p.name)
def test_every_panel_gene_resolves_after_alias_collapse(gtf):
    """No panel entry may be dead on a packaged GTF."""
    # Exercise the PRODUCTION collapse, not a second implementation of it. The
    # reimplementation here knew only two alias groups, so when a third was added
    # this test failed on a panel entry that production resolves correctly --
    # i.e. it was testing its own copy, not the shipped behaviour.
    genes = _genes(gtf)
    unresolved = check_panel_against_gtf(_DEF_LATENCY, genes)
    assert not unresolved, f"{gtf.name}: panel genes match nothing: {unresolved}"


def test_preflight_reports_genes_that_match_nothing():
    """The general guard: a panel gene absent from the GTF must be announced."""
    genes = {"EBNA1", "LMP1", "BART"}
    missing = check_panel_against_gtf(["EBNA1", "LMP1", "BART", "NOT_A_GENE"], genes)
    assert missing == ["NOT_A_GENE"]


def test_preflight_is_quiet_when_an_alias_covers_the_locus():
    genes = {"EBNA-LP_locus", "BART"}
    missing = check_panel_against_gtf(["EBNA-LP_exon", "EBNA-LP_locus", "BART"], genes)
    assert missing == [], f"alias sibling should satisfy the check, got {missing}"
