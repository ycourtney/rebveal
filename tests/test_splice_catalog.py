"""Tests for the NC_007605 documented splice-junction catalog.

Asserts that every catalog entry marked ``canonical`` actually carries the
GT-AG (forward) or CT-AC (reverse) splice motif at its recorded donor/acceptor
coordinates in the NC_007605 sequence, that non-canonical entries are marked
rather than silently dropped, and that the key latency splice programs
(EBNA-LP W-repeat junctions, LMP1, LMP2A) are represented. The LMP2A
origin-wrapping junction must have a short intron, not a bogus ~164 kb span.

The motif check here is an independent re-implementation of
``rebveal._splice_scan.check_splice_site`` so the catalog is validated against
the reference, not against the code that produced it.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DIR = REPO_ROOT / "src" / "rebveal" / "reference"
CATALOG_PATH = REFERENCE_DIR / "ebv_nc007605_splice_catalog.yaml"
SUPPLEMENT_PATH = REFERENCE_DIR / "ebv_nc007605_splice_catalog_supplement.yaml"
FASTA_PATH = REFERENCE_DIR / "NC_007605.fna"

FORWARD_CANONICAL = {"GT-AG", "GC-AG"}
REVERSE_CANONICAL = {"CT-AC", "CT-GC"}


def _load_sequence() -> str:
    assert FASTA_PATH.exists(), (
        f"NC_007605 FASTA not found: {FASTA_PATH}. "
        "Run tools/twist/make_splice_catalog.py to seed it."
    )
    parts: List[str] = []
    for line in FASTA_PATH.read_text().splitlines():
        if line.startswith(">"):
            continue
        parts.append(line.strip())
    seq = "".join(parts).upper()
    assert seq, "empty NC_007605 sequence"
    return seq


def _load_catalog() -> List[dict]:
    assert CATALOG_PATH.exists(), (
        f"catalog not found: {CATALOG_PATH}. "
        "Run tools/twist/make_splice_catalog.py."
    )
    entries = yaml.safe_load(CATALOG_PATH.read_text())
    assert isinstance(entries, list) and entries, "catalog is empty"
    return entries


def _base(seq: str, pos_1based: int) -> str:
    """1-based lookup with origin wrap (circular genome)."""
    return seq[(pos_1based - 1) % len(seq)]


def _dinuc(seq: str, first_pos_1based: int) -> str:
    return _base(seq, first_pos_1based) + _base(seq, first_pos_1based + 1)


def _observed_motif(seq: str, entry: dict) -> str:
    """Recompute the donor-acceptor motif from the reference coordinates."""
    donor_di = _dinuc(seq, entry["donor"])
    acceptor_di = _dinuc(seq, entry["acceptor"] - 1)
    return f"{donor_di}-{acceptor_di}"


@pytest.fixture(scope="module")
def sequence() -> str:
    return _load_sequence()


@pytest.fixture(scope="module")
def sequences() -> dict:
    """Every contig this catalog names, keyed by name.

    A single-sequence fixture verified EVERY entry against NC_007605, including
    the ones on EBV_DEL -- so an EBV_DEL junction that is clean GT-AG on its own
    contig read as GG-CC and the test "caught" a defect that was its own. Entries
    carry `contig` now, so honour it.
    """
    seqs = {"NC_007605.1": _load_sequence()}
    extra = {
        "EBV_DEL": REFERENCE_DIR / "rescue" / "EBV_DEL.fa",
        "V01555.2": REFERENCE_DIR / "V01555.2.fna",
        "V01555_TRJUNC": REFERENCE_DIR / "rescue" / "V01555_TRJUNC.fa",
    }
    for name, path in extra.items():
        if path.exists():
            seqs[name] = "".join(
                l.strip() for l in path.read_text().splitlines()
                if not l.startswith(">")).upper()
    return seqs


def _seq_for(sequences: dict, entry: dict, default: str) -> str:
    return sequences.get(entry.get("contig", "NC_007605.1"), default)


@pytest.fixture(scope="module")
def catalog() -> List[dict]:
    return _load_catalog()


def test_sequence_length(sequence: str) -> None:
    assert len(sequence) == 171_823


def test_required_fields(catalog: List[dict]) -> None:
    required = {
        "name", "gene", "donor", "acceptor",
        "strand", "intron_len", "program", "motif",
    }
    for entry in catalog:
        missing = required - set(entry)
        assert not missing, f"{entry.get('name')} missing keys: {missing}"


def test_canonical_entries_have_canonical_motif(
    sequence: str, sequences: dict, catalog: List[dict]
) -> None:
    """Every entry flagged canonical must validate against the reference."""
    for entry in catalog:
        if not entry.get("canonical", entry["motif"] != "non-canonical"):
            continue
        observed = _observed_motif(_seq_for(sequences, entry, sequence), entry)
        assert observed == entry["motif"], (
            f"{entry['name']}: recorded motif {entry['motif']} != "
            f"observed {observed} at donor={entry['donor']} "
            f"acceptor={entry['acceptor']}"
        )
        pool = FORWARD_CANONICAL if entry["strand"] == "+" else REVERSE_CANONICAL
        assert observed in pool, (
            f"{entry['name']} ({entry['strand']}) motif {observed} "
            f"not canonical for its strand"
        )


def test_noncanonical_entries_are_marked_not_dropped(
    sequence: str, sequences: dict, catalog: List[dict]
) -> None:
    """Non-canonical junctions stay in the catalog, explicitly marked."""
    for entry in catalog:
        observed = _observed_motif(_seq_for(sequences, entry, sequence), entry)
        strand_pool = (
            FORWARD_CANONICAL if entry["strand"] == "+" else REVERSE_CANONICAL
        )
        if observed not in strand_pool:
            assert entry["motif"] == "non-canonical", (
                f"{entry['name']} has non-canonical motif {observed} but is "
                f"not marked non-canonical"
            )
            assert entry.get("canonical") is False


def test_key_latency_genes_represented(catalog: List[dict]) -> None:
    genes = {e["gene"] for e in catalog}
    for required_gene in ("EBNA-LP_exon", "LMP1", "LMP2A"):
        assert required_gene in genes, f"{required_gene} absent from catalog"

    # EBNA-LP W-repeat junctions: many introns in one leader transcript.
    ebna_lp = [e for e in catalog if e["gene"] == "EBNA-LP_exon"]
    assert len(ebna_lp) >= 10, "expected the EBNA-LP W-repeat junction ladder"
    assert all(e["program"] == "leader" for e in ebna_lp)


def test_lmp2a_origin_wrap_is_short(catalog: List[dict]) -> None:
    """The LMP2A origin-crossing junction must not be a bogus ~164 kb intron."""
    wrap = [e for e in catalog if e.get("origin_wrapping")]
    assert wrap, "expected an origin-wrapping junction (LMP2A)"
    for entry in wrap:
        assert entry["gene"] == "LMP2A"
        assert entry["intron_len"] < 10_000, (
            f"{entry['name']} origin-wrap intron {entry['intron_len']} bp "
            "looks like an unhandled genome-spanning intron"
        )
        # donor near the genome end, acceptor near the origin.
        assert entry["donor"] > 100_000 and entry["acceptor"] < 5_000


def test_intron_lengths_positive(catalog: List[dict]) -> None:
    for entry in catalog:
        assert entry["intron_len"] > 0, f"{entry['name']} non-positive intron"


# ---------------------------------------------------------------------------
# Cross-transcript latency-junction supplement (leader/U -> EBNA2/EBNA3/EBNA1)
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def supplement() -> List[dict]:
    assert SUPPLEMENT_PATH.exists(), f"supplement not found: {SUPPLEMENT_PATH}"
    entries = yaml.safe_load(SUPPLEMENT_PATH.read_text())
    assert isinstance(entries, list) and entries, "supplement is empty"
    return entries


def test_supplement_entries_are_canonical(sequence: str,
                                          supplement: List[dict], sequences: dict) -> None:
    """Every supplement junction's donor/acceptor is a real canonical motif.

    Re-derived from NC_007605.fna, independent of the GenBank source. Catches a
    mistyped coordinate: a CDS start (ATG) would not sit on a GT-AG boundary.
    """
    for entry in supplement:
        observed = _observed_motif(_seq_for(sequences, entry, sequence), entry)
        valid = FORWARD_CANONICAL if entry["strand"] == "+" else REVERSE_CANONICAL
        if entry.get("canonical"):
            assert observed in valid, (
                f"{entry['name']} claims canonical but observed {observed} "
                f"at donor {entry['donor']}/acceptor {entry['acceptor']}"
            )
            assert observed == entry["motif"], (
                f"{entry['name']} motif {entry['motif']} != observed {observed}"
            )


def test_supplement_required_fields(supplement: List[dict]) -> None:
    required = {"name", "gene", "donor", "acceptor", "strand",
                "intron_len", "program", "motif"}
    for entry in supplement:
        assert required <= set(entry), f"{entry['name']} missing fields"
        assert entry["intron_len"] == entry["acceptor"] - entry["donor"] + 1


def test_supplement_covers_ebna2_and_ebna3(supplement: List[dict]) -> None:
    """The genes the base catalog cannot reach are now represented."""
    genes = {e["gene"] for e in supplement}
    assert "BYRF1_EBNA2" in genes  # was absent from the base catalog entirely
    assert {"EBNA3A", "EBNA3B", "EBNA3C", "EBNA1"} <= genes


def test_supplement_names_disjoint_from_base(catalog: List[dict],
                                             supplement: List[dict]) -> None:
    """No name collisions, so merge is unambiguous."""
    base = {e["name"] for e in catalog}
    assert base.isdisjoint({e["name"] for e in supplement})
