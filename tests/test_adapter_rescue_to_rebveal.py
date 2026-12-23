"""Tests for the star_RESCUE -> rebveal pickle adapter.

Three defects are pinned here, each of which produced a silent, plausible-looking zero:

1. **String threshold keys.** ``_call_internal.THRESHOLD_OPTIONS`` is a list of *floats* and
   every lookup is ``pkl[sample].get(t)``. ``{'0.1': ...}.get(0.1)`` is ``None``, so every
   sample resolved to ``{}`` -- a cohort-wide zero indistinguishable from a biological one.

2. **Contig fallback for the gene name.** ``ebv_percell.sh`` emits no gene column, so
   ``row.get("gene", row.get("contig", ""))`` labelled every viral molecule ``V01555.2``.
   A one-gene profile has no composition, so the composition half of the deviance
   decomposition was measuring nothing. Gene assignment must be strand-aware, because
   RPMS1/A73/BARF0 (BARTs, ``+``) are exact antisense overlaps of BALF3/4/5 (``-``).

3. **Lost read support.** Singletons are UMI error at ~99% saturation; that is what
   eliminated one whole library's calls. The adapter must both apply the ``>=2`` floor and keep the per-UMI read
   counts in the pickle it writes.
"""
from __future__ import annotations

import importlib.util
import pickle
import sys
from pathlib import Path
from typing import List

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
# The package is normally `pip install -e .`; make the tests work from a bare checkout too.
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

ADAPTER_PATH = REPO_ROOT / "examples" / "slurm" / "rescue_to_rebveal.py"
RESCUE_GTF = REPO_ROOT / "src" / "rebveal" / "reference" / "rescue" / "ebv_rescue.gtf"
PERCELL_SH = REPO_ROOT / "examples" / "slurm" / "ebv_percell.sh"


def _load_adapter():
    """Import the adapter by path -- it lives outside the package on purpose."""
    if not ADAPTER_PATH.exists():  # pragma: no cover - defensive
        pytest.skip(f"adapter not present at {ADAPTER_PATH}")
    spec = importlib.util.spec_from_file_location("rescue_to_rebveal", ADAPTER_PATH)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["rescue_to_rebveal"] = mod
    spec.loader.exec_module(mod)
    return mod


adapter = _load_adapter()


HEADER = [
    "sample", "barcode", "umi", "contig", "pos", "strand",
    "n_reads", "n_uniq_reads", "n_distinct_pos",
]


def write_extract(directory: Path, sample: str, rows: List[dict]) -> Path:
    """Write a ``<sample>_molecules.tsv`` exactly as ``ebv_percell.sh`` does."""
    path = directory / f"{sample}_molecules.tsv"
    lines = ["\t".join(HEADER)]
    for row in rows:
        lines.append("\t".join(str(row.get(col, "")) for col in HEADER))
    path.write_text("\n".join(lines) + "\n")
    return path


def row(barcode="AAACCTGAGCGTTGCC", umi="AAAAGGGGCCCC", contig="V01555.2",
        pos=108500, strand="-", n_reads=3, sample="sampleC2", **kw) -> dict:
    """One molecule row. ``strand`` is the ALIGNMENT strand, as the extract emits it."""
    base = dict(sample=sample, barcode=barcode, umi=umi, contig=contig, pos=pos,
                strand=strand, n_reads=n_reads, n_uniq_reads=n_reads, n_distinct_pos=1)
    base.update(kw)
    return base


@pytest.fixture(scope="module")
def index():
    return adapter.load_gene_index(RESCUE_GTF)


# --------------------------------------------------------------------------- #
# 1. Float threshold keys
# --------------------------------------------------------------------------- #


def test_threshold_keys_are_floats_not_strings(tmp_path, index):
    write_extract(tmp_path, "sampleC2", [row()])
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    pkl = adapter.load_molecules(cfg, index)

    keys = list(pkl["sampleC2"].keys())
    assert keys, "sample resolved to an empty threshold map"
    assert all(isinstance(k, float) for k in keys), f"non-float threshold keys: {keys}"
    # The exact lookup _call_internal performs.
    assert pkl["sampleC2"].get(0.1), "pkl[sample].get(0.1) is falsy -- the caller sees a zero"
    assert "0.1" not in pkl["sampleC2"]


def test_threshold_options_match_the_caller(tmp_path, index):
    """The adapter's key set must equal the caller's THRESHOLD_OPTIONS."""
    from rebveal import _call_internal

    assert tuple(_call_internal.THRESHOLD_OPTIONS) == adapter.THRESHOLD_OPTIONS

    write_extract(tmp_path, "sampleC2", [row()])
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    pkl = adapter.load_molecules(cfg, index)
    for t in _call_internal.THRESHOLD_OPTIONS:
        assert pkl["sampleC2"].get(t), f"threshold {t!r} missing -- caller would report 0 barcodes"


def test_string_threshold_key_is_rejected_at_construction(tmp_path):
    with pytest.raises(TypeError, match="must be float"):
        adapter.AdapterConfig(
            molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl", threshold_key="0.1",
        )


def test_single_threshold_still_writes_a_float(tmp_path, index):
    write_extract(tmp_path, "sampleC2", [row()])
    cfg = adapter.AdapterConfig(
        molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl",
        threshold_key=0.3, replicate_thresholds=False,
    )
    pkl = adapter.load_molecules(cfg, index)
    assert list(pkl["sampleC2"]) == [0.3]


def test_written_pickle_round_trips_through_the_v2_loader(tmp_path):
    """End to end: CLI -> pickle -> rebveal's own loader sees the barcode."""
    from rebveal._pickle_compat import detect_format_version, load_pickle

    write_extract(tmp_path, "sampleC2", [row(umi="AAAAGGGGCCCC"), row(umi="TTTTGGGGCCCC")])
    out = tmp_path / "adapted.pkl"
    rc = adapter.main([
        "--molecule-dir", str(tmp_path), "--out", str(out), "--gtf", str(RESCUE_GTF),
    ])
    assert rc == 0
    assert detect_format_version(out) == 2

    loaded = load_pickle(out)
    assert loaded["sampleC2"][0.1]["AAACCTGAGCGTTGCC"] == {"EBNA1": 2}


# --------------------------------------------------------------------------- #
# 2. Strand-aware gene assignment (BART vs BALF)
# --------------------------------------------------------------------------- #


def test_plus_strand_transcript_at_160000_is_bart_not_balf(index):
    """The whole point. V01555.2:160,000 is covered by the BART locus (+) and BALF3 (-)."""
    assert index.assign("V01555.2", 160_000, "+") in {"BART", "BARF0", "A73"}
    assert index.assign("V01555.2", 160_000, "-") == "BALF3"


def test_bart_balf_antisense_overlap_is_real_in_the_shipped_gtf(index):
    """Guard the premise: if these stopped overlapping the test above would be vacuous."""
    plus = index.genes_at("V01555.2", 160_000, "+")
    minus = index.genes_at("V01555.2", 160_000, "-")
    assert plus and minus, "160,000 must be covered on both strands for this test to mean anything"
    assert not set(plus) & set(minus)
    # The BART locus (+) sits antisense inside BALF5 (-). BART's 83 bp exon at
    # 155,725-155,807 is smaller than RPMS1's 286 bp one, so it wins the position;
    # both are BART-locus latency genes, so calling is unaffected either way.
    assert index.assign("V01555.2", 155_800, "+") == "BART"
    assert index.assign("V01555.2", 155_800, "-") == "BALF5"


def test_strand_blind_lookup_is_ambiguous(index):
    """Without strand, 160,000 resolves to both -- which is why position-only was wrong."""
    both = index.genes_at("V01555.2", 160_000, None)
    assert "BALF3" in both and "BART" in both


def test_reverse_convention_flips_alignment_strand_to_transcript_strand():
    assert adapter.transcript_strand("-", "Reverse") == "+"
    assert adapter.transcript_strand("+", "Reverse") == "-"
    assert adapter.transcript_strand("-", "Forward") == "-"
    assert adapter.transcript_strand("+", "Forward") == "+"
    assert adapter.transcript_strand("+", "Unstranded") is None
    with pytest.raises(ValueError):
        adapter.transcript_strand("+", "Sideways")


def test_row_at_160000_uses_the_reverse_convention(tmp_path, index):
    """A BART molecule aligns to '-' under --soloStrand Reverse; it must call BART."""
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    bart = adapter.gene_for_row(row(contig="V01555.2", pos=160_000, strand="-"), index, cfg)
    balf = adapter.gene_for_row(row(contig="V01555.2", pos=160_000, strand="+"), index, cfg)
    assert bart in {"BART", "BARF0", "A73"}
    assert balf == "BALF3"

    fwd = adapter.AdapterConfig(
        molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl", strand_convention="Forward",
    )
    assert adapter.gene_for_row(row(pos=160_000, strand="+"), index, fwd) in {"BART", "BARF0", "A73"}


def test_gene_is_never_the_contig(tmp_path, index):
    """The old fallback collapsed every viral molecule into one pseudo-gene."""
    rows = [
        row(umi="AAAAGGGGCCCC", pos=108_500, strand="-"),   # EBNA1 (+ transcript)
        row(umi="TTTTGGGGCCCC", pos=160_000, strand="-"),   # BART
        row(umi="CCCCGGGGCCCC", pos=168_300, strand="+"),   # LMP1 (- transcript)
        row(umi="GGGGGGGGCCCC", pos=600, strand="-"),       # LMP2A (+ transcript)
    ]
    write_extract(tmp_path, "sampleC2", rows)
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    pkl = adapter.load_molecules(cfg, index)
    genes = {g for bc in pkl["sampleC2"][0.1].values() for g in bc}

    assert "V01555.2" not in genes
    assert genes == {"EBNA1", "BART", "LMP1", "LMP2A"}
    assert len(genes) > 1, "a one-gene profile makes the composition test meaningless"


def test_corrected_gtf_names_not_the_114kb_shifted_ones(index):
    """The corrupted GTF called these BGLF1/BGLF2/BNRF1. The shipped one must not."""
    assert index.assign("V01555.2", 600, "+") == "LMP2A"       # was BGLF1
    assert index.assign("V01555.2", 168_300, "-") == "LMP1"     # was BGLF2
    # 13,000 sits in the BWRF1 ORF block (12,541-13,692), which is INTRONIC for
    # EBNA-LP. The rescue GTF used to label those 12 blocks EBNA-LP_locus, making
    # the gene a 13,979 bp catch-all over the whole IR1 array; BWRF1 is its real
    # identity per GenBank (CAA24864.1) and is what both other builds call it.
    assert index.assign("V01555.2", 13_000, "+") == "BWRF1"     # was BNRF1
    # A real EBNA-LP exon: W2 of repeat 1, 14,701-14,832.
    assert index.assign("V01555.2", 14_750, "+") == "EBNA-LP_locus"
    # And the genes those names belong to are still where they should be.
    assert index.assign("V01555.2", 126_000, "-") == "BGLF2"
    assert index.assign("V01555.2", 127_000, "-") == "BGLF1"
    assert index.assign("V01555.2", 3_000, "+") == "BNRF1"


def test_rescue_only_contigs_resolve_to_their_genes(index):
    assert index.assign("V01555_TRJUNC", 5_881, "+") == "LMP2_TRfusion"
    assert index.assign("EBV_DEL", 5_500, "+") == "EBV_DEL_region"
    assert index.assign("EBV_DEL", 2_000, "-") == "LF3"


def test_intergenic_positions_are_dropped_not_guessed(tmp_path, index):
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    # V01555.2:8,500 sits between EBER2 (ends 7,128) and BCRF1 (starts 9,675).
    assert index.assign("V01555.2", 8_500, "+") is None
    assert adapter.gene_for_row(row(pos=8_500, strand="-"), index, cfg) is None


def test_eber_window_is_masked(tmp_path, index):
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    assert adapter.gene_for_row(row(pos=6_700, strand="-"), index, cfg) is None
    on = adapter.AdapterConfig(
        molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl", include_eber=True,
    )
    assert adapter.gene_for_row(row(pos=6_700, strand="-"), index, on) == "EBER1"


def test_all_plus_strand_extract_warns(tmp_path, index, caplog):
    """The `flg` bug produced an all-'+' column. Loud, not silent."""
    write_extract(tmp_path, "sampleC2", [
        row(umi="AAAAGGGGCCCC", pos=160_000, strand="+"),
        row(umi="TTTTGGGGCCCC", pos=155_800, strand="+"),
    ])
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    with caplog.at_level("WARNING"):
        adapter.load_molecules(cfg, index)
    assert any("flg" in r.message for r in caplog.records)


def test_percell_shell_reads_the_sam_flag_field():
    """Regression on the shell extract itself: `flg` was never assigned."""
    code = "\n".join(
        line for line in PERCELL_SH.read_text().splitlines()
        if not line.lstrip().startswith("#")
    )
    # Bit 0x10 of $2, tested arithmetically: `and()` is gawk-only, and under
    # mawk / BSD awk the script would not run at all.
    assert "strand[k]=((int($2/16)%2)" in code, "strand must come from the SAM FLAG ($2)"
    assert "and(" not in code, "and() is a gawk extension; test the bit arithmetically"
    assert "flg" not in code, "`flg` is never assigned; every molecule comes out '+'"


# --------------------------------------------------------------------------- #
# 3. Read support
# --------------------------------------------------------------------------- #


def test_read_support_is_preserved_per_umi(tmp_path, index):
    write_extract(tmp_path, "sampleC2", [
        row(umi="AAAAGGGGCCCC", n_reads=7),
        row(umi="TTTTGGGGCCCC", n_reads=2),
    ])
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    pkl = adapter.load_molecules(cfg, index)
    inner = pkl["sampleC2"][0.1]["AAACCTGAGCGTTGCC"]["EBNA1"]
    assert inner == {"AAAAGGGGCCCC": 7, "TTTTGGGGCCCC": 2}
    assert sum(inner.values()) == 9, "read support, not molecule count"
    assert len(inner) == 2


def test_singletons_are_dropped_by_the_two_read_floor(tmp_path, index):
    write_extract(tmp_path, "sampleC2", [
        row(umi="AAAAGGGGCCCC", n_reads=1),
        row(umi="TTTTGGGGCCCC", n_reads=1),
        row(umi="CCCCGGGGCCCC", n_reads=2),
    ])
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    assert cfg.min_reads == 2, "the >=2-read floor is the default, not an opt-in"
    pkl = adapter.load_molecules(cfg, index)
    assert list(pkl["sampleC2"][0.1]["AAACCTGAGCGTTGCC"]["EBNA1"]) == ["CCCCGGGGCCCC"]

    permissive = adapter.AdapterConfig(
        molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl", min_reads=1,
    )
    assert len(adapter.load_molecules(permissive, index)["sampleC2"][0.1]
               ["AAACCTGAGCGTTGCC"]["EBNA1"]) == 3


def test_same_umi_at_two_loci_sums_rather_than_overwrites(tmp_path, index):
    """Molecules are keyed per contig upstream, so a UMI can recur. Summing keeps support."""
    write_extract(tmp_path, "sampleC2", [
        row(umi="AAAAGGGGCCCC", contig="V01555.2", pos=108_500, strand="-", n_reads=3),
        row(umi="AAAAGGGGCCCC", contig="V01555.2", pos=108_900, strand="-", n_reads=4),
    ])
    cfg = adapter.AdapterConfig(molecule_dir=tmp_path, out_pickle=tmp_path / "o.pkl")
    pkl = adapter.load_molecules(cfg, index)
    assert pkl["sampleC2"][0.1]["AAACCTGAGCGTTGCC"]["EBNA1"] == {"AAAAGGGGCCCC": 7}


def test_pickle_compat_loader_discards_read_support(tmp_path):
    """DOCUMENTED DEFECT (src/, another team owns the fix).

    ``_pickle_compat.load_pickle`` collapses ``{umi: read_count}`` with ``len()``. A 1-read
    molecule and a 40-read molecule are indistinguishable downstream. The adapter therefore
    has to apply the >=2 floor itself; if this test ever starts failing because the loader
    learned to preserve support, move the floor into the caller and delete it here.
    """
    from rebveal._pickle_compat import load_pickle

    pkl = {"S1": {0.1: {"BC": {"EBNA1": {"UMI_A": 40, "UMI_B": 1}}}}}
    path = tmp_path / "v2.pkl"
    with path.open("wb") as fh:
        pickle.dump(pkl, fh, protocol=4)

    loaded = load_pickle(path)
    assert loaded["S1"][0.1]["BC"]["EBNA1"] == 2, (
        "loader now preserves read support -- the adapter's floor may be redundant"
    )
