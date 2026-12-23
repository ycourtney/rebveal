"""Enriched-mode logic on SYNTHETIC panels.

Coordinates and sequences here are made up. Tests against the real,
separately distributed panels live in a file of their own that is not part of
the public tree.
"""
import textwrap
import pytest
from rebveal import _enriched
from rebveal._enriched import Amplicon, PrimerPanel, load_panel, in_amplicon, passes_low_complexity

def test_amplicon_is_frozen():
    a = Amplicon("LMP1", "LMP1", "GATTACAGATTACAGATTACA", "+", 20150, 20450, "test")
    with pytest.raises(Exception):
        a.start = 1

def _write_panel_yaml(path, name="v2"):
    path.write_text(textwrap.dedent(f"""
        panel: {name}
        reference: V01555.2
        amplicons:
          - name: LMP1
            gene: LMP1
            primer_seq: GATTACAGATTACAGATTACA
            strand: "+"
            amplicon_start: 20000
            amplicon_end: 20450
            provenance: "test"
    """))

def test_load_panel_from_explicit_path(tmp_path):
    p = tmp_path / "custom.yaml"
    _write_panel_yaml(p)
    panel = load_panel(str(p))
    assert panel.name == "v2"
    assert len(panel.amplicons) == 1
    assert panel.amplicons[0].start == 20000

def test_load_panel_ebvio_aliases_v2(tmp_path, monkeypatch):
    # Point the builtin primer dir at a temp dir holding only v2.yaml, then
    # confirm the 'ebvio' alias resolves to it (a synthetic file; the real
    # v2 panel is distributed separately).
    monkeypatch.setattr(_enriched, "_PRIMER_DIR", tmp_path)
    _write_panel_yaml(tmp_path / "v2.yaml")
    ebvio = load_panel("ebvio")
    assert ebvio.name == "v2"

def test_load_panel_unknown_raises():
    with pytest.raises(FileNotFoundError):
        load_panel("does-not-exist")

_PANEL = PrimerPanel("t", "V01555.2", (
    Amplicon("LMP1", "LMP1", "X", "+", 20150, 20450, "t"),
))

def test_in_amplicon_overlap_true():
    # block 0-based half-open [20222,20272) overlaps amplicon 1-based [20150,20450]
    assert in_amplicon([(20222, 20272)], _PANEL) is True

def test_in_amplicon_no_overlap_false():
    assert in_amplicon([(50000, 50090)], _PANEL) is False

def test_in_amplicon_boundary_exclusive_upperend():
    # amplicon end 20450 (1-based incl) -> 0-based half-open end 20450.
    # a block starting exactly at 20450 must NOT overlap.
    assert in_amplicon([(20450, 20522)], _PANEL) is False
    # a block ending at 20150 (0-based half-open) touches 1-based start 20150
    # (0-based 169327); [20142,20150) covers 0-based 169327 -> overlap True
    assert in_amplicon([(20142, 20150)], _PANEL) is True
    # inclusive-upper-boundary pin: a block covering only the amplicon's last
    # inclusive base (1-based 20450 -> 0-based index 20449) must overlap.
    # Guards against an `a_end = amp.end - 1` off-by-one regression.
    assert in_amplicon([(20449, 20450)], _PANEL) is True


def test_low_complexity_rejects_polyc():
    # the EBNA2 polyproline polyC chimera signature
    assert passes_low_complexity("C" * 40) is False


def test_low_complexity_accepts_real_amplicon():
    # a diverse, made-up sequence
    assert passes_low_complexity("GATTACAGGCTTACGATCGATCCGTAAGCTTGACCATGCA") is True


def test_low_complexity_rejects_empty():
    assert passes_low_complexity("") is False
    assert passes_low_complexity(None) is False


def test_low_complexity_rejects_long_homopolymer_run_in_otherwise_diverse_read():
    # diverse overall but a 20bp poly-A run -> reject
    seq = "ACGTACGTAC" + "A" * 20 + "GTACGTACGT"
    assert passes_low_complexity(seq) is False






from rebveal._build_pickle import passes_quality_filters

_CIGAR_M, _CIGAR_N = 0, 3
_PANEL5 = PrimerPanel("t", "V01555.2", (
    Amplicon("LMP1", "LMP1", "X", "+", 20150, 20450, "t"),))

def test_panel_none_is_v13_behavior_short_read_rejected():
    # 40bp single M block, no panel -> must fail (max_M=50 gate), as in v1.3
    assert passes_quality_filters([(_CIGAR_M, 40)], 50, 2) is False

def test_panel_none_long_read_accepted():
    assert passes_quality_filters([(_CIGAR_M, 60)], 50, 2) is True

def test_enriched_rescues_short_read_at_amplicon_with_clean_seq():
    cig = [(_CIGAR_M, 40)]
    blocks = [(20222, 20262)]  # inside LMP1 amplicon
    seq = "GATTACAGGCTTACGATCGATCCGTAAGCTTGACCATGCA"  # diverse
    assert passes_quality_filters(cig, 50, 2, blocks=blocks, read_seq=seq, panel=_PANEL5) is True

def test_enriched_rejects_short_read_off_amplicon():
    cig = [(_CIGAR_M, 40)]
    blocks = [(50000, 50040)]  # not in any amplicon
    seq = "GATTACAGGCTTACGATCGATCCGTAAGCTTGACCATGCA"
    assert passes_quality_filters(cig, 50, 2, blocks=blocks, read_seq=seq, panel=_PANEL5) is False

def test_enriched_rejects_polyc_even_at_amplicon():
    cig = [(_CIGAR_M, 40)]
    blocks = [(20222, 20262)]  # in amplicon, but polyC -> chimera
    assert passes_quality_filters(cig, 50, 2, blocks=blocks, read_seq="C"*40, panel=_PANEL5) is False

def test_enriched_still_enforces_n_splice():
    cig = [(_CIGAR_M, 40), (_CIGAR_N, 100), (_CIGAR_M, 40), (_CIGAR_N, 100), (_CIGAR_M, 40)]  # 2 splices? -> 2 ok; add a 3rd
    cig += [(_CIGAR_N, 100), (_CIGAR_M, 40)]  # now 3 splices -> must fail regardless of panel
    blocks = [(20222, 20262)]
    assert passes_quality_filters(cig, 50, 2, blocks=blocks, read_seq="ACGT"*20, panel=_PANEL5) is False


import pysam
from rebveal._build_pickle import EBV_CONTIG, count_bam, load_gtf_intervals

def _write_bam(path, reads):
    """reads: list of (name, pos0, cigartuples, seq, CB, UB).

    Task 2.1 migration: the header contig was "V01555.2" (stale, from
    before the NC_007605 migration) -- count_bam's new contig guard
    (EBV_CONTIG = "NC_007605.1") correctly excluded every read from this
    fixture once added, since no read was actually on EBV_CONTIG. Contig
    updated here so these reads count again; positions/GTF below are
    already NC_007605-coordinate (see comments at each call site).
    """
    header = {"HD": {"VN": "1.6"},
              "SQ": [{"SN": EBV_CONTIG, "LN": 171823}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, pos0, cig, seq, cb, ub in reads:
            a = pysam.AlignedSegment()
            a.query_name = name; a.reference_id = 0; a.reference_start = pos0
            a.mapping_quality = 255; a.cigartuples = cig
            a.query_sequence = seq; a.flag = 0
            a.set_tag("CB", cb); a.set_tag("UB", ub)
            out.write(a)
    pysam.index(str(path))



from rebveal._build_pickle import check_amplicon_concentration

def test_auto_confirm_warns_on_low_amplicon_fraction():
    stats = {"n_pass_quality": 100, "n_in_amplicon": 20}  # 20% in-amplicon
    msg = check_amplicon_concentration(stats, threshold=0.5)
    assert msg is not None and "amplicon" in msg.lower()

def test_auto_confirm_silent_when_concentrated():
    stats = {"n_pass_quality": 100, "n_in_amplicon": 80}
    assert check_amplicon_concentration(stats, threshold=0.5) is None

def test_auto_confirm_silent_when_no_reads():
    assert check_amplicon_concentration({"n_pass_quality": 0, "n_in_amplicon": 0}) is None


# --------------------------------------------------------------------------- #
# CLI: `rebveal build-pickle` pass-through to _build_pickle.main
# --------------------------------------------------------------------------- #

from click.testing import CliRunner
from rebveal.cli import main as _cli_main


def test_build_pickle_help_lists_enriched_flags():
    runner = CliRunner()
    result = runner.invoke(_cli_main, ["build-pickle", "--help"])
    assert result.exit_code == 0
    assert "--enriched" in result.output
    assert "--panel" in result.output
    assert "--no-low-complexity-guard" in result.output


def test_build_pickle_argv_construction_plain(tmp_path, monkeypatch):
    """A plain --bam/--sample-id/--out invocation must forward exactly
    those flags, with no enriched-mode flags appended."""
    captured = {}

    def fake_main(argv):
        captured["argv"] = argv
        return 0

    monkeypatch.setattr("rebveal._build_pickle.main", fake_main)

    bam = tmp_path / "s.bam"
    bam.write_text("not a real bam, just needs to exist for click.Path(exists=True)")
    out = tmp_path / "out.pkl"

    runner = CliRunner()
    result = runner.invoke(
        _cli_main,
        ["build-pickle", "--bam", str(bam), "--sample-id", "S", "--out", str(out)],
    )
    assert result.exit_code == 0, result.output
    assert captured["argv"] == ["--bam", str(bam), "--sample-id", "S", "--out", str(out)]


def test_build_pickle_argv_construction_enriched(tmp_path, monkeypatch):
    """--enriched --panel v1 must be forwarded as separate flags, appended
    after the base --bam/--sample-id/--out triple."""
    captured = {}

    def fake_main(argv):
        captured["argv"] = argv
        return 0

    monkeypatch.setattr("rebveal._build_pickle.main", fake_main)

    bam = tmp_path / "s.bam"
    bam.write_text("placeholder")
    out = tmp_path / "out.pkl"

    runner = CliRunner()
    result = runner.invoke(
        _cli_main,
        [
            "build-pickle",
            "--bam", str(bam),
            "--sample-id", "S",
            "--enriched",
            "--panel", "v1",
            "--out", str(out),
        ],
    )
    assert result.exit_code == 0, result.output
    assert captured["argv"] == [
        "--bam", str(bam),
        "--sample-id", "S",
        "--out", str(out),
        "--enriched",
        "--panel", "v1",
    ]


# --- v1.4.1: amplicon-gene assignment (GTF-exon-mismatch fix) ---
from rebveal._enriched import amplicon_genes as _amplicon_genes

_PANEL_AG = PrimerPanel("t", "V01555.2", (
    Amplicon("LMP1", "LMP1", "X", "+", 20000, 20320, "t"),
    Amplicon("EBER1", "EBER1", "X", "+", 3000, 3317, "t"),
))

def test_amplicon_genes_returns_primer_gene():
    # a block inside the LMP1 amplicon window -> gene LMP1, regardless of GTF
    assert _amplicon_genes([(20222, 20262)], _PANEL_AG) == ["LMP1"]

def test_amplicon_genes_empty_off_amplicon():
    assert _amplicon_genes([(50000, 50040)], _PANEL_AG) == []

def test_amplicon_genes_dedups_multi_block():
    assert _amplicon_genes([(20122, 20162), (20222, 20262)], _PANEL_AG) == ["LMP1"]



# Coordinate-system guards




def test_all_builtin_panels_declare_the_counting_reference():
    """Every panel resolvable by NAME must be in the coordinate system reads
    are actually counted in, or its amplicon windows silently address the
    wrong loci."""
    from rebveal import _enriched
    from rebveal._build_pickle import EBV_CONTIG
    for path in sorted(_enriched._PRIMER_DIR.glob("*.yaml")):
        # allow_unverified: this asserts the COORDINATE SYSTEM of every
        # shipped panel, including ones that are refused for other reasons.
        panel = _enriched.load_panel(path.stem, allow_unverified=True)
        assert panel.reference == EBV_CONTIG, (
            f"{path.name} declares {panel.reference}, reads are counted on "
            f"{EBV_CONTIG}"
        )


def test_count_bam_rejects_panel_from_a_different_reference(tmp_path):
    """A V01555.2 panel against an NC_007605 alignment must RAISE, not
    silently produce wrong counts. The legacy V01555.2 panels are still on
    disk and loadable by explicit path, so this is reachable by accident."""
    import pysam
    import pytest
    from rebveal import _enriched
    from rebveal._build_pickle import EBV_CONTIG, count_bam

    legacy = _enriched._PACKAGE_DIR / "reference" / "primers" / "v1.yaml"
    panel = _enriched.load_panel(str(legacy))
    assert panel.reference != EBV_CONTIG  # precondition for this test

    bam_path = tmp_path / "ebv_only.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": EBV_CONTIG, "LN": 171823}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header):
        pass

    with pytest.raises(ValueError, match="coordinates"):
        count_bam(bam_path, {}, panel=panel)








