"""Safety net for the two ways rebveal used to produce a silent zero.

1. **Hardcoded EBV contig.** `_build_pickle.EBV_CONTIG` was the single string
   `"NC_007605.1"`, and every read on any other contig was dropped. Hand it
   `star_RESCUE` BAMs (`V01555.2`, `EBV_DEL`, `V01555_TRJUNC`) and EVERY read
   died, a valid empty pickle was written, and the process exited 0 -- a
   cohort-wide zero on a tool whose selling point is that a calibrated zero is
   publishable. The shipped `examples/bam_demo` (V01555.2) was broken by it.

2. **Host reads credited to EBV genes.** A combined hg38+EBV index is
   mandatory (an EBV-only index force-maps host reads onto the 172 kb viral
   genome and is what invalidated a whole cohort). On a combined BAM, gene
   assignment by coordinate overlap alone turns a chr1 read at position 6,700
   into EBER1. The allowlist must be applied BEFORE gene assignment.
"""
from __future__ import annotations

import pickle
from pathlib import Path

import pysam
import pytest

from rebveal._build_pickle import (
    DEFAULT_EBV_CONTIGS,
    EBV_CONTIG,
    NoEbvReadsError,
    build_cohort_pickle,
    count_bam,
    load_gtf_intervals,
    resolve_ebv_contigs,
)

# The three contigs the corrected substrate (`star_RESCUE`) actually uses.
RESCUE_CONTIGS = ("V01555.2", "EBV_DEL", "V01555_TRJUNC")

_SEQ = ("ACGT" * 25)[:91]
_CIG = [(0, 91)]  # 91M -- passes min_M=50, no splice


def _write_bam(path: Path, contigs, reads) -> None:
    """`contigs`: [(name, length)]. `reads`: [(name, contig, pos0, cb, ub)]."""
    header = {"HD": {"VN": "1.6"},
              "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]}
    tid = {n: i for i, (n, _) in enumerate(contigs)}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, contig, pos0, cb, ub in reads:
            a = pysam.AlignedSegment()
            a.query_name = name
            a.reference_id = tid[contig]
            a.reference_start = pos0
            a.mapping_quality = 255
            a.cigartuples = _CIG
            a.query_sequence = _SEQ
            a.flag = 0
            a.set_tag("CB", cb)
            a.set_tag("UB", ub)
            out.write(a)
    pysam.index(str(path))


def _write_gtf(path: Path, entries) -> Path:
    """`entries`: [(contig, start_1based, end_1based, gene)]."""
    path.write_text("".join(
        f'{c}\ttest\texon\t{s}\t{e}\t.\t+\t.\tgene_id "{g}"; gene_name "{g}";\n'
        for c, s, e, g in entries
    ))
    return path


def _umis_by_gene(per_thr, t=0.1):
    return {gene: set(umis)
            for bc_map in per_thr[t].values()
            for gene, umis in bc_map.items()}


# --------------------------------------------------------------------------- #
# 1. The allowlist is a LIST, and it covers the corrected substrate
# --------------------------------------------------------------------------- #


def test_default_allowlist_covers_nc007605_and_all_three_rescue_contigs():
    assert EBV_CONTIG == "NC_007605.1"
    for contig in ("NC_007605.1",) + RESCUE_CONTIGS:
        assert contig in DEFAULT_EBV_CONTIGS, (
            f"{contig} missing from the default allowlist -- BAMs on it would "
            "be silently emptied"
        )


@pytest.mark.parametrize("contig", RESCUE_CONTIGS)
def test_star_rescue_contig_reads_are_counted_not_silently_dropped(tmp_path, contig):
    """The regression that mattered most: before the fix these three contigs
    produced a valid, empty, exit-0 pickle."""
    gtf = _write_gtf(tmp_path / "r.gtf", [(contig, 1001, 1100, "EBNA1")])
    bam = tmp_path / "rescue.bam"
    _write_bam(bam, [(contig, 200_000)],
               [("r", contig, 1010, "AAACCCAAAGAAACCC", "UMI000000001")])

    per_thr, stats = count_bam(bam, load_gtf_intervals(gtf))

    assert stats["n_primary"] == 1
    assert stats["n_gene_assigned"] == 1
    assert _umis_by_gene(per_thr) == {"EBNA1": {"UMI000000001"}}
    assert stats["primary_by_contig"] == {contig: 1}


def test_multiple_ebv_contigs_in_one_bam_all_count(tmp_path):
    contigs = [(c, 200_000) for c in RESCUE_CONTIGS]
    gtf = _write_gtf(tmp_path / "r.gtf",
                     [(c, 1001, 1100, f"GENE_{i}") for i, c in enumerate(RESCUE_CONTIGS)])
    bam = tmp_path / "multi.bam"
    _write_bam(bam, contigs,
               [(f"r{i}", c, 1010, "AAACCCAAAGAAACCC", f"UMI00000000{i}")
                for i, c in enumerate(RESCUE_CONTIGS)])

    per_thr, stats = count_bam(bam, load_gtf_intervals(gtf))

    assert stats["n_primary"] == 3
    assert set(_umis_by_gene(per_thr)) == {"GENE_0", "GENE_1", "GENE_2"}


# --------------------------------------------------------------------------- #
# 2. Host decoy: a host read inside an EBV gene's window is NOT counted
# --------------------------------------------------------------------------- #


def test_host_read_inside_ebv_gene_window_is_not_counted(tmp_path):
    """chr14 deliberately: it carries IGH, the EBNA2-mismapping source. The
    host read sits at the SAME numeric coordinate as the real EBV read, inside
    the annotated gene window -- coordinate overlap alone would credit it."""
    gtf = _write_gtf(tmp_path / "r.gtf", [("V01555.2", 1001, 1100, "EBNA2")])
    bam = tmp_path / "combined.bam"
    _write_bam(
        bam,
        [("chr14", 107_043_718), ("V01555.2", 172_281)],
        [("host", "chr14", 1010, "AAACCCAAAGAAACCC", "HOSTUMI00001"),
         ("ebv", "V01555.2", 1010, "AAACCCAAAGAAACCC", "EBVUMI000001")],
    )

    per_thr, stats = count_bam(bam, load_gtf_intervals(gtf))

    by_gene = _umis_by_gene(per_thr)
    assert by_gene == {"EBNA2": {"EBVUMI000001"}}, (
        "a host-contig read was credited to an EBV gene by coordinate overlap"
    )
    assert stats["n_primary"] == 1
    assert stats["n_dropped_wrong_contig"] == 1


def test_host_only_bam_assigns_nothing_even_deep_inside_a_gene(tmp_path):
    gtf = _write_gtf(tmp_path / "r.gtf", [("V01555.2", 6_600, 7_200, "EBER1")])
    bam = tmp_path / "host.bam"
    _write_bam(bam, [("chr1", 248_956_422), ("V01555.2", 172_281)],
               [("host", "chr1", 6_700, "AAACCCAAAGAAACCC", "HOSTUMI00001")])

    per_thr, stats = count_bam(bam, load_gtf_intervals(gtf))

    assert _umis_by_gene(per_thr) == {}
    assert stats["n_gene_assigned"] == 0


def test_gene_assignment_uses_the_reads_own_contig_not_a_constant(tmp_path):
    """Two EBV contigs annotated at the SAME coordinates with DIFFERENT genes
    (V01555.2 and NC_007605.1 differ by a ~12 kb deletion, so identical
    coordinates mean different loci). Each read must get its own contig's
    gene."""
    gtf = _write_gtf(tmp_path / "r.gtf",
                     [("NC_007605.1", 1001, 1100, "GENE_NC"),
                      ("V01555.2", 1001, 1100, "GENE_V0")])
    bam = tmp_path / "two.bam"
    _write_bam(bam, [("NC_007605.1", 171_823), ("V01555.2", 172_281)],
               [("a", "NC_007605.1", 1010, "AAACCCAAAGAAACCC", "UMINC000001"),
                ("b", "V01555.2", 1010, "AAACCCAAAGAAACCC", "UMIV0000001")])

    per_thr, _ = count_bam(bam, load_gtf_intervals(gtf))

    assert _umis_by_gene(per_thr) == {"GENE_NC": {"UMINC000001"},
                                      "GENE_V0": {"UMIV0000001"}}


# --------------------------------------------------------------------------- #
# 3. Zero reads RAISES; it never writes an empty pickle
# --------------------------------------------------------------------------- #


def test_zero_surviving_reads_raises_and_writes_no_pickle(tmp_path):
    gtf = _write_gtf(tmp_path / "r.gtf", [("V01555.2", 1001, 1100, "EBNA1")])
    bam = tmp_path / "wrong_ref.bam"
    _write_bam(bam, [("SOME_OTHER_EBV", 172_281)],
               [("r", "SOME_OTHER_EBV", 1010, "AAACCCAAAGAAACCC", "UMI000000001")])
    out = tmp_path / "cohort.pkl"

    with pytest.raises(NoEbvReadsError) as exc:
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(gtf), out)

    message = str(exc.value)
    # The message must print the BAM's ACTUAL references against the expected
    # set -- that's what turns "0 EBV+ cells" into an actionable error.
    assert "SOME_OTHER_EBV" in message
    assert "V01555.2" in message and "NC_007605.1" in message
    assert "S1" in message
    assert not out.exists(), "an empty pickle was written despite the failure"


def test_zero_reads_message_names_the_config_lever(tmp_path):
    gtf = _write_gtf(tmp_path / "r.gtf", [("V01555.2", 1001, 1100, "EBNA1")])
    bam = tmp_path / "b.bam"
    _write_bam(bam, [("chrUNKNOWN", 1000)],
               [("r", "chrUNKNOWN", 100, "AAACCCAAAGAAACCC", "UMI000000001")])

    with pytest.raises(NoEbvReadsError, match="ebv_contig"):
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(gtf), tmp_path / "o.pkl")


def test_allow_empty_escape_hatch_writes_the_pickle(tmp_path):
    gtf = _write_gtf(tmp_path / "r.gtf", [("V01555.2", 1001, 1100, "EBNA1")])
    bam = tmp_path / "b.bam"
    _write_bam(bam, [("chrHOST", 1000)],
               [("r", "chrHOST", 100, "AAACCCAAAGAAACCC", "UMI000000001")])
    out = tmp_path / "o.pkl"

    build_cohort_pickle([("S1", bam)], load_gtf_intervals(gtf), out, allow_empty=True)

    with out.open("rb") as f:
        assert set(pickle.load(f)) == {"S1"}


def test_gtf_describing_a_different_reference_build_raises(tmp_path):
    """Reads DO land on an EBV contig, but the GTF annotates a different build,
    so every read dies at gene assignment. Detected structurally (disjoint
    contig sets), never inferred from a count, so a genuinely EBV-negative
    sample is never mistaken for a broken one."""
    gtf = _write_gtf(tmp_path / "r.gtf", [("NC_007605.1", 1001, 1100, "EBNA1")])
    bam = tmp_path / "b.bam"
    _write_bam(bam, [("V01555.2", 172_281)],
               [("r", "V01555.2", 1010, "AAACCCAAAGAAACCC", "UMI000000001")])

    with pytest.raises(NoEbvReadsError, match="GTF"):
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(gtf), tmp_path / "o.pkl")


# --------------------------------------------------------------------------- #
# 4. The allowlist is configurable
# --------------------------------------------------------------------------- #


def test_resolve_ebv_contigs_precedence_cli_over_config_over_default():
    assert resolve_ebv_contigs(None, None) == DEFAULT_EBV_CONTIGS
    assert resolve_ebv_contigs(None, {}) == DEFAULT_EBV_CONTIGS
    assert resolve_ebv_contigs(
        None, {"pipeline": {"ebv_contigs": ["V01555.2"]}}) == ("V01555.2",)
    assert resolve_ebv_contigs(
        ["EBV_DEL"], {"pipeline": {"ebv_contigs": ["V01555.2"]}}) == ("EBV_DEL",)
    assert resolve_ebv_contigs(["a", "b", "a"], None) == ("a", "b")
    with pytest.raises(ValueError):
        resolve_ebv_contigs(["  "], None)


def test_narrowing_the_allowlist_excludes_the_other_contigs(tmp_path):
    gtf = _write_gtf(tmp_path / "r.gtf",
                     [("V01555.2", 1001, 1100, "A"), ("EBV_DEL", 1001, 1100, "B")])
    bam = tmp_path / "b.bam"
    _write_bam(bam, [("V01555.2", 172_281), ("EBV_DEL", 11_831)],
               [("a", "V01555.2", 1010, "AAACCCAAAGAAACCC", "UMIA00000001"),
                ("b", "EBV_DEL", 1010, "AAACCCAAAGAAACCC", "UMIB00000001")])

    per_thr, stats = count_bam(bam, load_gtf_intervals(gtf), ebv_contigs=["V01555.2"])

    assert set(_umis_by_gene(per_thr)) == {"A"}
    assert stats["n_dropped_wrong_contig"] == 1


def test_run_pipeline_forwards_pipeline_ebv_contigs_to_the_builder(tmp_path, monkeypatch):
    """`pipeline.ebv_contigs` must reach `build_cohort_pickle` on the
    `rebveal run` path -- otherwise it's dead config on the only path a
    colleague actually uses."""
    import rebveal._run as R

    seen = {}
    monkeypatch.setattr(
        "rebveal._build_pickle.build_cohort_pickle",
        lambda samples, intervals, out_path, **kw: seen.update(kw) or {},
    )
    for stage in ("_extract", "_align", "_splice_scan", "_annotate", "_call"):
        monkeypatch.setattr(R, stage, lambda *a, **k: None)

    cfg = {"output_dir": str(tmp_path / "out"), "enriched": False,
           "star_index": "x",
           "samples": [{"name": "S1", "cellranger_dir": str(tmp_path / "S1")}],
           "pipeline": {"fdr_t3": 0.01, "ebv_contigs": ["V01555.2", "EBV_DEL"]}}
    R.run_pipeline(cfg, force=False)

    assert seen["ebv_contigs"] == ["V01555.2", "EBV_DEL"]


def test_build_forwards_no_contig_override_when_ebv_contigs_is_unset(tmp_path, monkeypatch):
    """The packaged contig default stays the single source of truth.

    `_build` may forward OTHER keys -- notably `reference_fasta`, which enables
    splice-motif strand assignment and is resolved from the packaged reference
    when the caller does not name one. What it must never do is invent a contig
    allowlist, because that is the setting whose silent drift produced a
    cohort-wide zero.
    """
    import rebveal._run as R

    seen = {}
    monkeypatch.setattr(
        "rebveal._build_pickle.build_cohort_pickle",
        lambda samples, intervals, out_path, **kw: seen.update({"kw": kw}) or {},
    )
    R._build([("S1", str(tmp_path / "s.bam"))], str(tmp_path / "o.pkl"), False)
    assert "ebv_contigs" not in seen["kw"], (
        f"_build invented a contig allowlist: {seen['kw'].get('ebv_contigs')}"
    )


def test_build_pickle_cli_accepts_repeated_ebv_contig(tmp_path):
    """End-to-end through `python -m rebveal._build_pickle`: a substrate the
    default allowlist does not cover is usable via --ebv-contig."""
    from rebveal._build_pickle import main

    contig = "MY_CUSTOM_EBV"
    gtf = _write_gtf(tmp_path / "r.gtf", [(contig, 1001, 1100, "EBNA1")])
    bam = tmp_path / "b.bam"
    _write_bam(bam, [(contig, 200_000)],
               [("r", contig, 1010, "AAACCCAAAGAAACCC", "UMI000000001")])
    out = tmp_path / "o.pkl"

    # Without the flag the substrate is unrecognised -> exit 3, no pickle.
    assert main(["--bam", str(bam), "--sample-id", "S1", "--out", str(out),
                 "--gtf", str(gtf)]) == 3
    assert not out.exists()

    assert main(["--bam", str(bam), "--sample-id", "S1", "--out", str(out),
                 "--gtf", str(gtf), "--ebv-contig", contig]) == 0
    with out.open("rb") as f:
        data = pickle.load(f)
    assert data["S1"][0.1], "reads were counted but the pickle is empty"
