"""Read support counts sequenced fragments, one per read pair.

`rebveal extract` can write two FASTQ records for one read pair: the R2 read
and the cDNA recovered from a long R1. Both can align, with one query name,
one cell barcode and one UMI. The floor `min_reads_per_umi` exists to reject
molecules seen in a single sequenced fragment, so those two alignments must
count as 1.
"""
from __future__ import annotations

import csv
import json
import pickle
import subprocess
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple

import pysam
import pytest

from rebveal._build_pickle import (MATCH_FRAC_THRESHOLDS, build_cohort_pickle,
                                   count_bam, load_gtf_intervals, sidecar_path)
from rebveal._eber_candidates import collect_eber_molecules
from rebveal._pickle_compat import load_pickle
from rebveal._read_support import (FragmentTally, fragment_name,
                                   read_support_unit)
from tests import test_eber_candidate_acceptance as acc

CONTIG = "NC_007605.1"
READ_LEN = 91
#: flag bits
REVERSE, SECONDARY, SUPPLEMENTARY = 0x10, 0x100, 0x800

#: (query name, gene, barcode, UMI, flag, cigartuples or None for a full match)
Read = Tuple[str, str, str, str, int, object]


def _gene_start(genes: Sequence[str], gene: str) -> int:
    """0-based start of a gene's single 1 kb exon in the synthetic GTF."""
    return 10_000 + 5_000 * list(genes).index(gene)


def _write_gtf(path: Path, genes: Sequence[str]) -> Path:
    path.write_text("".join(
        f'{CONTIG}\ttest\texon\t{_gene_start(genes, g) + 1}\t'
        f'{_gene_start(genes, g) + 1000}\t.\t+\t.\t'
        f'gene_id "{g}"; gene_name "{g}";\n' for g in genes))
    return path


def _write_bam(path: Path, genes: Sequence[str], reads: Iterable[Read]) -> Path:
    header = {"HD": {"VN": "1.6", "SO": "unsorted"},
              "SQ": [{"SN": CONTIG, "LN": 200_000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, gene, barcode, umi, flag, cigar in reads:
            a = pysam.AlignedSegment()
            a.query_name = name
            a.reference_id = 0
            a.reference_start = _gene_start(genes, gene) + 100
            a.mapping_quality = 255
            a.cigartuples = cigar or [(0, READ_LEN)]
            a.query_sequence = "ACGT" * 22 + "ACG"
            a.flag = flag
            a.set_tag("CB", barcode + "-1")
            a.set_tag("UB", umi)
            out.write(a)
    return path


def _count(tmp_path: Path, reads: List[Read],
           genes: Sequence[str] = ("EBER1",)) -> Dict:
    gtf = _write_gtf(tmp_path / "mini.gtf", genes)
    bam = _write_bam(tmp_path / "mini.bam", genes, reads)
    counts, _stats = count_bam(bam, load_gtf_intervals(gtf), mask_bed=None,
                               strand_mode="unstranded")
    return counts


def _pair(name: str, gene: str, barcode: str, umi: str) -> List[Read]:
    """The R1-recovered piece and the R2 read of one read pair."""
    return [(name, gene, barcode, umi, 0, None),
            (name, gene, barcode, umi, REVERSE, None)]


# --------------------------------------------------------------------------
# counting
# --------------------------------------------------------------------------
def test_two_alignments_with_one_query_name_count_once(tmp_path: Path) -> None:
    counts = _count(tmp_path, _pair("frag1", "EBER1", "CELLA", "ACGTACGTAC"))
    for threshold in MATCH_FRAC_THRESHOLDS:
        assert counts[threshold]["CELLA"]["EBER1"] == {"ACGTACGTAC": 1}


def test_one_read_pair_fails_a_floor_of_two(tmp_path: Path) -> None:
    gtf = _write_gtf(tmp_path / "mini.gtf", ("EBER1",))
    bam = _write_bam(tmp_path / "mini.bam", ("EBER1",),
                     _pair("frag1", "EBER1", "CELLA", "ACGTACGTAC"))
    out = tmp_path / "counts.pkl"
    build_cohort_pickle([("S1", bam)], load_gtf_intervals(gtf), out,
                        mask_bed=None, strand_mode="unstranded")
    at_one = load_pickle(out, min_reads=1)["S1"][0.1]
    at_two = load_pickle(out, min_reads=2)["S1"][0.1]
    assert at_one["CELLA"]["EBER1"] == 1
    assert at_two.get("CELLA", {}).get("EBER1", 0) == 0


def test_two_query_names_count_twice(tmp_path: Path) -> None:
    reads: List[Read] = [("frag1", "EBER1", "CELLA", "ACGTACGTAC", 0, None),
                         ("frag2", "EBER1", "CELLA", "ACGTACGTAC", 0, None)]
    counts = _count(tmp_path, reads)
    assert counts[0.1]["CELLA"]["EBER1"] == {"ACGTACGTAC": 2}


def test_two_read_pairs_count_twice_however_many_alignments(tmp_path: Path) -> None:
    reads = (_pair("frag1", "EBER1", "CELLA", "ACGTACGTAC")
             + _pair("frag2", "EBER1", "CELLA", "ACGTACGTAC"))
    counts = _count(tmp_path, reads)
    assert counts[0.5]["CELLA"]["EBER1"] == {"ACGTACGTAC": 2}


def test_secondary_and_supplementary_alignments_are_ignored(tmp_path: Path) -> None:
    reads: List[Read] = [
        ("frag1", "EBER1", "CELLA", "ACGTACGTAC", 0, None),
        ("frag2", "EBER1", "CELLA", "ACGTACGTAC", SECONDARY, None),
        ("frag3", "EBER1", "CELLA", "ACGTACGTAC", SUPPLEMENTARY, None),
        ("frag1", "EBER1", "CELLA", "ACGTACGTAC", SECONDARY | REVERSE, None),
    ]
    counts = _count(tmp_path, reads)
    assert counts[0.1]["CELLA"]["EBER1"] == {"ACGTACGTAC": 1}


def test_extract_record_suffixes_name_one_fragment(tmp_path: Path) -> None:
    """An aligner that keeps the `/r2` and `/r1cdna` suffixes changes nothing."""
    assert fragment_name("frag1/r2") == fragment_name("frag1/r1cdna") == "frag1"
    assert fragment_name("frag1") == "frag1"
    reads: List[Read] = [("frag1/r1cdna", "EBER1", "CELLA", "ACGTACGTAC", 0, None),
                         ("frag1/r2", "EBER1", "CELLA", "ACGTACGTAC", REVERSE, None)]
    counts = _count(tmp_path, reads)
    assert counts[0.1]["CELLA"]["EBER1"] == {"ACGTACGTAC": 1}


def test_one_query_name_under_two_umis_or_cells_stays_separate(tmp_path: Path) -> None:
    reads: List[Read] = [("frag1", "EBER1", "CELLA", "ACGTACGTAC", 0, None),
                         ("frag1", "EBER1", "CELLA", "TTGCATGCAA", 0, None),
                         ("frag1", "EBER1", "CELLB", "ACGTACGTAC", 0, None)]
    counts = _count(tmp_path, reads)
    assert counts[0.1]["CELLA"]["EBER1"] == {"ACGTACGTAC": 1, "TTGCATGCAA": 1}
    assert counts[0.1]["CELLB"]["EBER1"] == {"ACGTACGTAC": 1}


def test_a_fragment_counts_at_the_best_threshold_of_its_alignments(
        tmp_path: Path) -> None:
    """One alignment matches 60 of 91 bases, its mate matches all 91."""
    clipped = [(0, 60), (4, 31)]
    reads: List[Read] = [("frag1", "EBER1", "CELLA", "ACGTACGTAC", 0, clipped),
                         ("frag1", "EBER1", "CELLA", "ACGTACGTAC", REVERSE, None)]
    counts = _count(tmp_path, reads)
    for threshold in MATCH_FRAC_THRESHOLDS:
        assert counts[threshold]["CELLA"]["EBER1"] == {"ACGTACGTAC": 1}


def test_a_library_without_r1_recovery_counts_as_before(tmp_path: Path) -> None:
    """Every alignment has its own query name: support equals alignments."""
    reads: List[Read] = [(f"frag{i}", "EBER1", "CELLA", "ACGTACGTAC", 0, None)
                         for i in range(4)]
    reads += [(f"other{i}", "EBER1", "CELLB", "TTGCATGCAA", 0, [(0, 60), (4, 31)])
              for i in range(3)]
    counts = _count(tmp_path, reads)
    assert counts[0.1]["CELLA"]["EBER1"] == {"ACGTACGTAC": 4}
    assert counts[0.5]["CELLB"]["EBER1"] == {"TTGCATGCAA": 3}
    # 60/91 is below no bin above 0.5, and the bins stop at 0.5.
    assert set(counts) == set(MATCH_FRAC_THRESHOLDS)


def test_fragment_tally_is_empty_without_alignments() -> None:
    tally = FragmentTally(MATCH_FRAC_THRESHOLDS)
    assert tally.counts() == {t: {} for t in MATCH_FRAC_THRESHOLDS}


def test_fragment_tally_refuses_unsorted_thresholds() -> None:
    with pytest.raises(ValueError):
        FragmentTally([0.5, 0.1])


# --------------------------------------------------------------------------
# the pickle says which unit it was built in
# --------------------------------------------------------------------------
def _build_one(tmp_path: Path) -> Path:
    gtf = _write_gtf(tmp_path / "mini.gtf", ("EBER1",))
    bam = _write_bam(tmp_path / "mini.bam", ("EBER1",),
                     _pair("frag1", "EBER1", "CELLA", "ACGTACGTAC"))
    out = tmp_path / "rebveal_cell_genes.pkl"
    build_cohort_pickle([("S1", bam)], load_gtf_intervals(gtf), out,
                        mask_bed=None, strand_mode="unstranded")
    return out


def _drop_unit(pkl: Path) -> None:
    """Make the sidecar look like one written before 1.18.0."""
    sidecar = sidecar_path(pkl)
    data = json.loads(sidecar.read_text())
    data.pop("read_support_unit")
    sidecar.write_text(json.dumps(data))


def test_a_new_pickle_records_fragment_read_support(tmp_path: Path) -> None:
    pkl = _build_one(tmp_path)
    assert json.loads(sidecar_path(pkl).read_text())["read_support_unit"] == "fragment"
    assert read_support_unit(pkl) == "fragment"


def test_an_older_sidecar_reads_as_alignment_counted(tmp_path: Path) -> None:
    pkl = _build_one(tmp_path)
    _drop_unit(pkl)
    assert read_support_unit(pkl) == "alignment"
    sidecar_path(pkl).unlink()
    assert read_support_unit(pkl) is None


def test_run_rebuilds_a_pickle_that_counted_alignments(tmp_path: Path) -> None:
    from rebveal._run import _pkl_reusable

    pkl = _build_one(tmp_path)
    assert _pkl_reusable(str(pkl), ["S1"])
    _drop_unit(pkl)
    assert not _pkl_reusable(str(pkl), ["S1"])
    sidecar_path(pkl).unlink()
    assert not _pkl_reusable(str(pkl), ["S1"])


def test_run_reuses_a_matrix_built_pickle_without_the_field(tmp_path: Path) -> None:
    from rebveal._run import _pkl_reusable

    pkl = tmp_path / "rebveal_cell_genes.pkl"
    with open(pkl, "wb") as fh:
        pickle.dump({"S1": {0.1: {"CELLA": {"EBER1": {"u0": 1, "u1": 1}}}}}, fh)
    assert _pkl_reusable(str(pkl), ["S1"])


def _call(cfg: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "rebveal.cli", "call", "--config", str(cfg),
         "--threshold", str(acc.THRESHOLD)],
        capture_output=True, text=True, check=False)


def test_call_stops_on_a_pickle_that_counted_alignments(tmp_path: Path) -> None:
    """A sidecar without the field came from a build before 1.18.0."""
    cfg = acc._write_inputs(tmp_path, acc.Scenario())
    sidecar_path(tmp_path / "rebveal_cell_genes.pkl").write_text(
        json.dumps({"contigs": [CONTIG], "libraries": {}}))
    proc = _call(cfg)
    assert proc.returncode != 0
    message = proc.stdout + proc.stderr
    assert "before 1.18.0" in message and "Rebuild" in message
    assert "Traceback" not in message


def test_call_stops_on_a_pickle_with_no_sidecar(tmp_path: Path) -> None:
    """No sidecar means nobody recorded the unit. That is no easier a path."""
    cfg = acc._write_inputs(tmp_path, acc.Scenario())
    sidecar_path(tmp_path / "rebveal_cell_genes.pkl").unlink()
    proc = _call(cfg)
    assert proc.returncode != 0
    message = proc.stdout + proc.stderr
    assert "no .reference.json sidecar" in message and "Rebuild" in message
    assert "Traceback" not in message


def test_call_accepts_a_matrix_pickle_with_an_older_sidecar(tmp_path: Path) -> None:
    """A matrix-built pickle holds no read support, so nothing is stale."""
    cfg = acc._write_inputs(tmp_path, acc.Scenario(matrix_pickle=True))
    sidecar_path(tmp_path / "rebveal_cell_genes.pkl").write_text(
        json.dumps({"contigs": [CONTIG], "libraries": {}}))
    proc = _call(cfg)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]


# --------------------------------------------------------------------------
# end to end: BAM -> count pickle -> `rebveal call`
# --------------------------------------------------------------------------
PAIR_EBER = "PAIREBER"      # only EBER molecule is one read pair
TWO_FRAG_EBER = "TWOFRAG"   # only EBER molecule is two read pairs
PAIR_POS = "PAIRPOS"        # a strong positive's molecules, one read pair each
SCENARIO = acc.Scenario(eber_candidates=True)


def _reads_for(inner: Dict[str, Dict[str, Dict[str, int]]]) -> List[Read]:
    """Every molecule of the acceptance fixture as distinct fragments."""
    reads: List[Read] = []
    for barcode, genes in inner.items():
        for gene, umis in genes.items():
            for umi, n in umis.items():
                reads += [(f"{barcode}.{gene}.{umi}.{i}", gene, barcode, umi, 0, None)
                          for i in range(n)]
    return reads


def _append_b_cells(out_dir: Path, barcodes: Sequence[str]) -> None:
    for name, row in (("rebveal_ncount.csv", 5000), ("rebveal_metadata.csv", "TRUE")):
        with open(out_dir / name, "a", newline="") as fh:
            w = csv.writer(fh)
            for bc in barcodes:
                w.writerow([f"{acc.SAMPLE}_{bc}", row])


@pytest.fixture(scope="module")
def called(tmp_path_factory: pytest.TempPathFactory) -> Dict[str, object]:
    """Run the caller on a pickle counted from a synthetic BAM."""
    out_dir = tmp_path_factory.mktemp("fragments_e2e")
    cfg = acc._write_inputs(out_dir, SCENARIO)
    inner, _b, _nonb, _empties = acc._cells(SCENARIO)
    genes = sorted({g for cell in inner.values() for g in cell})

    reads = _reads_for(inner)
    reads += _pair("pair.eber", "EBER1", PAIR_EBER, "GATCCATGCA")
    reads += (_pair("two.eber.a", "EBER1", TWO_FRAG_EBER, "CATGGTACCA")
              + _pair("two.eber.b", "EBER1", TWO_FRAG_EBER, "CATGGTACCA"))
    for gene, umis in inner[acc.POSITIVES[0]].items():
        for umi in umis:
            reads += _pair(f"pairpos.{gene}.{umi}", gene, PAIR_POS, umi)

    gtf = _write_gtf(out_dir / "mini.gtf", genes)
    bam = _write_bam(out_dir / "mini.bam", genes, reads)
    pkl = out_dir / "rebveal_cell_genes.pkl"
    built = build_cohort_pickle([(acc.SAMPLE, bam)], load_gtf_intervals(gtf),
                                pkl, mask_bed=None, strand_mode="unstranded")
    with open(pkl, "wb") as fh:    # the caller reads one threshold here
        pickle.dump({acc.SAMPLE: {acc.THRESHOLD: built[acc.SAMPLE][acc.THRESHOLD]}},
                    fh, protocol=4)
    _append_b_cells(out_dir, [PAIR_EBER, TWO_FRAG_EBER, PAIR_POS])

    proc = _call(cfg)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-3000:]
    assert "no reference sidecar" not in proc.stdout
    text = (out_dir / "ebv_positive_cells.csv").read_text().splitlines()
    rows = list(csv.DictReader(line for line in text if not line.startswith("#")))
    return {"calls": {r["barcode"]: r["call"] for r in rows},
            "why": {r["barcode"]: r["why"] for r in rows},
            "header": [line for line in text if line.startswith("#")],
            "built": built[acc.SAMPLE][acc.THRESHOLD]}


def test_e2e_fixture_calls_the_strong_positives_high(called: Dict) -> None:
    for pos in acc.POSITIVES:
        assert called["calls"][pos] == "high"


def test_e2e_one_read_pair_of_eber_is_not_a_candidate(called: Dict) -> None:
    assert called["built"][PAIR_EBER]["EBER1"] == {"GATCCATGCA": 1}
    assert called["calls"].get(PAIR_EBER) != "eber_candidate"
    found = collect_eber_molecules({"S": {0.1: called["built"]}}, min_reads=1)
    assert ("S", 0.1, PAIR_EBER) not in found


def test_e2e_two_read_pairs_of_eber_make_a_candidate(called: Dict) -> None:
    assert called["calls"][TWO_FRAG_EBER] == "eber_candidate"
    assert "2 read pairs" in called["why"][TWO_FRAG_EBER]


def test_e2e_a_cell_of_single_pair_molecules_does_not_reach_high(
        called: Dict) -> None:
    """Under `min_reads_per_umi: 2` none of its molecules is counted."""
    assert acc.MIN_READS_PER_UMI == 2
    for umis in called["built"][PAIR_POS].values():
        assert set(umis.values()) == {1}
    assert called["calls"].get(PAIR_POS) != "high"


def test_e2e_legend_names_the_unit_of_the_floor(called: Dict) -> None:
    legend = " ".join(called["header"])
    assert "read pairs" in legend
