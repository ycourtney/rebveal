"""A sample with no EBV reads is a result, and it must not sink the run.

WHAT HAPPENED
-------------
The first real 10x 3' run (GSM8023480, unenriched Sjogren's PBMC, 124,605,107
read pairs) aligned cleanly against a combined hg38 + NC_007605.1 index and put
zero reads on the EBV contig. `rebveal run` then died:

    NoEbvReadsError: GSM8023480: ZERO primary reads survived the EBV contig filter
      BAM contigs (references): ('chr1', ..., 'NC_007605.1')
      Expected EBV contigs:     ('NC_007605.1', 'V01555.2', 'EBV_DEL', 'V01555_TRJUNC')
      This is almost always a reference mismatch, not a biological zero.

`NC_007605.1` is in both lists. The reference matched; the message blamed it
anyway, and `run` exposes no `allow_empty`, so the sample could not finish.

In unenriched PBMC most samples are expected to look like this: a 10x lane
carries about a thousand B cells and far fewer than one in a thousand is
infected. A guard that fires on the expected outcome stops every cohort.

THE RULE
--------
The guard exists for a NAMING mismatch, which is decidable from the header
without looking at a count: if none of the allowlisted EBV contigs is in the
BAM, no read could ever have been kept, and that is an error. If one is, the
reads had somewhere to land and none did. That is recorded and reported, never
raised, and never called EBV-negative: a zero at this depth is undetermined.
"""
from __future__ import annotations

import json
import logging
import pickle
from pathlib import Path

import pysam
import pytest

from rebveal._build_pickle import (
    NoEbvReadsError,
    build_cohort_pickle,
    load_gtf_intervals,
    sidecar_path,
)

_SEQ = ("ACGT" * 25)[:91]
_HOST = ("chr1", 248_956_422)
_EBV = ("NC_007605.1", 171_823)
_BC = "AAACCCAAAGAAACCC"


def _write_bam(path: Path, contigs, reads=()) -> Path:
    """`contigs`: [(name, length)]. `reads`: [(name, contig, pos0, umi)]."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]}
    tid = {n: i for i, (n, _) in enumerate(contigs)}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, contig, pos0, umi in reads:
            a = pysam.AlignedSegment()
            a.query_name = name
            a.reference_id = tid[contig]
            a.reference_start = pos0
            a.mapping_quality = 255
            a.cigartuples = [(0, 91)]
            a.query_sequence = _SEQ
            a.flag = 0
            a.set_tag("CB", _BC)
            a.set_tag("UB", umi)
            out.write(a)
    pysam.index(str(path))
    return path


def _gtf(tmp_path: Path) -> Path:
    path = tmp_path / "r.gtf"
    path.write_text('NC_007605.1\ttest\texon\t1001\t1100\t.\t+\t.\t'
                    'gene_id "EBNA1"; gene_name "EBNA1";\n')
    return path


def _libraries(out: Path) -> dict:
    return json.loads(sidecar_path(out).read_text())["libraries"]


def test_an_empty_ebv_subset_with_the_contig_in_its_header_builds(tmp_path):
    """The exact shape `rebveal align` leaves behind: `ebv_only.bam` keeps the
    full header and holds no records."""
    bam = _write_bam(tmp_path / "ebv_only.bam", [_HOST, _EBV])
    out = tmp_path / "cohort.pkl"

    build_cohort_pickle([("GSM8023480", bam)], load_gtf_intervals(_gtf(tmp_path)), out)

    with out.open("rb") as f:
        assert set(pickle.load(f)) == {"GSM8023480"}


def test_host_reads_only_with_the_contig_in_the_header_builds(tmp_path):
    """A full, unsubset BAM: reads exist, all on host, EBV contig present."""
    bam = _write_bam(tmp_path / "full.bam", [_HOST, _EBV],
                     [("h", "chr1", 6_700, "HOSTUMI00001")])
    out = tmp_path / "cohort.pkl"

    build_cohort_pickle([("S1", bam)], load_gtf_intervals(_gtf(tmp_path)), out)

    assert out.exists()


def test_the_sidecar_records_which_libraries_had_no_ebv_reads(tmp_path):
    """Downstream reporting needs this from the file, not from a log line."""
    zero = _write_bam(tmp_path / "zero.bam", [_HOST, _EBV])
    hit = _write_bam(tmp_path / "hit.bam", [_HOST, _EBV],
                     [("r", "NC_007605.1", 1010, "UMI000000001")])
    out = tmp_path / "cohort.pkl"

    build_cohort_pickle([("ZERO", zero), ("HIT", hit)],
                        load_gtf_intervals(_gtf(tmp_path)), out)

    libs = _libraries(out)
    assert libs["ZERO"]["zero_ebv_reads"] is True
    assert libs["HIT"]["zero_ebv_reads"] is False


def test_one_zero_sample_does_not_sink_the_rest_of_the_cohort(tmp_path):
    zero = _write_bam(tmp_path / "zero.bam", [_HOST, _EBV])
    hit = _write_bam(tmp_path / "hit.bam", [_HOST, _EBV],
                     [("r", "NC_007605.1", 1010, "UMI000000001")])
    out = tmp_path / "cohort.pkl"

    pkl = build_cohort_pickle([("ZERO", zero), ("HIT", hit)],
                              load_gtf_intervals(_gtf(tmp_path)), out)

    assert set(pkl) == {"ZERO", "HIT"}
    assert pkl["HIT"][0.1][_BC]["EBNA1"] == {"UMI000000001": 1}
    assert pkl["ZERO"][0.1] == {}


def test_a_zero_is_logged_loudly_and_never_as_ebv_negative(tmp_path, caplog):
    bam = _write_bam(tmp_path / "ebv_only.bam", [_HOST, _EBV])

    with caplog.at_level(logging.WARNING, logger="rebveal._build_pickle"):
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(_gtf(tmp_path)),
                            tmp_path / "o.pkl")

    text = " ".join(r.getMessage() for r in caplog.records
                    if r.levelno >= logging.WARNING)
    assert "S1" in text
    assert "NC_007605.1" in text            # the contig that WAS present
    assert "undetermined" in text.lower()
    assert "Log.final.out" in text          # how to rule out a failed alignment


def test_a_contig_naming_mismatch_still_raises(tmp_path):
    """The guard's real job is untouched: nothing allowlisted is in the BAM."""
    bam = _write_bam(tmp_path / "wrong.bam", [_HOST, ("chrEBV", 171_823)],
                     [("r", "chrEBV", 1010, "UMI000000001")])
    out = tmp_path / "o.pkl"

    with pytest.raises(NoEbvReadsError, match="reference mismatch"):
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(_gtf(tmp_path)), out)

    assert not out.exists()


def test_an_explicit_allowlist_absent_from_the_header_still_raises(tmp_path):
    """A header that carries a DEFAULT contig does not excuse a configured
    allowlist that names something else."""
    bam = _write_bam(tmp_path / "b.bam", [_HOST, _EBV])

    with pytest.raises(NoEbvReadsError, match="reference mismatch"):
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(_gtf(tmp_path)),
                            tmp_path / "o.pkl", ebv_contigs=["V01555.2"])


# --------------------------------------------------------------------------- #
# `rebveal run`: say which samples were zero, with STAR's own numbers
# --------------------------------------------------------------------------- #
#
# The build log line above is one warning in a long run. `run` repeats it at
# the point a user is reading, next to the host mapping rate, because that rate
# is the difference between "no EBV reads" and "nothing aligned at all". The
# full BAM is deleted after the EBV subset, so STAR's Log.final.out is the only
# surviving evidence.

from rebveal._zero_ebv import (
    ZeroFromFailedAlignmentError,
    report_zero_ebv_samples,
    star_mapping_summary,
    zero_ebv_samples,
)

_LOG_FINAL = """\
                                 Started job on |	Dec 06 16:34:10
                          Number of input reads |	{n_input}
                      Average input read length |	91
                                    UNIQUE READS:
                   Uniquely mapped reads number |	{n_unique}
                        Uniquely mapped reads % |	{pct}%
                             MULTI-MAPPING READS:
        Number of reads mapped to multiple loci |	1234
"""


def _star_dir(tmp_path: Path, name: str, n_input=124_605_107,
              n_unique=106_000_000, pct="85.07") -> Path:
    d = tmp_path / name / "star"
    d.mkdir(parents=True)
    (d / "Log.final.out").write_text(
        _LOG_FINAL.format(n_input=n_input, n_unique=n_unique, pct=pct))
    return d


def _sidecar(tmp_path: Path, libs: dict) -> Path:
    pkl = tmp_path / "rebveal_cell_genes.pkl"
    sidecar_path(pkl).write_text(json.dumps({"libraries": libs}))
    return pkl


def test_star_mapping_summary_reads_log_final_out(tmp_path):
    got = star_mapping_summary(_star_dir(tmp_path, "S1"))
    assert got == {"input_reads": 124_605_107, "uniquely_mapped": 106_000_000,
                   "uniquely_mapped_pct": 85.07}


def test_star_mapping_summary_is_none_without_the_log(tmp_path):
    assert star_mapping_summary(tmp_path / "nowhere") is None


def test_zero_samples_come_from_the_sidecar(tmp_path):
    pkl = _sidecar(tmp_path, {"A": {"zero_ebv_reads": True},
                              "B": {"zero_ebv_reads": False},
                              "C": {}})
    assert zero_ebv_samples(pkl) == ["A"]


def test_no_sidecar_means_nothing_to_report(tmp_path):
    """The Solo-matrix (enriched) build writes none."""
    assert zero_ebv_samples(tmp_path / "rebveal_cell_genes.pkl") == []


def test_the_report_puts_the_host_mapping_rate_next_to_the_zero(tmp_path):
    pkl = _sidecar(tmp_path, {"S1": {"zero_ebv_reads": True}})
    lines = report_zero_ebv_samples(pkl, {"S1": _star_dir(tmp_path, "S1")})

    text = "\n".join(lines)
    assert "S1" in text
    assert "124,605,107" in text and "85.07%" in text
    assert "undetermined" in text.lower()
    assert "EBV-negative" in text           # as the reading it warns against


def test_the_report_says_so_when_the_star_log_is_gone(tmp_path):
    pkl = _sidecar(tmp_path, {"S1": {"zero_ebv_reads": True}})
    text = "\n".join(report_zero_ebv_samples(pkl, {"S1": tmp_path / "gone"}))
    assert "Log.final.out" in text and "could not" in text


def test_a_run_with_no_zero_samples_reports_nothing(tmp_path):
    pkl = _sidecar(tmp_path, {"S1": {"zero_ebv_reads": False}})
    assert report_zero_ebv_samples(pkl, {"S1": _star_dir(tmp_path, "S1")}) == []


def test_a_zero_from_an_alignment_that_mapped_nothing_is_an_error(tmp_path):
    """STAR saw reads and placed none of them anywhere. Zero EBV reads then
    says nothing about EBV, and writing it up as a result is the silent zero
    this project keeps getting bitten by."""
    pkl = _sidecar(tmp_path, {"S1": {"zero_ebv_reads": True}})
    star = _star_dir(tmp_path, "S1", n_unique=0, pct="0.00")

    with pytest.raises(ZeroFromFailedAlignmentError, match="S1"):
        report_zero_ebv_samples(pkl, {"S1": star})


def test_run_pipeline_reports_zero_samples_after_the_build():
    """Wiring: the report has to be called from `run_pipeline` itself."""
    import inspect

    import rebveal._run as R

    src = inspect.getsource(R.run_pipeline)
    assert "report_zero_ebv_samples" in src
    assert src.index("_build(build_samples") < src.index("report_zero_ebv_samples")


# --------------------------------------------------------------------------- #
# End to end past align: real build, real caller, on the shape that crashed
# --------------------------------------------------------------------------- #


def test_a_zero_sample_reaches_an_answer_file_through_the_real_build_and_caller(
        tmp_path):
    """Everything `rebveal run` does after STAR, on GSM8023480's exact shape:
    a combined-index header, the packaged NC_007605 annotation, and an
    `ebv_only.bam` with no records. Before the fix `_build` raised here and no
    output file was ever written."""
    import csv

    import rebveal._run as R

    out = tmp_path / "out"
    star = out / "S1" / "star"
    star.mkdir(parents=True)
    bam = _write_bam(star / "ebv_only.bam", [_HOST, _EBV])
    counts = out / "rebveal_cell_genes.pkl"

    R._build([("S1", str(bam))], str(counts), enriched=False)

    cells = [f"B{i:04d}" for i in range(60)] + [f"N{i:04d}" for i in range(120)]
    with open(out / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sample", "barcode", "nCount_RNA"])
        w.writerows(["S1", bc, 5000] for bc in cells)
    with open(out / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sample", "barcode", "is_b_cell"])
        w.writerows(["S1", bc, "TRUE" if bc.startswith("B") else "FALSE"]
                    for bc in cells)
    cfg = out / "call_config.yaml"
    cfg.write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out}"\neber_policy: exclude\n'
        'pipeline: {}\nebv_contigs: [NC_007605.1]\n'
        'latency_genes: [EBNA1, LMP1, LMP2A]\nlytic_genes: [BZLF1]\n')

    R._call(str(cfg))

    assert _libraries(counts)["S1"]["zero_ebv_reads"] is True
    answer = (out / "ebv_positive_cells.csv").read_text()
    assert "EBV+ CELLS (call == high): 0 of 60 B cells" in answer
    assert "no cell carries any EBV molecule" in answer
    summary = json.loads((out / "summary.json").read_text())
    assert summary["n_calls"] == 0
    assert summary["per_sample_b_cells"] == {"S1": 60}


# --------------------------------------------------------------------------- #
# Review round: ways the header rule alone could wave a broken run through
# --------------------------------------------------------------------------- #


def test_reads_stranded_on_an_ebv_contig_outside_the_allowlist_raise(tmp_path):
    """Header overlap is not enough when the reads show the allowlist is wrong.
    Here an allowlisted contig (EBV_DEL) IS in the header, and the only EBV
    read sits on NC_007605.1, which the configured allowlist leaves out."""
    bam = _write_bam(tmp_path / "b.bam",
                     [_HOST, _EBV, ("EBV_DEL", 11_800)],
                     [("r", "NC_007605.1", 1010, "UMI000000001")])
    out = tmp_path / "o.pkl"

    with pytest.raises(NoEbvReadsError, match="NC_007605.1"):
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(_gtf(tmp_path)),
                            out, ebv_contigs=["EBV_DEL"])

    assert not out.exists()


def test_a_zero_with_a_gtf_from_another_build_raises(tmp_path):
    """With no reads there is nothing to trip the GTF check on, so an all-zero
    cohort annotated with the wrong build would finish without complaint."""
    gtf = tmp_path / "v.gtf"
    gtf.write_text('V01555.2\ttest\texon\t1001\t1100\t.\t+\t.\t'
                   'gene_id "EBNA1"; gene_name "EBNA1";\n')
    bam = _write_bam(tmp_path / "b.bam", [_HOST, _EBV])

    with pytest.raises(NoEbvReadsError, match="GTF"):
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(gtf),
                            tmp_path / "o.pkl")


def test_the_mismatch_message_does_not_offer_allow_empty(tmp_path):
    """That branch only fires when no allowlisted contig is in the header, and
    forcing an empty entry through is never the answer to that."""
    bam = _write_bam(tmp_path / "b.bam", [_HOST, ("chrEBV", 171_823)],
                     [("r", "chrEBV", 1010, "UMI000000001")])

    with pytest.raises(NoEbvReadsError) as exc:
        build_cohort_pickle([("S1", bam)], load_gtf_intervals(_gtf(tmp_path)),
                            tmp_path / "o.pkl")

    assert "allow_empty" not in str(exc.value)
    assert "ebv_contig" in str(exc.value)


def test_a_forced_empty_entry_is_not_recorded_as_a_matched_zero(tmp_path):
    forced = _write_bam(tmp_path / "forced.bam", [_HOST, ("chrEBV", 171_823)],
                        [("r", "chrEBV", 1010, "UMI000000001")])
    real = _write_bam(tmp_path / "real.bam", [_HOST, _EBV])
    hit = _write_bam(tmp_path / "hit.bam", [_HOST, _EBV],
                     [("r", "NC_007605.1", 1010, "UMI000000001")])
    out = tmp_path / "o.pkl"

    build_cohort_pickle([("FORCED", forced), ("REAL", real), ("HIT", hit)],
                        load_gtf_intervals(_gtf(tmp_path)), out, allow_empty=True)

    libs = _libraries(out)
    assert libs["FORCED"]["zero_ebv_reads"] is True
    assert libs["FORCED"]["zero_ebv_reference_matched"] is False
    assert libs["REAL"]["zero_ebv_reference_matched"] is True
    assert libs["HIT"]["zero_ebv_reference_matched"] is None


def test_the_report_calls_out_a_forced_unmatched_zero(tmp_path):
    pkl = _sidecar(tmp_path, {"S1": {"zero_ebv_reads": True,
                                     "zero_ebv_reference_matched": False}})
    text = "\n".join(report_zero_ebv_samples(pkl, {"S1": _star_dir(tmp_path, "S1")}))
    assert "allow_empty" in text
    assert "says nothing about EBV" in text
    assert "undetermined at this depth" not in text


def test_zero_input_reads_is_a_failed_alignment(tmp_path):
    pkl = _sidecar(tmp_path, {"S1": {"zero_ebv_reads": True}})
    star = _star_dir(tmp_path, "S1", n_input=0, n_unique=0, pct="0.00")

    with pytest.raises(ZeroFromFailedAlignmentError, match="0 input reads"):
        report_zero_ebv_samples(pkl, {"S1": star})


def test_a_low_host_mapping_rate_is_flagged_not_vouched_for(tmp_path):
    """One read mapped is not 'the alignment ran'."""
    pkl = _sidecar(tmp_path, {"S1": {"zero_ebv_reads": True}})
    star = _star_dir(tmp_path, "S1", n_unique=1, pct="0.00")

    text = "\n".join(report_zero_ebv_samples(pkl, {"S1": star}))

    assert "LOW" in text
    assert "The alignment ran" not in text


def test_a_healthy_mapping_rate_is_not_flagged_low(tmp_path):
    pkl = _sidecar(tmp_path, {"S1": {"zero_ebv_reads": True}})
    text = "\n".join(report_zero_ebv_samples(pkl, {"S1": _star_dir(tmp_path, "S1")}))
    assert "LOW" not in text


def test_a_sample_left_in_a_stale_sidecar_is_not_reported(tmp_path):
    """`run` skips the build when the pickle already covers the config, so a
    sample since dropped from the config is still in the sidecar."""
    pkl = _sidecar(tmp_path, {"GONE": {"zero_ebv_reads": True},
                              "S1": {"zero_ebv_reads": True}})
    lines = report_zero_ebv_samples(pkl, {"S1": _star_dir(tmp_path, "S1")})
    assert len(lines) == 1 and lines[0].startswith("S1:")


def test_the_index_junction_count_honours_a_custom_ebv_contig(tmp_path):
    from rebveal import cli

    (tmp_path / "sjdbList.out.tab").write_text(
        "chr1\t100\t200\t+\nchrEBV\t11480\t11625\t+\n")
    assert cli._index_ebv_junction_count(tmp_path) == 0
    assert cli._index_ebv_junction_count(tmp_path, ["chrEBV"]) == 1


# --------------------------------------------------------------------------- #
# The answer file: a zero sample is undetermined THERE, not only in the log
# --------------------------------------------------------------------------- #
#
# A log line is invisible once the run is over. `ebv_positive_cells.csv` is the
# file that gets read and quoted, and for a zero sample it said only
# "0 of N B cells ... no cell carries any EBV molecule".

from rebveal._primary_output import zero_ebv_caveats


def test_no_zero_samples_adds_no_caveat():
    libs = {"S1": {"zero_ebv_reads": False}, "S2": {}}
    assert zero_ebv_caveats(libs, ["S1", "S2"]) == []
    assert zero_ebv_caveats(None, ["S1"]) == []


def test_zero_samples_are_named_and_called_undetermined():
    libs = {"S1": {"zero_ebv_reads": True, "zero_ebv_reference_matched": True},
            "S2": {"zero_ebv_reads": False},
            "S3": {"zero_ebv_reads": True, "zero_ebv_reference_matched": True}}
    caveats = zero_ebv_caveats(libs, ["S1", "S2", "S3"])
    assert len(caveats) == 1
    text = caveats[0]
    assert "2 of 3" in text and "S1" in text and "S3" in text and "S2" not in text
    assert "UNDETERMINED" in text
    assert "NOT EBV-negative" in text


def test_a_sidecar_entry_outside_this_call_is_ignored():
    libs = {"GONE": {"zero_ebv_reads": True}, "S1": {"zero_ebv_reads": False}}
    assert zero_ebv_caveats(libs, ["S1"]) == []


def test_a_forced_unmatched_zero_gets_its_own_harder_caveat():
    libs = {"S1": {"zero_ebv_reads": True, "zero_ebv_reference_matched": False}}
    caveats = zero_ebv_caveats(libs, ["S1"])
    assert len(caveats) == 1
    assert "allow_empty" in caveats[0] and "S1" in caveats[0]
    assert "UNDETERMINED" not in caveats[0]


def test_the_answer_file_itself_says_a_zero_sample_is_undetermined(tmp_path):
    import csv

    import rebveal._run as R

    out = tmp_path / "out"
    star = out / "S1" / "star"
    star.mkdir(parents=True)
    bam = _write_bam(star / "ebv_only.bam", [_HOST, _EBV])
    R._build([("S1", str(bam))], str(out / "rebveal_cell_genes.pkl"), enriched=False)
    cells = [f"B{i:04d}" for i in range(60)] + [f"N{i:04d}" for i in range(120)]
    with open(out / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sample", "barcode", "nCount_RNA"])
        w.writerows(["S1", bc, 5000] for bc in cells)
    with open(out / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sample", "barcode", "is_b_cell"])
        w.writerows(["S1", bc, "TRUE" if bc.startswith("B") else "FALSE"]
                    for bc in cells)
    cfg = out / "call_config.yaml"
    cfg.write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out}"\neber_policy: exclude\n'
        'pipeline: {}\nebv_contigs: [NC_007605.1]\n'
        'latency_genes: [EBNA1, LMP1, LMP2A]\nlytic_genes: [BZLF1]\n')

    R._call(str(cfg))

    header = [ln for ln in (out / "ebv_positive_cells.csv").read_text().splitlines()
              if ln.startswith("#")]
    zero = [ln for ln in header if "ZERO reads on the EBV contig" in ln]
    assert len(zero) == 1
    assert "S1" in zero[0] and "UNDETERMINED" in zero[0]
    assert "NOT EBV-negative" in zero[0]
