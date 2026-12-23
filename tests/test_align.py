"""Tests for `rebveal align` (Task 1.3): combined-index align, honest
filters by default, EBV-contig BAM subset.

STAR need not be installed to run these. Following the same approach as
`tests/test_build_index.py`, they mock `subprocess.run` and assert on the
constructed command list(s), rather than on real STAR/samtools output. The
`stub_missing_external_tools` fixture (tests/conftest.py) satisfies the
command's own "is the tool on PATH" check when a tool is absent.

Context (Task 1.1/1.2): `build-index --host-fasta` now builds a COMBINED
host+EBV STAR index so host-derived reads compete for alignment against the
host contig(s) instead of being force-mapped onto the small EBV genome. This
task makes `align`'s default filters "honest" for that combined-index world
(an absolute match-length floor + real splice-overhang requirements, not the
old length-ratio filters that were tuned for an EBV-only index) and subsets
the resulting BAM down to the EBV contig, since everything downstream only
cares about EBV-mapped reads.
"""
from __future__ import annotations

import gzip
import subprocess as _subprocess
from pathlib import Path

import pytest
from click.testing import CliRunner

from rebveal import cli

# These tests record the command that would be run; they never execute STAR or
# samtools. The fixture supplies a stand-in for whichever tool is not installed.
pytestmark = pytest.mark.usefixtures("stub_missing_external_tools")


def _fake_run_factory(calls):
    """Record the command, and -- for STAR -- create the artifacts STAR would.

    `align` now VERIFIES its outputs before printing a success banner (a STAR
    run that dies fatally can still exit 0 and leave a populated output
    prefix), so a stub that records the argv without producing anything would
    look exactly like that failure. Simulating the two artifacts downstream
    stages consume keeps these command-construction tests honest.
    """
    def _fake_run(cmd, **kwargs):
        calls.append(cmd)
        if cmd and cmd[0] == "STAR" and "--outFileNamePrefix" in cmd:
            prefix = Path(cmd[cmd.index("--outFileNamePrefix") + 1])
            prefix.mkdir(parents=True, exist_ok=True)
            solo = prefix / "Solo.out" / "GeneFull_ExonOverIntron" / "raw"
            solo.mkdir(parents=True, exist_ok=True)
            (solo / "barcodes.tsv").write_text("AAAA\n")
            _write_header_only_bam(prefix / "Aligned.sortedByCoord.out.bam")
        # `**kwargs` rather than `check=True`: `align`'s EBV-subset step pipes
        # `samtools view`'s captured stdout into `samtools sort` via `input=`
        # (see cli.py), so the stub is called with `capture_output=`/`input=`
        # too. Return an empty `.stdout` so that real code path doesn't crash
        # when subprocess.run is mocked out.
        return _subprocess.CompletedProcess(cmd, 0, stdout=b"")
    return _fake_run


def _write_header_only_bam(path: Path, contig: str = "NC_007605.1") -> None:
    """A real (read-free) BAM whose header declares `contig`.

    `align` reads the header to decide which EBV contig(s) to subset into
    `ebv_only.bam`, so the stub's BAM has to be parseable, not just present.
    """
    import pysam
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": contig, "LN": 171823}]}
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass


def _write_inputs(tmp_path: Path):
    """Touch the click.Path(exists=True) inputs `align` requires. Content
    doesn't matter since `--umi-len` is always passed explicitly below (skips
    the auto-detect-from-R1 code path, which would need a real FASTQ)."""
    r1 = tmp_path / "S1_R1.fq.gz"
    cdna = tmp_path / "S1_cdna.fq.gz"
    with gzip.open(r1, "wt") as f:
        f.write("@r\nACGT\n+\nIIII\n")
    with gzip.open(cdna, "wt") as f:
        f.write("@r\nACGT\n+\nIIII\n")
    star_index = tmp_path / "combined_index"
    star_index.mkdir()
    whitelist = tmp_path / "whitelist.txt"
    whitelist.write_text("AAAA\n")
    return str(r1), str(cdna), str(star_index), str(whitelist)


def _invoke_align(tmp_path, monkeypatch, extra_args=None):
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    r1, cdna, star_index, whitelist = _write_inputs(tmp_path)
    out_dir = tmp_path / "out"
    args = [
        "align",
        "--r1", r1,
        "--r2", cdna,
        "--star-index", star_index,
        "--whitelist", whitelist,
        "--out-dir", str(out_dir),
        "--umi-len", "12",
    ] + (extra_args or [])
    result = CliRunner().invoke(cli.main, args)
    assert result.exit_code == 0, result.output
    return calls, r1, cdna, star_index, out_dir


def _flag_value(cmd, flag):
    return cmd[cmd.index(flag) + 1]


# ---------------------------------------------------------------------------
# Combined index + file wiring
# ---------------------------------------------------------------------------
def test_align_umi_len_10_sets_solo_umi_len(tmp_path, monkeypatch):
    """`--umi-len 10` (10x 5' v2 chemistry) must set STARsolo's
    `--soloUMIlen` to 10, not silently keep the v3 value of 12 -- otherwise
    a v2 barcode FASTQ (16 CB + 10 UMI = 26bp) gets misread and v2 UMIs
    silently zero out."""
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    r1, cdna, star_index, whitelist = _write_inputs(tmp_path)
    out_dir = tmp_path / "out"
    args = [
        "align",
        "--r1", r1,
        "--r2", cdna,
        "--star-index", star_index,
        "--whitelist", whitelist,
        "--out-dir", str(out_dir),
        "--umi-len", "10",
    ]
    result = CliRunner().invoke(cli.main, args)
    assert result.exit_code == 0, result.output
    star_cmd = calls[0]
    assert _flag_value(star_cmd, "--soloUMIlen") == "10"
    assert _flag_value(star_cmd, "--soloCBlen") == "16"
    assert _flag_value(star_cmd, "--soloUMIstart") == "17"


def test_align_uses_combined_index_and_correct_read_files(tmp_path, monkeypatch):
    """The STAR command must use whatever --star-index dir it's given (a
    combined host+EBV index from `build-index --host-fasta` works exactly
    like any other STAR index dir here -- align doesn't need to inspect its
    contents) and must feed STARsolo the cDNA file (R2/--r2, the combined
    R2-union-R1cdna file) and the barcode file (R1/--r1) in STARsolo's
    documented --readFilesIn order: cDNA read first, barcode read second."""
    calls, r1, cdna, star_index, out_dir = _invoke_align(tmp_path, monkeypatch)
    star_cmd = calls[0]
    assert _flag_value(star_cmd, "--genomeDir") == star_index
    read_files_idx = star_cmd.index("--readFilesIn")
    assert star_cmd[read_files_idx + 1] == cdna  # cDNA read first
    assert star_cmd[read_files_idx + 2] == r1    # barcode read second


# ---------------------------------------------------------------------------
# Honest filters (default) vs. legacy permissive filters (explicit flag)
# ---------------------------------------------------------------------------
def test_align_default_filters_are_honest(tmp_path, monkeypatch):
    calls, *_ = _invoke_align(tmp_path, monkeypatch)
    star_cmd = calls[0]
    assert _flag_value(star_cmd, "--outFilterScoreMinOverLread") == "0"
    assert _flag_value(star_cmd, "--outFilterMatchNmin") == "40"
    assert _flag_value(star_cmd, "--alignSJoverhangMin") == "20"
    assert _flag_value(star_cmd, "--alignSJDBoverhangMin") == "20"
    # The old ratio-based match filter must NOT be present by default.
    assert "--outFilterMatchNminOverLread" not in star_cmd


def test_align_legacy_filters_flag_restores_old_permissive_values(tmp_path, monkeypatch):
    calls, *_ = _invoke_align(tmp_path, monkeypatch, extra_args=["--legacy-filters"])
    star_cmd = calls[0]
    assert _flag_value(star_cmd, "--outFilterScoreMinOverLread") == "0.1"
    assert _flag_value(star_cmd, "--outFilterMatchNminOverLread") == "0.1"
    assert _flag_value(star_cmd, "--outFilterScoreMin") == "0"
    # The new absolute/splice-overhang honest filters must NOT be present.
    assert "--outFilterMatchNmin" not in star_cmd
    assert "--alignSJoverhangMin" not in star_cmd
    assert "--alignSJDBoverhangMin" not in star_cmd


def test_align_help_documents_legacy_filters_flag():
    result = CliRunner().invoke(cli.main, ["align", "--help"])
    assert result.exit_code == 0
    assert "--legacy-filters" in result.output


# ---------------------------------------------------------------------------
# capture-mode hyb: relaxed filters must not stack with the honest defaults
# ---------------------------------------------------------------------------
def test_align_hyb_composed_command_has_no_stacked_honest_filter(tmp_path, monkeypatch):
    """Regression for the Task-1.3 hyb/honest-filter interaction bug.

    `HYB_STAR_OVERRIDES` was written to REPLACE-in-place the old ratio-based
    match filter (`--outFilterMatchNminOverLread`), assuming the base filter
    set was the legacy one. Once the honest default emits an ABSOLUTE floor
    (`--outFilterMatchNmin 40`) instead, that flag name never matches, so the
    override gets APPENDED rather than substituted: the composed
    `align --capture-mode hyb` STAR command ends up carrying BOTH
    `--outFilterMatchNmin 40` (honest, absolute, ~90bp read effectively
    stricter than hyb's floor) AND `--outFilterMatchNminOverLread 0.3` (hyb's
    intended relaxed ratio floor) at once -- a stricter-than-intended,
    self-contradictory composite. This asserts on the REAL composed STAR
    argv built by `rebveal align --capture-mode hyb` (not a synthetic list
    fed straight to `_apply_star_overrides`), which is what let the bug
    through review the first time.
    """
    calls, *_ = _invoke_align(tmp_path, monkeypatch, extra_args=["--capture-mode", "hyb"])
    star_cmd = calls[0]
    # The honest absolute floor must NOT leak into the hyb-composed command.
    assert "--outFilterMatchNmin" not in star_cmd
    # Hyb's relaxed ratio floor (and its other overrides) must be present,
    # each exactly once.
    assert _flag_value(star_cmd, "--outFilterMatchNminOverLread") == "0.3"
    assert star_cmd.count("--outFilterMatchNminOverLread") == 1  # not duplicated
    assert _flag_value(star_cmd, "--outFilterScoreMinOverLread") == "0.3"
    assert _flag_value(star_cmd, "--alignSJoverhangMin") == "8"
    assert _flag_value(star_cmd, "--alignSJDBoverhangMin") == "3"
    assert _flag_value(star_cmd, "--alignIntronMin") == "20"
    assert _flag_value(star_cmd, "--alignIntronMax") == "170000"


# ---------------------------------------------------------------------------
# STAR BAM-sort RAM headroom -- SUPERSEDED (deep-library scalability fix,
# Task: EBV-contig subset of STAR's sorted output)
# ---------------------------------------------------------------------------
# `--limitBAMsortRAM`/`--outBAMsortingBinsN` tune STAR's coordinate sort of
# the FULL host+EBV BAM, and STAR DOES perform that sort -- it has to, because
# STARsolo only attaches the corrected CB/UB tags while writing a sorted BAM
# (see `test_align_star_must_sort_to_emit_cb_ub_tags`). An earlier revision
# set `BAM Unsorted` to dodge the sort cost and disconnected these two flags
# as "dead no-ops"; that combination is a fatal STAR parameter error, so the
# align stage could not run at all. Both flags must therefore reach STAR.
def test_align_bam_sort_ram_options_reach_star(tmp_path, monkeypatch):
    """`--limit-bam-sort-ram`/`--bam-sorting-bins` must be forwarded to STAR
    with the caller's values. STAR performs the coordinate sort these flags
    were tuned for, and on deep libraries the sort OOMs without them."""
    calls, *_ = _invoke_align(
        tmp_path, monkeypatch,
        extra_args=["--limit-bam-sort-ram", "60000000000", "--bam-sorting-bins", "200"],
    )
    star_cmd = calls[0]
    assert _flag_value(star_cmd, "--limitBAMsortRAM") == "60000000000"
    assert _flag_value(star_cmd, "--outBAMsortingBinsN") == "200"


def test_align_default_bam_sort_ram_and_bins_reach_star(tmp_path, monkeypatch):
    """The default (unset) `--limit-bam-sort-ram`/`--bam-sorting-bins` values
    must still reach STAR, so an unconfigured run gets rebveal's defaults
    (24 GB / 100 bins) rather than STAR's own (which OOM on deep libraries)."""
    calls, *_ = _invoke_align(tmp_path, monkeypatch)
    star_cmd = calls[0]
    assert _flag_value(star_cmd, "--limitBAMsortRAM") == "24000000000"
    assert _flag_value(star_cmd, "--outBAMsortingBinsN") == "100"


# ---------------------------------------------------------------------------
# STAR must emit a COORDINATE-SORTED BAM (CB/UB tags require it)
# ---------------------------------------------------------------------------
def test_align_star_emits_sorted_bam(tmp_path, monkeypatch):
    """`align` must ask STAR for `BAM SortedByCoordinate`, NOT `BAM Unsorted`.

    Regression test for the defect that made the align stage unrunnable:
    `--outSAMtype BAM Unsorted` together with CB/UB in `--outSAMattributes`
    is a FATAL STAR parameter error --

        EXITING because of fatal PARAMETERS error: CB and/or UB attributes in
        --outSAMattributes can only be output in the sorted BAM file.

    STARsolo can only attach the CORRECTED barcode/UMI tags while writing the
    sorted BAM, and every downstream consumer reads them.
    """
    calls, *_ = _invoke_align(tmp_path, monkeypatch)
    star_cmd = calls[0]
    i = star_cmd.index("--outSAMtype")
    assert star_cmd[i + 1 : i + 3] == ["BAM", "SortedByCoordinate"]
    assert "Unsorted" not in star_cmd


def test_align_star_must_sort_to_emit_cb_ub_tags(tmp_path, monkeypatch):
    """The INVARIANT behind the test above, asserted directly so that changing
    either side alone fails loudly: if CB/UB are requested in
    `--outSAMattributes`, `--outSAMtype` MUST be `BAM SortedByCoordinate`.

    The previous test suite checked each half independently and so happily
    locked in a command STAR rejects outright. Dropping CB/UB instead of
    sorting is NOT an acceptable way to satisfy this -- the raw CR/UR tags are
    uncorrected, and downstream (`_build_pickle.count_bam`, `_capture_counts`,
    `_splice_scan`) all read the corrected ones.
    """
    calls, *_ = _invoke_align(tmp_path, monkeypatch)
    star_cmd = calls[0]
    attr_i = star_cmd.index("--outSAMattributes")
    attrs = []
    for tok in star_cmd[attr_i + 1:]:
        if tok.startswith("--"):
            break
        attrs.append(tok)
    assert "CB" in attrs and "UB" in attrs, "corrected tags must be requested"
    type_i = star_cmd.index("--outSAMtype")
    assert star_cmd[type_i + 1 : type_i + 3] == ["BAM", "SortedByCoordinate"], (
        "CB/UB in --outSAMattributes requires SortedByCoordinate; "
        "STAR exits with a fatal parameter error otherwise"
    )


# ---------------------------------------------------------------------------
# Post-align EBV-contig BAM subset -- filter-then-sort-the-tiny-subset-only
# ---------------------------------------------------------------------------
def test_align_subsets_bam_to_ebv_contig(tmp_path, monkeypatch):
    """After STAR (coordinate-sorted), `align` must:

      1. Filter `Aligned.sortedByCoord.out.bam` down to the EBV contig
         (NC_007605.1) by
         RNAME via `samtools view -e 'rname=="..."'` -- an expression/stream
         filter that needs NO coordinate index, so the full (potentially
         >1B-record) BAM is never indexed or sorted.
      2. Sort ONLY that tiny EBV-only subset (piped via `samtools view`'s
         captured stdout into `samtools sort`'s stdin) into `ebv_only.bam`.
      3. Index the resulting small, sorted `ebv_only.bam`.

    This is the actual fix: the full BAM is subset BEFORE any sort/index
    ever touches it, so sort cost scales with the (tiny) EBV read count, not
    with total library depth.
    """
    calls, r1, cdna, star_index, out_dir = _invoke_align(tmp_path, monkeypatch)
    assert len(calls) == 4, "expected STAR + samtools view + samtools sort + samtools index"
    star_bam = str(out_dir / "Aligned.sortedByCoord.out.bam")
    ebv_bam = str(out_dir / "ebv_only.bam")

    view_cmd = calls[1]
    assert view_cmd[0] == "samtools"
    assert "view" in view_cmd
    assert "-b" in view_cmd
    assert "-e" in view_cmd
    e_expr = view_cmd[view_cmd.index("-e") + 1]
    assert e_expr == 'rname=="NC_007605.1"'
    assert star_bam in view_cmd
    # The full BAM must never be indexed or given as a `samtools view`
    # REGION argument (that would require an index) -- filtering is by the
    # `-e` expression alone.
    assert "index" not in view_cmd

    sort_cmd = calls[2]
    assert sort_cmd[0] == "samtools"
    assert "sort" in sort_cmd
    assert _flag_value(sort_cmd, "-o") == ebv_bam
    # Sorts the piped EBV-only stream ("-" = stdin), not a coordinate region
    # of the full BAM.
    assert sort_cmd[-1] == "-"
    assert star_bam not in sort_cmd

    index_cmd = calls[3]
    assert index_cmd[0] == "samtools"
    assert "index" in index_cmd
    assert ebv_bam in index_cmd
    # The index step must act on the small EBV-only BAM, never the full one.
    assert star_bam not in index_cmd


def test_align_ebv_sort_uses_threads_for_parallelism(tmp_path, monkeypatch):
    """The (now tiny, EBV-contig-only) `samtools sort` step must still be
    given an adequate/real parallelism setting -- reusing `align`'s own
    `--threads` (already meaningful; it drives STAR's `--runThreadN`) via
    `-@`, rather than silently dropping all thread configuration once the
    old `--limitBAMsortRAM`/`--outBAMsortingBinsN` STAR knobs stop applying."""
    calls, *_ = _invoke_align(tmp_path, monkeypatch, extra_args=["--threads", "6"])
    sort_cmd = calls[2]
    assert _flag_value(sort_cmd, "-@") == "6"


def test_align_deletes_big_full_bam_when_present(tmp_path, monkeypatch):
    """Once `ebv_only.bam` is built, nothing downstream reads the big
    `Aligned.sortedByCoord.out.bam` -- on deep libraries it can be enormous
    (>1B alignment records), so `align` deletes it to reclaim disk. STAR
    itself is mocked (never actually runs), so pre-create the file `align`
    is expected to delete, proving the delete step actually ran rather than
    trivially "passing" because the file never existed."""
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    r1, cdna, star_index, whitelist = _write_inputs(tmp_path)
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    star_bam = out_dir / "Aligned.sortedByCoord.out.bam"
    star_bam.write_bytes(b"not a real bam, just proving deletion")
    args = [
        "align", "--r1", r1, "--r2", cdna, "--star-index", star_index,
        "--whitelist", whitelist, "--out-dir", str(out_dir), "--umi-len", "12",
    ]
    result = CliRunner().invoke(cli.main, args)
    assert result.exit_code == 0, result.output
    assert not star_bam.exists()


# ---------------------------------------------------------------------------
# Stale docstring fix
# ---------------------------------------------------------------------------
def test_align_docstring_no_longer_says_unmapped():
    """`extract` now processes ALL reads, not just CellRanger-unmapped ones
    (Task 1.2 hard cutover) -- the align docstring must not claim its INPUT
    is unmapped-only reads (the stale reviewer-flagged phrase). Referring to
    the historical CellRanger-unmapped-only behavior for context is fine;
    claiming align's own input reads are "unmapped" is not."""
    doc = cli.align.__doc__ or ""
    assert "extracted unmapped reads" not in doc.lower()
    assert "align unmapped reads" not in doc.lower()


# ---------------------------------------------------------------------------
# Portable decompressor (--readFilesCommand)
# ---------------------------------------------------------------------------
def _star_tokens_after(cmd, flag):
    """Every token following `flag` up to the next `--option`."""
    out = []
    for tok in cmd[cmd.index(flag) + 1:]:
        if tok.startswith("--"):
            break
        out.append(tok)
    return out


def test_align_gzipped_inputs_use_gzip_dc_not_zcat(tmp_path, monkeypatch):
    """macOS/BSD `zcat` only reads `.Z` ("zcat: can't stat: x.fq.gz.Z"), so
    the decompressor must be `gzip -dc`, as two argv tokens for STAR."""
    calls, *_ = _invoke_align(tmp_path, monkeypatch)
    star_cmd = calls[0]
    assert "zcat" not in star_cmd
    assert _star_tokens_after(star_cmd, "--readFilesCommand") == ["gzip", "-dc"]


def _plain_fastq(path: Path, seq: str) -> str:
    path.write_text(f"@r\n{seq}\n+\n{'I' * len(seq)}\n")
    return str(path)


def test_align_plain_inputs_omit_read_files_command(tmp_path, monkeypatch):
    """Uncompressed FASTQs go to STAR directly; piping them through a
    decompressor would fail. UMI auto-detect must read them too."""
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    _, _, star_index, whitelist = _write_inputs(tmp_path)
    r1 = _plain_fastq(tmp_path / "plain_R1.fq", "A" * 28)
    cdna = _plain_fastq(tmp_path / "plain_cdna.fq", "A" * 90)
    result = CliRunner().invoke(cli.main, [
        "align", "--r1", r1, "--r2", cdna, "--star-index", star_index,
        "--whitelist", whitelist, "--out-dir", str(tmp_path / "out"),
    ])
    assert result.exit_code == 0, result.output
    star_cmd = calls[0]
    assert "--readFilesCommand" not in star_cmd
    assert _flag_value(star_cmd, "--soloUMIlen") == "12"


def test_align_mixed_compression_is_a_named_error(tmp_path, monkeypatch):
    """STAR applies one decompressor to every input, so one gzipped and one
    plain FASTQ cannot work. Say so before STAR starts."""
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    r1, _, star_index, whitelist = _write_inputs(tmp_path)
    cdna = _plain_fastq(tmp_path / "plain_cdna.fq", "A" * 90)
    result = CliRunner().invoke(cli.main, [
        "align", "--r1", r1, "--r2", cdna, "--star-index", star_index,
        "--whitelist", whitelist, "--out-dir", str(tmp_path / "out"),
        "--umi-len", "12",
    ])
    assert result.exit_code != 0
    assert "both be gzipped or both be plain" in result.output
    assert not calls, "STAR must not be started on mixed inputs"


def test_align_unreadable_barcode_fastq_is_a_named_error(tmp_path, monkeypatch):
    """UMI auto-detect on an empty barcode FASTQ used to raise StopIteration."""
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    _, cdna, star_index, whitelist = _write_inputs(tmp_path)
    empty = tmp_path / "empty_R1.fq.gz"
    with gzip.open(empty, "wt"):
        pass
    result = CliRunner().invoke(cli.main, [
        "align", "--r1", str(empty), "--r2", cdna, "--star-index", star_index,
        "--whitelist", whitelist, "--out-dir", str(tmp_path / "out"),
    ])
    assert result.exit_code != 0
    assert "--umi-len" in result.output
    assert result.exception is None or isinstance(result.exception, SystemExit)
