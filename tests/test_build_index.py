"""Tests for `rebveal build-index`, including the combined host+EBV path.

Phase 1 / Task 1.1: rebveal currently aligns reads to an EBV-only STAR index,
so host-derived reads have nowhere to map except EBV and can mismap onto it
(the bug this phase fixes). The fix is a COMBINED host+EBV index, so host
reads compete for alignment instead of being force-mapped onto the small
EBV genome. `--genomeSAindexNbases` must be sized for the actual combined
genome length (STAR's own formula), not hardcoded at the tiny-genome value
that's correct only for EBV alone.

STAR itself is not installed in this environment (see the 3 pre-existing
STAR-integration test failures under `tests/test_run.py`, `test_annotate.py`,
`test_examples.py` -- all FileNotFoundError on matrix fixtures). So these
tests are aligner-independent: they exercise the FASTA/GTF concatenation
directly and assert on the constructed STAR command by mocking
`subprocess.run` (the same command-construction-under-test approach the
rest of this suite uses for other CLI commands, e.g. `_apply_star_overrides`
in `test_capture_mode.py`), rather than on real STAR output such as
`chrNameLength.txt`.
"""
import math
import pathlib
import subprocess as _subprocess

import pytest
from click.testing import CliRunner

from rebveal import cli

# These tests record the command that would be run; they never execute STAR or
# samtools. The fixture supplies a stand-in for whichever tool is not installed.
pytestmark = pytest.mark.usefixtures("stub_missing_external_tools")

_EBV_FASTA = str(pathlib.Path(cli.__file__).parent / "reference" / "NC_007605.fna")
_EBV_LENGTH = 171823  # NC_007605.1, sequence bp only (no header)


def _fake_run_factory(calls):
    """Record the command, and -- for genomeGenerate -- create the index files.

    `build-index` now verifies SA/Genome/chrName.txt exist before announcing
    success (genomeGenerate can leave a partial directory behind, and every
    later stage then fails with a far less obvious message), so the stub has
    to produce them.
    """
    def _fake_run(cmd, check=True):
        calls.append(cmd)
        if cmd and cmd[0] == "STAR" and "--genomeDir" in cmd:
            genome_dir = pathlib.Path(cmd[cmd.index("--genomeDir") + 1])
            genome_dir.mkdir(parents=True, exist_ok=True)
            for name in ("SA", "Genome", "chrName.txt"):
                (genome_dir / name).write_text("stub\n")
        return _subprocess.CompletedProcess(cmd, 0)
    return _fake_run


def _write_host_fasta(path, header=">chrTEST synthetic host contig", seq="ACGT" * 50):
    path.write_text(f"{header}\n{seq}\n")


def _seq_length(fasta_text: str) -> int:
    return sum(len(line) for line in fasta_text.splitlines() if not line.startswith(">"))


def _expected_sa_index_nbases(genome_length: int) -> int:
    return min(14, math.floor(math.log2(genome_length) / 2 - 1))


# ---------------------------------------------------------------------------
# Solo EBV path (no --host-fasta): must be unchanged from the existing,
# already-correct behavior.
# ---------------------------------------------------------------------------
def test_build_index_solo_ebv_unchanged(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    out = tmp_path / "ebv_index"

    result = CliRunner().invoke(cli.main, [
        "build-index", "--fasta", _EBV_FASTA, "--out", str(out),
    ])
    assert result.exit_code == 0, result.output

    cmd = calls[0]
    assert cmd[cmd.index("--genomeFastaFiles") + 1] == _EBV_FASTA
    # EBV-alone genomeSAindexNbases is a known, real value (not a synthetic
    # test-fixture coincidence): floor(log2(171823)/2 - 1) == 7.
    sa_val = int(cmd[cmd.index("--genomeSAindexNbases") + 1])
    assert sa_val == 7 == _expected_sa_index_nbases(_EBV_LENGTH)


# ---------------------------------------------------------------------------
# Combined host+EBV path.
# ---------------------------------------------------------------------------
def test_build_index_combined_fasta_contains_both_contigs(tmp_path, monkeypatch):
    """--host-fasta produces a single combined FASTA (passed to STAR as
    --genomeFastaFiles) containing BOTH the host contig header and
    NC_007605.1 -- this is the STAR-independent stand-in for asserting
    chrNameLength.txt contains both contigs (STAR isn't runnable here)."""
    host_fasta = tmp_path / "host.fa"
    _write_host_fasta(host_fasta)

    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    out = tmp_path / "combined_index"

    result = CliRunner().invoke(cli.main, [
        "build-index",
        "--fasta", _EBV_FASTA,
        "--host-fasta", str(host_fasta),
        "--out", str(out),
    ])
    assert result.exit_code == 0, result.output

    cmd = calls[0]
    assert "--genomeFastaFiles" in cmd
    combined_fasta_path = cmd[cmd.index("--genomeFastaFiles") + 1]
    combined_text = pathlib.Path(combined_fasta_path).read_text()
    assert ">chrTEST" in combined_text
    assert ">NC_007605.1" in combined_text


def test_build_index_combined_sa_index_nbases_computed_from_actual_length(tmp_path, monkeypatch):
    """The crux: --genomeSAindexNbases must be computed from the REAL
    combined genome length, not hardcoded at the tiny EBV-only value. A
    ~5 Mb synthetic host contig pushes the combined length well past the
    point where the formula yields a value distinctly different from the
    EBV-only 7, proving the combined path recomputes rather than reuses
    the solo value."""
    host_fasta = tmp_path / "host.fa"
    host_seq = "ACGT" * 1_250_000  # 5,000,000 bp synthetic host contig
    _write_host_fasta(host_fasta, seq=host_seq)

    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    out = tmp_path / "combined_index"

    result = CliRunner().invoke(cli.main, [
        "build-index",
        "--fasta", _EBV_FASTA,
        "--host-fasta", str(host_fasta),
        "--out", str(out),
    ])
    assert result.exit_code == 0, result.output

    cmd = calls[0]
    combined_fasta_path = cmd[cmd.index("--genomeFastaFiles") + 1]
    combined_text = pathlib.Path(combined_fasta_path).read_text()
    total_length = _seq_length(combined_text)
    expected_sa = _expected_sa_index_nbases(total_length)

    sa_val = int(cmd[cmd.index("--genomeSAindexNbases") + 1])
    assert sa_val == expected_sa
    assert sa_val != 7  # must not be the stale tiny-genome value


def test_build_index_combined_concatenates_host_gtf(tmp_path, monkeypatch):
    """--host-gtf (with --host-fasta) concatenates host + EBV GTFs so
    downstream annotation covers both contigs."""
    host_fasta = tmp_path / "host.fa"
    _write_host_fasta(host_fasta)
    host_gtf = tmp_path / "host.gtf"
    host_gtf.write_text('chrTEST\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id "HOSTGENE1"\n')

    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    out = tmp_path / "combined_index"

    result = CliRunner().invoke(cli.main, [
        "build-index",
        "--fasta", _EBV_FASTA,
        "--host-fasta", str(host_fasta),
        "--host-gtf", str(host_gtf),
        "--out", str(out),
    ])
    assert result.exit_code == 0, result.output

    cmd = calls[0]
    gtf_path = cmd[cmd.index("--sjdbGTFfile") + 1]
    gtf_text = pathlib.Path(gtf_path).read_text()
    assert 'gene_id "HOSTGENE1"' in gtf_text  # host gene present
    assert 'gene_id "BALF1"' in gtf_text      # EBV gene still present


def test_build_index_combined_without_host_gtf_uses_ebv_gtf_only(tmp_path, monkeypatch):
    """--host-fasta without --host-gtf is valid: the host contig just has
    no gene annotation, EBV annotation is untouched."""
    host_fasta = tmp_path / "host.fa"
    _write_host_fasta(host_fasta)

    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    out = tmp_path / "combined_index"

    result = CliRunner().invoke(cli.main, [
        "build-index",
        "--fasta", _EBV_FASTA,
        "--host-fasta", str(host_fasta),
        "--out", str(out),
    ])
    assert result.exit_code == 0, result.output

    cmd = calls[0]
    gtf_path = cmd[cmd.index("--sjdbGTFfile") + 1]
    gtf_text = pathlib.Path(gtf_path).read_text()
    assert 'gene_id "BALF1"' in gtf_text


def test_build_index_host_gtf_requires_host_fasta(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    host_gtf = tmp_path / "host.gtf"
    host_gtf.write_text('chrTEST\tsrc\tgene\t1\t100\t.\t+\t.\tgene_id "HOSTGENE1"\n')
    out = tmp_path / "idx"

    result = CliRunner().invoke(cli.main, [
        "build-index", "--fasta", _EBV_FASTA, "--host-gtf", str(host_gtf), "--out", str(out),
    ])
    assert result.exit_code != 0
    assert "--host-gtf requires --host-fasta" in result.output
    assert calls == []  # STAR must never be invoked on a rejected config


def test_build_index_help_documents_host_flags():
    result = CliRunner().invoke(cli.main, ["build-index", "--help"])
    assert result.exit_code == 0
    assert "--host-fasta" in result.output
    assert "--host-gtf" in result.output
