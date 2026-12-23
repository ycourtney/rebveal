"""STARsolo parameters that silently corrupt what rebveal measures.

Both were project non-negotiables that the packaged `align` violated:

**`--soloStrand`.** Was hardcoded `Unstranded` with no override. BART genes
(RPMS1, A73, BARF0) are EXACT antisense overlaps of BALF3/4/5 at 153-161 kb,
so `Unstranded` credits every BART read to the lytic ORF it overlaps --
latency read out as lytic. The corrected substrate runs `Reverse`.

**`--soloMultiMappers`.** Was never passed at all, so STARsolo used `Unique`
and dropped every multimapping read without CB/UB. W-repeat and EBNA-LP reads
carry `NH:i:11` -- they multimap across the 11 BamHI-W repeat copies by
construction -- so the whole EBNA-LP locus read as a clean zero.

Plus `--sjdb-overhang`, which defaulted to 90 while every corrected run used
149, and packaging globs that were flat so the rescued substrate shipped in no
wheel at all.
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

REPO_ROOT = Path(__file__).resolve().parents[1]


def _index(tmp_path, sjdb_overhang: int | None = 149) -> str:
    d = tmp_path / "combined_index"
    d.mkdir(exist_ok=True)
    for f in ("SA", "Genome", "chrName.txt"):
        (d / f).write_text("stub\n")
    if sjdb_overhang is not None:
        (d / "genomeParameters.txt").write_text(
            f"versionGenome\t2.7.4a\nsjdbOverhang\t{sjdb_overhang}\n")
    return str(d)


def _fastqs(tmp_path, read_len: int = 150):
    r1 = tmp_path / "S1_R1.fq.gz"
    cdna = tmp_path / "S1_cdna.fq.gz"
    with gzip.open(r1, "wt") as f:
        f.write("@r\n" + "A" * 28 + "\n+\n" + "I" * 28 + "\n")
    seq = ("ACGT" * (read_len // 4 + 1))[:read_len]
    with gzip.open(cdna, "wt") as f:
        f.write("@r\n" + seq + "\n+\n" + "I" * read_len + "\n")
    return str(r1), str(cdna)


def _fake_run_factory(calls):
    # `**kwargs`, not `check=True`: `align`'s EBV-subset step pipes
    # `samtools view`'s captured stdout into `samtools sort` via `input=`,
    # so this stub is called with `capture_output=`/`input=` too.
    def _fake_run(cmd, **kwargs):
        calls.append(cmd)
        if cmd and cmd[0] == "STAR" and "--outFileNamePrefix" in cmd:
            prefix = Path(cmd[cmd.index("--outFileNamePrefix") + 1])
            prefix.mkdir(parents=True, exist_ok=True)
            solo = prefix / "Solo.out" / "GeneFull_ExonOverIntron" / "raw"
            solo.mkdir(parents=True, exist_ok=True)
            (solo / "barcodes.tsv").write_text("AAAA\n")
            import pysam
            with pysam.AlignmentFile(
                str(prefix / "Aligned.sortedByCoord.out.bam"), "wb",
                header={"HD": {"VN": "1.6"},
                        "SQ": [{"SN": "NC_007605.1", "LN": 171823}]},
            ):
                pass
        return _subprocess.CompletedProcess(cmd, 0, stdout=b"")
    return _fake_run


def _invoke_align(tmp_path, monkeypatch, extra=None, sjdb_overhang=149, read_len=150):
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    r1, cdna = _fastqs(tmp_path, read_len)
    wl = tmp_path / "wl.txt"; wl.write_text("AAAA\n")
    result = CliRunner().invoke(cli.main, [
        "align", "--r1", r1, "--r2", cdna,
        "--star-index", _index(tmp_path, sjdb_overhang),
        "--whitelist", str(wl),
        "--out-dir", str(tmp_path / "out"), "--umi-len", "12",
    ] + (extra or []))
    assert result.exit_code == 0, result.output
    star_cmd = next(c for c in calls if c and c[0] == "STAR")
    return star_cmd, result


def _values_after(cmd, flag):
    """Every value following `flag` up to the next `--flag`."""
    i = cmd.index(flag) + 1
    out = []
    while i < len(cmd) and not str(cmd[i]).startswith("--"):
        out.append(cmd[i])
        i += 1
    return out


# --------------------------------------------------------------------------- #
# --soloStrand
# --------------------------------------------------------------------------- #


def test_solo_strand_defaults_to_reverse(tmp_path, monkeypatch):
    star_cmd, _ = _invoke_align(tmp_path, monkeypatch)
    assert _values_after(star_cmd, "--soloStrand") == ["Reverse"]


def test_solo_strand_is_never_silently_unstranded(tmp_path, monkeypatch):
    star_cmd, _ = _invoke_align(tmp_path, monkeypatch)
    assert "Unstranded" not in star_cmd, (
        "Unstranded credits antisense BART reads to the lytic ORFs they "
        "exactly overlap at 153-161 kb"
    )


def test_solo_strand_is_overridable(tmp_path, monkeypatch):
    star_cmd, result = _invoke_align(
        tmp_path, monkeypatch, ["--solo-strand", "Unstranded"])
    assert _values_after(star_cmd, "--soloStrand") == ["Unstranded"]
    assert "BART" in result.output, "an explicit Unstranded must warn loudly"


def test_solo_strand_rejects_a_bogus_value(tmp_path, monkeypatch):
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory([]))
    r1, cdna = _fastqs(tmp_path)
    wl = tmp_path / "wl.txt"; wl.write_text("AAAA\n")
    result = CliRunner().invoke(cli.main, [
        "align", "--r1", r1, "--r2", cdna, "--star-index", _index(tmp_path),
        "--whitelist", str(wl), "--out-dir", str(tmp_path / "out"),
        "--umi-len", "12", "--solo-strand", "Backwards",
    ])
    assert result.exit_code != 0


# --------------------------------------------------------------------------- #
# --soloMultiMappers
# --------------------------------------------------------------------------- #


def test_solo_multimappers_is_passed_at_all(tmp_path, monkeypatch):
    """It used to be absent entirely, so STARsolo defaulted to Unique and the
    EBNA-LP locus (NH:i:11 across 11 BamHI-W copies) read as zero."""
    star_cmd, _ = _invoke_align(tmp_path, monkeypatch)
    assert "--soloMultiMappers" in star_cmd


def test_solo_multimappers_defaults_to_unique_em(tmp_path, monkeypatch):
    star_cmd, _ = _invoke_align(tmp_path, monkeypatch)
    assert _values_after(star_cmd, "--soloMultiMappers") == ["Unique", "EM"]


def test_solo_multimappers_is_overridable_and_warns_without_em(tmp_path, monkeypatch):
    star_cmd, result = _invoke_align(
        tmp_path, monkeypatch, ["--solo-multimappers", "Unique"])
    assert _values_after(star_cmd, "--soloMultiMappers") == ["Unique"]
    assert "W-repeat" in result.output


def test_multi_value_flags_do_not_corrupt_the_following_flag(tmp_path, monkeypatch):
    """`--soloMultiMappers Unique EM` is the command's only multi-value solo
    flag; make sure splatting it didn't swallow its neighbour."""
    star_cmd, _ = _invoke_align(tmp_path, monkeypatch)
    # `Gene` is emitted alongside the counted feature as a cross-check
    # (see cli.py): LMP2A's 166 kb body swallows EBER under plain
    # GeneFull, and `Gene` is what the Gate-1 template counts.
    assert _values_after(star_cmd, "--soloFeatures") == [
        "Gene", "GeneFull_ExonOverIntron"]
    assert _values_after(star_cmd, "--soloStrand") == ["Reverse"]


def test_hyb_capture_mode_keeps_both_solo_defaults(tmp_path, monkeypatch):
    """`_apply_star_overrides` replaces single-value flags in place; neither
    solo flag may be mangled by the hyb composition."""
    star_cmd, _ = _invoke_align(tmp_path, monkeypatch, ["--capture-mode", "hyb"])
    assert _values_after(star_cmd, "--soloStrand") == ["Reverse"]
    assert _values_after(star_cmd, "--soloMultiMappers") == ["Unique", "EM"]


def test_the_package_ships_no_second_alignment_recipe():
    """`rebveal align` is the only place a STAR command line is built.

    The package used to carry `_extract_align.sh`, a SLURM template nothing
    called. Its STAR filters had drifted from `rebveal align` (it still passed
    `--outFilterScoreMinOverLread 0.1`, which lets short host fragments align
    to EBV) and its header asked for an EBV-only index. A second recipe that
    no test runs is a wrong recipe waiting to be copied.
    """
    pkg = Path(cli.__file__).parent
    assert not (pkg / "_extract_align.sh").exists()
    for script in pkg.rglob("*.sh"):
        code = "\n".join(ln for ln in script.read_text().splitlines()
                         if not ln.lstrip().startswith("#"))
        assert "--genomeDir" not in code, f"{script.name} runs its own STAR alignment"


# --------------------------------------------------------------------------- #
# --sjdbOverhang
# --------------------------------------------------------------------------- #


def test_build_index_sjdb_overhang_defaults_to_149(tmp_path, monkeypatch):
    calls = []

    def fake_run(cmd, check=True, **_kw):
        calls.append(cmd)
        genome_dir = Path(cmd[cmd.index("--genomeDir") + 1])
        genome_dir.mkdir(parents=True, exist_ok=True)
        for f in ("SA", "Genome", "chrName.txt"):
            (genome_dir / f).write_text("stub\n")
        return _subprocess.CompletedProcess(cmd, 0, stdout=b"")

    monkeypatch.setattr(cli.subprocess, "run", fake_run)
    fasta = Path(cli.__file__).parent / "reference" / "NC_007605.fna"
    result = CliRunner().invoke(cli.main, [
        "build-index", "--fasta", str(fasta), "--out", str(tmp_path / "idx"),
    ])
    assert result.exit_code == 0, result.output
    assert _values_after(calls[0], "--sjdbOverhang") == ["149"]


def test_align_warns_when_index_overhang_mismatches_read_length(tmp_path, monkeypatch):
    _, result = _invoke_align(tmp_path, monkeypatch, sjdb_overhang=90, read_len=150)
    assert "sjdbOverhang = 90" in result.output
    assert "--sjdb-overhang 149" in result.output


def test_align_is_quiet_when_the_overhang_matches(tmp_path, monkeypatch):
    _, result = _invoke_align(tmp_path, monkeypatch, sjdb_overhang=149, read_len=150)
    assert "index sjdbOverhang = 149" in result.output
    assert "Rebuild with" not in result.output


def test_align_says_so_when_it_cannot_verify_the_overhang(tmp_path, monkeypatch):
    _, result = _invoke_align(tmp_path, monkeypatch, sjdb_overhang=None)
    assert "could not read sjdbOverhang" in result.output


def test_index_sjdb_overhang_parser(tmp_path):
    d = tmp_path / "idx"
    d.mkdir()
    assert cli._index_sjdb_overhang(d) is None
    (d / "genomeParameters.txt").write_text("versionGenome\t2.7.4a\nsjdbOverhang\t149\n")
    assert cli._index_sjdb_overhang(d) == 149
    (d / "genomeParameters.txt").write_text("sjdbOverhang\tnot-a-number\n")
    assert cli._index_sjdb_overhang(d) is None


# --------------------------------------------------------------------------- #
# Packaging: the rescued substrate must ship in the wheel
# --------------------------------------------------------------------------- #

_REF_DIR = Path(cli.__file__).parent / "reference"
_RESCUE_FILES = (
    "EBV_DEL.fa",
    "V01555_TRJUNC.fa",
    "ebv_rescue.gtf",
    "ebv_junctions.tab",
    "ebv_lowcomplexity_all.bed",
    "genomeParameters.txt",
    "ebv_validate.sh",
    "ebv_harvest.sh",
    "PROVENANCE.md",
)


def _package_data_globs() -> list[str]:
    """The `rebveal = [...]` patterns from `[tool.setuptools.package-data]`.

    Read as text rather than via tomllib, which is 3.11+ while this package
    supports 3.9.
    """
    import re
    text = (REPO_ROOT / "pyproject.toml").read_text()
    block = re.search(
        r"\[tool\.setuptools\.package-data\].*?^rebveal\s*=\s*\[(.*?)\]",
        text, re.S | re.M,
    )
    assert block, "could not find the rebveal package-data list in pyproject.toml"
    return re.findall(r'"([^"]+)"', block.group(1))


@pytest.mark.skipif(not (_REF_DIR / "rescue").is_dir(),
                    reason="rescue reference files not present in this checkout")
@pytest.mark.parametrize("filename", _RESCUE_FILES)
def test_rescue_reference_file_is_covered_by_a_package_data_glob(filename):
    """The globs were FLAT (`reference/*.gtf`), so nothing under
    `reference/rescue/` shipped in any wheel -- and every doc reference to
    those files dangled for anyone who pip-installed. `V01555_TRJUNC = 7,881
    bp` is recorded nowhere else; without it the tier-A 'definitive circular
    episome' calls are not reproducible."""
    target = _REF_DIR / "rescue" / filename
    if not target.exists():
        pytest.skip(f"{filename} not in this checkout")
    pkg_dir = Path(cli.__file__).parent
    matched = any(target in set(pkg_dir.glob(pattern))
                  for pattern in _package_data_globs())
    assert matched, (
        f"reference/rescue/{filename} matches no package-data glob, so it "
        "would not ship in a wheel"
    )


@pytest.mark.skipif(not (_REF_DIR / "rescue").is_dir(),
                    reason="rescue reference files not present in this checkout")
def test_every_reference_file_is_covered_by_a_package_data_glob():
    """Catch-all so the next file added under reference/ can't quietly fall
    out of the wheel either."""
    pkg_dir = Path(cli.__file__).parent
    covered: set = set()
    for pattern in _package_data_globs():
        covered |= set(pkg_dir.glob(pattern))
    on_disk = {p for p in _REF_DIR.rglob("*") if p.is_file()}
    missing = sorted(str(p.relative_to(pkg_dir)) for p in on_disk - covered)
    assert not missing, f"these reference files would not ship in a wheel: {missing}"


@pytest.mark.skipif(not (_REF_DIR / "rescue").is_dir(),
                    reason="rescue reference files not present in this checkout")
@pytest.mark.parametrize("suffix", [".tab", ".txt", ".md", ".fai"])
def test_manifest_in_covers_the_rescued_suffixes(suffix):
    """The sdist path. MANIFEST.in lacked `*.tab` (ebv_junctions.tab) and
    `*.txt` (genomeParameters.txt)."""
    manifest = (REPO_ROOT / "MANIFEST.in").read_text()
    line = next(ln for ln in manifest.splitlines()
                if ln.startswith("recursive-include src/rebveal/reference"))
    assert f"*{suffix}" in line


def test_manifest_in_ships_the_rescue_shell_gates():
    manifest = (REPO_ROOT / "MANIFEST.in").read_text()
    assert "recursive-include src/rebveal *.sh" in manifest


def test_align_does_not_ask_for_a_rebuild_when_the_overhang_exceeds_the_reads(
        tmp_path, monkeypatch):
    """Only an overhang SHORTER than `read_length - 1` costs sensitivity: the
    annotated junction flanks are then shorter than a read crossing them. A
    longer one loses nothing (STAR's own guidance for mixed read lengths is
    `max(ReadLength) - 1`). The first real 3' run aligned 91 bp reads against a
    149 index and was told to rebuild a combined hg38 index for no gain."""
    _, result = _invoke_align(tmp_path, monkeypatch, sjdb_overhang=149, read_len=91)
    assert "index sjdbOverhang = 149" in result.output
    assert "Rebuild with" not in result.output
    assert "Warning: index sjdbOverhang" not in result.output


# --------------------------------------------------------------------------- #
# annotated junctions already in the index
# --------------------------------------------------------------------------- #


def _index_with_ebv_junctions(tmp_path, sjdb_lines: str | None) -> str:
    d = Path(_index(tmp_path))
    (d / "chrName.txt").write_text("chr1\nNC_007605.1\n")
    if sjdb_lines is not None:
        (d / "sjdbList.out.tab").write_text(sjdb_lines)
    return str(d)


def _invoke_align_on(tmp_path, monkeypatch, index: str):
    calls = []
    monkeypatch.setattr(cli.subprocess, "run", _fake_run_factory(calls))
    r1, cdna = _fastqs(tmp_path)
    wl = tmp_path / "wl.txt"; wl.write_text("AAAA\n")
    result = CliRunner().invoke(cli.main, [
        "align", "--r1", r1, "--r2", cdna, "--star-index", index,
        "--whitelist", str(wl), "--out-dir", str(tmp_path / "out"),
        "--umi-len", "12"])
    assert result.exit_code == 0, result.output
    return result


def test_align_reports_ebv_junctions_the_index_already_carries(tmp_path, monkeypatch):
    """`build-index` bakes the EBV GTF's junctions in via `--sjdbGTFfile`. The
    NC_007605 build ships no EXTRA curated list, and align used to describe
    that as "splice-dependent latency calls will rely on a de novo anchor",
    which is false for an index that carries them."""
    index = _index_with_ebv_junctions(
        tmp_path,
        "chr1\t100\t200\t+\n"
        "NC_007605.1\t11480\t11625\t+\n"
        "NC_007605.1\t11658\t14553\t+\n")
    result = _invoke_align_on(tmp_path, monkeypatch, index)
    assert "2 annotated EBV junction(s)" in result.output
    assert "de novo anchor" not in result.output


def test_align_still_warns_when_the_index_carries_no_ebv_junctions(tmp_path, monkeypatch):
    index = _index_with_ebv_junctions(tmp_path, "chr1\t100\t200\t+\n")
    result = _invoke_align_on(tmp_path, monkeypatch, index)
    assert "de novo anchor" in result.output


def test_align_still_warns_when_the_index_has_no_junction_table(tmp_path, monkeypatch):
    index = _index_with_ebv_junctions(tmp_path, None)
    result = _invoke_align_on(tmp_path, monkeypatch, index)
    assert "de novo anchor" in result.output
