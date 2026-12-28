"""Tier-1 smoke test under pytest (``examples/smoke/tier1_run.sh``).

Split in two:

* **Always runs** -- unit tests of the fixture generator and of the assertion script. They
  pin the properties the end-to-end run depends on: every planted read sits inside an exon of
  the gene it is named for, in BOTH shipped reference frames; barcodes and UMIs cannot be
  merged by 1-mismatch correction; the library carries enough strand-informative reads for
  the builder to engage its strand filter; and the assertion script fails on a bad run.

* **Requires STAR** -- the real alignment through ``rebveal build-index`` and ``rebveal run``.
  Skipped unless ``STAR`` and ``samtools`` are on ``PATH`` and ``REBVEAL_SMOKE_HOST_FA`` points
  at an hg38 chr14 FASTA:

      export REBVEAL_SMOKE_HOST_FA=/path/to/chr14.fa
      pytest tests/test_smoke_tier1.py

  Nothing is downloaded automatically and nothing is committed.
"""
from __future__ import annotations

import gzip
import importlib.util
import itertools
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

SMOKE = REPO_ROOT / "examples" / "smoke"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, SMOKE / f"{name}.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


fx = _load("tier1_fixture")
checks = _load("tier1_assert")

FRAME_NAMES = sorted(fx.FRAMES)


def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


@pytest.fixture()
def fake_chr14(tmp_path, monkeypatch) -> Path:
    """A small stand-in for hg38 chr14, with the IGH window moved to fit inside it."""
    monkeypatch.setattr(fx, "IGH_WINDOW", (1_001, 399_000))
    seq = "".join("ACGT"[(i * i + i // 7 + i // 3) % 4] for i in range(400_000))
    path = tmp_path / "chr14.fa"
    path.write_text(">chr14\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    return path


# --------------------------------------------------------------------------- #
# Fixture generator -- no STAR
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("frame_name", FRAME_NAMES)
def test_every_planted_locus_is_inside_its_gene(frame_name: str) -> None:
    """A window outside its exon makes the truth table wrong, not the pipeline."""
    frame = fx.FRAMES[frame_name]
    exons = fx.gtf_exons(frame.gtf)
    assert exons, f"no exon rows parsed from {frame.gtf}"
    for locus in frame.loci:
        assert locus.contig in frame.ebv_contigs
        fx._check_locus(locus, exons)  # raises ValueError


@pytest.mark.parametrize("frame_name", FRAME_NAMES)
def test_frame_files_ship_in_the_package(frame_name: str) -> None:
    frame = fx.FRAMES[frame_name]
    for path in frame.fastas + (frame.gtf,):
        assert path.is_file(), f"{path} is missing from the package"
    contigs = set()
    for fasta in frame.fastas:
        contigs.update(fx.read_fasta(fasta))
    assert contigs == set(frame.ebv_contigs)


@pytest.mark.parametrize("frame_name", FRAME_NAMES)
def test_frame_resolves_to_its_own_packaged_build(frame_name: str) -> None:
    """`rebveal build-index` picks the GTF from the FASTA's contigs; it must pick this one."""
    from rebveal._reference_set import resolve_reference_set

    frame = fx.FRAMES[frame_name]
    resolved = resolve_reference_set(set(frame.ebv_contigs))
    assert resolved.build == frame_name
    assert Path(resolved.gtf) == frame.gtf


def test_barcodes_and_umis_survive_one_mismatch_correction() -> None:
    barcodes = list(fx.cell_barcodes().values())
    assert len(set(barcodes)) == len(barcodes)
    assert all(len(b) == fx.CB_LEN and set(b) <= set("ACGT") for b in barcodes)
    assert min(_hamming(a, b) for a, b in itertools.combinations(barcodes, 2)) >= 2
    umis = [fx.distinct_oligo(i, fx.UMI_LEN) for i in range(600)]
    assert len(set(umis)) == len(umis)
    assert min(_hamming(a, b) for a, b in itertools.combinations(umis, 2)) >= 2


@pytest.mark.parametrize("frame_name", FRAME_NAMES)
def test_junction_reads_pass_the_builders_block_filter(frame_name: str) -> None:
    """A read whose longest aligned block is under DEFAULT_MIN_M is never counted."""
    from rebveal._build_pickle import DEFAULT_MIN_M

    spliced = [loc for loc in fx.FRAMES[frame_name].loci if loc.spliced]
    assert spliced, "the frame plants no junction-crossing read"
    for locus in spliced:
        lengths = [hi - lo + 1 for lo, hi in locus.blocks]
        assert sum(lengths) == fx.READ_LEN
        assert max(lengths) >= DEFAULT_MIN_M
        assert min(lengths) >= 20, "under the aligner's and the splice scanner's 20 bp anchor"


@pytest.mark.parametrize("frame_name", FRAME_NAMES)
def test_fixture_is_complete_and_self_consistent(frame_name: str, fake_chr14, tmp_path) -> None:
    out = tmp_path / "fixture"
    expected = fx.build_fixture(frame_name, fake_chr14, out)

    assert json.loads((out / "expected.json").read_text()) == expected
    whitelist = (out / "whitelist.txt").read_text().split()
    assert len(whitelist) == expected["n_cells"] == len(set(whitelist))

    matrix = out / "outs" / "filtered_feature_bc_matrix"
    with gzip.open(matrix / "barcodes.tsv.gz", "rt") as fh:
        cells = fh.read().split()
    assert cells == [f"{b}-1" for b in whitelist], "Cell Ranger barcodes carry the -1 suffix"
    with gzip.open(matrix / "matrix.mtx.gz", "rt") as fh:
        header = fh.readlines()[1].split()
    with gzip.open(matrix / "features.tsv.gz", "rt") as fh:
        n_features = len(fh.readlines())
    assert header[:2] == [str(n_features), str(expected["n_cells"])]

    names = []
    with gzip.open(expected["r1"], "rt") as f1, gzip.open(expected["r2"], "rt") as f2:
        for i, (l1, l2) in enumerate(zip(f1, f2)):
            if i % 4 == 0:
                assert l1 == l2, "R1 and R2 must be in the same order"
                names.append(l1[1:].strip())
            elif i % 4 == 1:
                assert len(l1.strip()) == fx.CB_LEN + fx.UMI_LEN
                assert len(l2.strip()) == fx.READ_LEN
    assert sum(n.startswith("ebv:") for n in names) == expected["n_ebv_reads"]
    assert sum(n.startswith("host:") for n in names) == expected["n_host_reads"]

    reference = fx.read_fasta(out / "ebv_reference.fa")
    assert list(reference) == expected["ebv_contigs"]

    planted = sum(sum(cell["molecules"].values()) for cell in expected["planted_cells"].values())
    # + the weak cell, + the 2 single-EBER-molecule cells
    assert expected["n_ebv_reads"] == (planted * fx.READS_PER_MOLECULE + 1
                                       + len(fx.EBER_CELLS) * fx.EBER_CELL_READS)


@pytest.mark.parametrize("frame_name", FRAME_NAMES)
def test_library_can_engage_the_strand_filter(frame_name: str, fake_chr14, tmp_path) -> None:
    """Below the probe's minimum the builder leaves the strand filter off, by design.

    BART reads are then credited to the lytic gene on the opposite strand as well, and the
    exact-count assertions of the end-to-end run could never hold.
    """
    from rebveal._build_pickle import _STRAND_PROBE_MIN_READS

    expected = fx.build_fixture(frame_name, fake_chr14, tmp_path / "fixture")
    # EBNA1 and EBNA3A: uniquely mapping in both frames, no gene on the opposite strand.
    informative = sum(cell["molecules"][gene] for cell in expected["planted_cells"].values()
                      for gene in ("EBNA1", "EBNA3A")) * fx.READS_PER_MOLECULE
    assert informative >= _STRAND_PROBE_MIN_READS


def test_fixture_rejects_a_non_chr14_host(tmp_path) -> None:
    fake = tmp_path / "chr21.fa"
    fake.write_text(">chr21\n" + "ACGT" * 100 + "\n")
    rc = fx.main(["--frame", "nc007605", "--host-fa", str(fake), "--out-dir", str(tmp_path / "o")])
    assert rc == 1, "a non-chr14 decoy must be refused, not silently accepted"


def test_assertions_fail_on_a_run_that_produced_nothing(fake_chr14, tmp_path, capsys) -> None:
    """A gate that cannot fail is worthless: an empty results directory must not pass."""
    fixture = tmp_path / "fixture"
    fx.build_fixture("nc007605", fake_chr14, fixture)
    (tmp_path / "index").mkdir()
    (tmp_path / "results").mkdir()
    rc = checks.main(["--fixture", str(fixture), "--index", str(tmp_path / "index"),
                      "--results", str(tmp_path / "results")])
    out = capsys.readouterr().out
    assert rc == 1
    assert "TIER 1 FAILED" in out and "[FAIL]" in out


def test_driver_refuses_to_start_without_a_host_fasta() -> None:
    proc = subprocess.run(["bash", str(SMOKE / "tier1_run.sh")], capture_output=True, text=True)
    assert proc.returncode == 2
    assert "--host-fa is required" in proc.stderr


# --------------------------------------------------------------------------- #
# Full run -- needs STAR, samtools and a host FASTA
# --------------------------------------------------------------------------- #

HOST_FA = os.environ.get("REBVEAL_SMOKE_HOST_FA", "")
_reason = None
if not shutil.which("STAR") or not shutil.which("samtools"):
    _reason = "STAR and samtools must both be on PATH"
elif not HOST_FA:
    _reason = "set REBVEAL_SMOKE_HOST_FA=/path/to/hg38 chr14.fa to run Tier 1"
elif not Path(HOST_FA).exists():
    _reason = f"REBVEAL_SMOKE_HOST_FA={HOST_FA} does not exist"


@pytest.mark.skipif(_reason is not None, reason=_reason or "")
def test_tier1_end_to_end(tmp_path) -> None:
    """The real thing: `rebveal build-index` + `rebveal run` on both frames, exact counts."""
    work = Path(os.environ.get("REBVEAL_SMOKE_WORK_DIR", tmp_path / "tier1"))
    proc = subprocess.run(
        ["bash", str(SMOKE / "tier1_run.sh"), "--host-fa", HOST_FA, "--work-dir", str(work)],
        capture_output=True, text=True, timeout=3600,
    )
    assert proc.returncode == 0, proc.stdout[-6000:] + proc.stderr[-4000:]
    assert "TIER 1 PASSED (nc007605 rescue)" in proc.stdout
    assert "[FAIL]" not in proc.stdout
