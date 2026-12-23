"""The adapter dry run under pytest (``examples/smoke/adapter_dry_run.sh``).

Unit tests of the dry run's read plan, then the dry run itself. They confirm the plan is
internally consistent, that the TR fusion really is V01555.2's tail joined to its head in the
tracked FASTAs, and that the ``--soloStrand Reverse`` convention is applied in the right
direction. Getting that direction backwards is exactly what credits BART reads to lytic ORFs.

No aligner runs here. The real alignment is ``tests/test_smoke_tier1.py``.
"""
from __future__ import annotations

import importlib.util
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


gen = _load("dryrun_reads")


# --------------------------------------------------------------------------- #
# Generator unit tests -- no STAR
# --------------------------------------------------------------------------- #


def test_plan_matches_expected_read_counts() -> None:
    """PLAN and EXPECTED are two statements of the same thing; they must agree."""
    counts = {}
    for mol in gen.build_molecules():
        counts[mol.read_class] = counts.get(mol.read_class, 0) + mol.n_reads
    counts["host_igh"] = gen.EXPECTED["reads"]["host_igh"]
    assert counts == gen.EXPECTED["reads"]
    assert sum(counts.values()) == 460


def test_molecule_counts_match_expected_genes() -> None:
    per_class = {}
    for mol in gen.build_molecules():
        per_class[mol.read_class] = per_class.get(mol.read_class, 0) + 1
    assert per_class["latency_LMP2A"] == gen.EXPECTED["genes_min_reads_1"]["LMP2A"]
    assert per_class["latency_EBNA1"] == gen.EXPECTED["genes_min_reads_1"]["EBNA1"]
    assert per_class["latency_LMP1"] == gen.EXPECTED["genes_min_reads_1"]["LMP1"]
    assert per_class["bart"] == gen.EXPECTED["genes_min_reads_1"]["BART"]
    assert per_class["trfusion"] == gen.EXPECTED["genes_min_reads_1"]["LMP2_TRfusion"]
    assert per_class["ebvdel"] == gen.EXPECTED["genes_min_reads_1"]["EBV_DEL_region"]
    # BALF2 carries both the singletons and the two-read molecules.
    assert per_class["singleton"] + per_class["duplicate"] == \
        gen.EXPECTED["genes_min_reads_1"]["BALF2"]
    assert per_class["duplicate"] == gen.EXPECTED["genes_min_reads_2"]["BALF2"]
    assert per_class["singleton"] == 50


def test_umis_are_unique_within_a_barcode() -> None:
    seen = set()
    for mol in gen.build_molecules():
        key = (mol.barcode, mol.umi)
        assert key not in seen, f"duplicate molecule {key}"
        seen.add(key)


def test_tr_fusion_is_real_in_the_tracked_fastas() -> None:
    """If this drifts, the TR reads silently become ordinary V01555.2 reads."""
    seqs = {}
    for path in (gen.V01555_FA, gen.EBV_DEL_FA, gen.TRJUNC_FA):
        seqs.update(gen.read_fasta(path))
    gen.verify_trjunc_fusion(seqs)  # raises on mismatch
    assert len(seqs["V01555_TRJUNC"]) == 7_881
    assert len(seqs["EBV_DEL"]) == 11_831


def test_trfusion_reads_actually_span_the_junction() -> None:
    """A read wholly inside either half multimaps back onto V01555.2 and proves nothing."""
    for mol in gen.build_molecules():
        if mol.read_class != "trfusion":
            continue
        left = gen.TRJUNC_FUSION_POS - mol.start_1b + 1
        right = mol.start_1b + gen.READ_LEN - 1 - gen.TRJUNC_FUSION_POS
        assert left >= 25, f"only {left} bp before the fusion at {mol.start_1b}"
        assert right >= 25, f"only {right} bp after the fusion at {mol.start_1b}"


def test_reverse_strand_convention_is_applied() -> None:
    """R2 is antisense to the mRNA, so a '+' transcript yields the reverse complement."""
    plus_strand_genomic = "ACGTACGTAC"
    assert gen.cdna_read(plus_strand_genomic, "+") == gen.revcomp(plus_strand_genomic)
    assert gen.cdna_read(plus_strand_genomic, "-") == plus_strand_genomic
    with pytest.raises(ValueError):
        gen.cdna_read(plus_strand_genomic, ".")


def test_bart_reads_avoid_the_a73_exon_and_the_lowcomplexity_mask() -> None:
    """The BART window has to resolve to BARF0 alone for the assertion to be exact."""
    bed = REPO_ROOT / "src" / "rebveal" / "reference" / "rescue" / "ebv_lowcomplexity_all.bed"
    masked = []
    for line in bed.read_text().splitlines():
        parts = line.split("\t")
        if len(parts) >= 3:
            masked.append((parts[0], int(parts[1]) + 1, int(parts[2])))
    for mol in gen.build_molecules():
        if mol.read_class == "bart":
            assert not (160_239 <= mol.start_1b <= 160_323), "read start falls in an A73 exon"
        # The filter drops a read only when its ENTIRE footprint is masked
        # (`_read_entirely_masked`), NOT when it merely starts inside a masked
        # span. Asserting the stricter rule made this fail as soon as
        # V01555_TRJUNC got its projected mask, and would have forced the
        # trfusion window off the fusion it exists to span -- for a drop that
        # does not happen.
        for contig, lo, hi in masked:
            if contig != mol.contig:
                continue
            read_end = mol.start_1b + gen.READ_LEN - 1
            assert not (lo <= mol.start_1b and read_end <= hi), (
                f"{mol.read_class} read {mol.contig}:{mol.start_1b}-{read_end} lies "
                f"WHOLLY inside the low-complexity mask and would be dropped"
            )


def test_host_decoy_is_chr14() -> None:
    """chr14 carries IGH; a quiet chromosome would pass while the pipeline was broken."""
    assert gen.EXPECTED["host_contig"] == "chr14"
    assert gen.EXPECTED["host_reads_on_ebv"] == 0
    lo, hi = gen.IGH_WINDOW
    assert hi - lo > 1_000_000, "the IGH window looks wrong"


def test_generator_rejects_a_non_chr14_host(tmp_path) -> None:
    fake = tmp_path / "chr21.fa"
    fake.write_text(">chr21\n" + "ACGT" * 100 + "\n")
    rc = gen.main(["--host-fa", str(fake), "--out-dir", str(tmp_path / "out")])
    assert rc == 1, "a non-chr14 decoy must be refused, not silently accepted"


def test_adapter_dry_run_end_to_end(tmp_path) -> None:
    """The whole chain minus the aligner: BAM -> extract -> adapt -> exact counts.

    Read placement is written rather than discovered here, so this says nothing about STAR
    or the host decoy. It does cover the EBER and low-complexity masks, the strand
    conversion, GTF gene assignment, both rescue contigs, the >=2-read floor and float keys.
    """
    proc = subprocess.run(
        ["bash", str(SMOKE / "adapter_dry_run.sh"), "--work-dir", str(tmp_path / "dry")],
        capture_output=True, text=True, timeout=600,
    )
    assert "ADAPTER DRY RUN PASSED" in proc.stdout, proc.stdout[-6000:] + proc.stderr[-2000:]
    assert proc.returncode == 0
    assert "[FAIL]" not in proc.stdout


def test_no_star_flag_still_reaches_the_dry_run(tmp_path) -> None:
    """`tier1_run.sh --no-star` was the documented spelling; it must keep working."""
    proc = subprocess.run(
        ["bash", str(SMOKE / "tier1_run.sh"), "--no-star", "--work-dir", str(tmp_path / "dry")],
        capture_output=True, text=True, timeout=600,
    )
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-2000:]
    assert "ADAPTER DRY RUN PASSED" in proc.stdout
