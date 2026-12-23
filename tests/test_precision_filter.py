"""Tests for the T3 composition precision filter (`rebveal._precision_filter`).

WHY THIS FILTER EXISTS
----------------------
Measured on the in-silico spike-in ladder (`tools/make_spikein_ladder.py`,
4 samples x 20,000 cells, positives = the EBV profile of a real infected LCL2
cell, negatives = the profile of a real EMPTY DROPLET given a cell-level host
depth), the v10 caller's false-positive rate is 13.96 per 10,000. Expected
biological prevalence is 1-30 EBV+ per 10,000 B cells, so at real prevalence
the false positives match or outnumber the true ones: precision at the
0.1% rung was 28.6%.

The false positives are not bulk ambient. They are a second, compositionally
distinct ambient mode -- late/structural lytic debris from burst cells
(BLLF1, BKRF3, BLRF2, BMRF1, BALF2) with near-zero EBNA-LP / EBNA2 / EBNA1 /
BART. Over the 785 baseline calls the median late-lytic UMI count is 21 in a
false positive and 3 in a true positive, while the median latency count is
7 vs 10. So the discriminating quantity is the RATIO, not any amount.

These tests pin the contract of that ratio rule. The measurements behind it were made on
hybrid-capture and poly-dT libraries from one cohort.
"""
from __future__ import annotations

import csv
import json
import pickle
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional

import rebveal
from rebveal._precision_filter import (
    BART_ORFS,
    LATE_LYTIC_GENES,
    LATENCY_LOCUS_GENES,
    MIN_LATE_LYTIC_GENES_IN_REFERENCE,
    PrecisionFilterConfig,
    apply_precision_filter,
    barcode_composition,
    latency_locus,
    reference_supports_filter,
)

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"


# --------------------------------------------------------------------------- #
# locus collapsing -- HARD CONSTRAINT: BART is ONE gene
# --------------------------------------------------------------------------- #
def test_bart_orfs_collapse_to_a_single_locus():
    """RPMS1/A73/BARF0 are three ORFs on one spliced BART transcript.

    A "N distinct latency transcripts" rule that counted them separately would
    let a barcode carrying nothing but BART-region reads clear a >=2-loci
    requirement on one transcript. That is the exact double-count the packaged
    GTFs were corrected for (7.7% of one library's BART-region molecules).
    """
    assert {latency_locus(g) for g in BART_ORFS} == {"BART"}

    comp = barcode_composition({"RPMS1": 4, "A73": 3, "BARF0": 2})
    assert comp.n_latency_loci == 1
    assert comp.latency_umi == 9


def test_distinct_latency_loci_are_counted_distinctly():
    comp = barcode_composition({"EBNA1": 2, "LMP2A": 1, "BART": 5})
    assert comp.n_latency_loci == 3
    assert comp.latency_umi == 8


def test_ebna_lp_and_ebna3a_are_latency_under_every_gtf_name():
    """Defect D2: the caller's default panel asks for `EBNA-LP_exon`, but the
    corrected GTF names the gene `EBNA-LP_locus`, and `EBNA3A` is in the GTF
    and not in the panel at all. EBNA-LP is the single largest latency
    contributor (16.7% of ambient molecules) and one of the most depleted
    genes in the false-positive source (0.6%), so a composition filter that
    inherited the panel's blind spot would throw away its best signal.
    """
    for name in ("EBNA-LP_locus", "EBNA-LP_exon", "EBNA-LP", "EBNA3A"):
        assert latency_locus(name) is not None, name


def test_eber_is_not_evidence():
    """EBER is a bulk amplicon in most samples and an ambient magnet. It is
    excluded from per-cell evidence by default, so it must not move either
    side of the ratio."""
    a = barcode_composition({"EBNA1": 3, "LMP1": 2, "BLLF1": 1})
    b = barcode_composition({"EBNA1": 3, "LMP1": 2, "BLLF1": 1,
                             "EBER1": 500, "EBER2": 400})
    assert a == b


# --------------------------------------------------------------------------- #
# the rule itself
# --------------------------------------------------------------------------- #
def test_lytic_debris_fails_and_latency_programme_passes():
    cfg = PrecisionFilterConfig()

    # shape of a measured class-A false positive: heavy late/structural,
    # latency present but outnumbered
    debris = barcode_composition({"BLLF1": 12, "BKRF3": 8, "BLRF2": 5,
                                  "BNRF1": 4, "EBNA1": 2, "LMP1": 1})
    assert debris.passes(cfg) is False

    # shape of a measured true positive: latency outnumbers late-lytic ~3:1
    real = barcode_composition({"EBNA1": 4, "LMP2A": 3, "BART": 3,
                                "EBNA-LP_locus": 2, "BLLF1": 2, "BNRF1": 1})
    assert real.passes(cfg) is True


def test_single_locus_evidence_fails_however_deep():
    """Class-B false positives are tiny pure-latency droplets ("EBNA1:3" and
    nothing else). Concentration in ONE locus is what ambient does; a
    transcriptional programme lights up more than one."""
    cfg = PrecisionFilterConfig()
    assert barcode_composition({"EBNA1": 3}).passes(cfg) is False
    assert barcode_composition({"EBNA1": 40}).passes(cfg) is False
    assert barcode_composition({"EBNA1": 3, "LMP2A": 1}).passes(cfg) is True


def test_lytic_programme_exemption_is_off_by_default_and_binds_when_asked():
    """The filter's one honest liability is that a cell driving its own lytic
    switch looks exactly like burst debris. On the real LCL2 run it removes 62
    calls, 29 of them labelled `Lat_III_Lytic`. The exemption keeps those; it
    is off by default because its threshold was picked on the same 44
    false-positive donors it is scored against.
    """
    lytic_cell = {"BZLF1": 5, "BRLF1": 3, "BLLF1": 30, "BNRF1": 20, "EBNA1": 2}
    comp = barcode_composition(lytic_cell)
    assert comp.immediate_early_umi == 8
    assert comp.passes(PrecisionFilterConfig()) is False
    assert comp.passes(PrecisionFilterConfig(lytic_programme_umi=5)) is True
    # and it must not readmit debris: measured, no removed false positive on
    # the ladder carries more than 3 immediate-early UMIs
    debris = barcode_composition({"BZLF1": 2, "BLLF1": 30, "BNRF1": 20, "EBNA1": 2})
    assert debris.passes(PrecisionFilterConfig(lytic_programme_umi=5)) is False


def test_the_amount_floor_still_binds_under_the_lytic_exemption():
    """The exemption waives COMPOSITION, not evidence. If someone has set an
    absolute latency floor they mean it."""
    comp = barcode_composition({"BZLF1": 9, "BLLF1": 30, "EBNA1": 1})
    cfg = PrecisionFilterConfig(lytic_programme_umi=5, min_latency_umi=5)
    assert comp.passes(cfg) is False


def test_amount_floor_is_off_by_default():
    """`min_latency_umi` deletes exactly the 3-5 UMI latency-0/I reservoir
    cells this caller exists to find, so it ships default-off even though it
    is nearly free on the ladder (recall 48.6->47.9%, FPR 2.79->1.02/10k)."""
    assert PrecisionFilterConfig().min_latency_umi == 0
    small = barcode_composition({"EBNA1": 2, "LMP2A": 1})
    assert small.passes(PrecisionFilterConfig()) is True
    assert small.passes(PrecisionFilterConfig(min_latency_umi=5)) is False


# --------------------------------------------------------------------------- #
# degrade safely -- this failure mode has cost this project a cohort before
# --------------------------------------------------------------------------- #
def test_reference_without_late_lytic_genes_disables_the_filter():
    """A targeted-capture panel (TWIST) annotates a handful of latency genes
    and no structural ORFs. There is no lytic side to compare against, so the
    composition question cannot be asked -- and asking it anyway would zero
    the sample. Fail OPEN, and say so."""
    panel_only = ["EBNA1", "EBNA2", "LMP1", "LMP2A", "BART", "BZLF1"]
    supported, reason = reference_supports_filter(panel_only)
    assert supported is False
    assert "late" in reason.lower()


def test_reference_with_one_latency_locus_disables_the_filter():
    supported, reason = reference_supports_filter(
        ["BART", "RPMS1", "A73"] + sorted(LATE_LYTIC_GENES)[:10]
    )
    assert supported is False
    assert "latency" in reason.lower()


def test_whole_genome_reference_supports_the_filter():
    genes = sorted(LATENCY_LOCUS_GENES) + sorted(LATE_LYTIC_GENES)
    supported, reason = reference_supports_filter(genes)
    assert supported is True, reason


def test_min_late_gene_requirement_is_a_named_constant_not_a_magic_number():
    assert MIN_LATE_LYTIC_GENES_IN_REFERENCE >= 2


def test_apply_is_a_no_op_on_an_unsupported_reference():
    called = {("S", "A"), ("S", "B")}
    counts = {("S", "A"): {"EBNA1": 9}, ("S", "B"): {"BART": 9}}
    kept, report = apply_precision_filter(
        called, counts.get, PrecisionFilterConfig(), ["EBNA1", "BART", "BZLF1"]
    )
    assert kept == called
    assert report.applied is False
    assert report.n_removed == 0
    assert report.reason


def test_apply_is_a_no_op_when_disabled():
    genes = sorted(LATENCY_LOCUS_GENES) + sorted(LATE_LYTIC_GENES)
    called = {("S", "A")}
    counts = {("S", "A"): {"BLLF1": 30, "EBNA1": 1}}
    kept, report = apply_precision_filter(
        called, counts.get, PrecisionFilterConfig(enabled=False), genes
    )
    assert kept == called
    assert report.applied is False
    assert report.n_removed == 0


def test_apply_removes_debris_and_reports_per_sample():
    genes = sorted(LATENCY_LOCUS_GENES) + sorted(LATE_LYTIC_GENES)
    counts = {
        ("S1", "good"): {"EBNA1": 4, "LMP2A": 3, "BLLF1": 1},
        ("S1", "debris"): {"BLLF1": 20, "BNRF1": 10, "EBNA1": 2, "LMP1": 1},
        ("S2", "lone"): {"EBNA1": 12},
    }
    kept, report = apply_precision_filter(
        set(counts), counts.get, PrecisionFilterConfig(), genes
    )
    assert kept == {("S1", "good")}
    assert report.applied is True
    assert report.n_examined == 3
    assert report.n_removed == 2
    assert report.per_sample_before == {"S1": 2, "S2": 1}
    assert report.per_sample_after == {"S1": 1, "S2": 0}
    assert report.samples_zeroed == ["S2"]


def test_a_barcode_with_no_ebv_counts_at_all_is_kept():
    """A splice-only or otherwise externally-rescued call may carry no entry
    in the UMI pickle. The filter has nothing to say about it and must not
    silently eat it."""
    genes = sorted(LATENCY_LOCUS_GENES) + sorted(LATE_LYTIC_GENES)
    called = {("S1", "ghost")}
    kept, report = apply_precision_filter(
        called, lambda k: None, PrecisionFilterConfig(), genes
    )
    assert kept == called
    assert report.n_removed == 0
    assert report.n_skipped_no_counts == 1


# --------------------------------------------------------------------------- #
# end-to-end through the real caller
# --------------------------------------------------------------------------- #
_LATENCY_PANEL = ["EBNA1", "LMP1", "LMP2A", "BART"]
_LYTIC_PANEL = ["BZLF1", "BRLF1"]
# Late/structural ORFs. Two jobs: they are the filter's denominator, and there
# have to be at least MIN_LATE_LYTIC_GENES_IN_REFERENCE of them in the
# reference or `reference_supports_filter` (correctly) stands the filter down.
_LATE_SEEDS = ["BLLF1", "BNRF1", "BcLF1", "BALF4", "BXLF2", "BFRF3", "BDLF1"]
_N_BACKGROUND = 200
_N_EMPTY = 400


def _umis(n: int, tag: str) -> Dict[str, int]:
    return {f"U{tag}{i:05d}": 1 for i in range(n)}


def _build_fixture(out_dir: Path) -> Path:
    """One latency-programme cell, one lytic-debris cell, and an ambient soup.

    Both target cells carry the SAME latency total (7 UMIs), so the caller's
    enrichment arm cannot tell them apart -- only composition can. They sit
    below ``COMP_MIN_COUNT`` (2 x 4 panel genes = 8) and are therefore called
    through the combined branch, which is where 90.3% of real calls are made.

    The 400 empty droplets (in the pickle, in ncount.csv, deliberately NOT in
    metadata.csv -- that is what makes a barcode "empty" to this caller) are
    what the ambient null is fitted on. Fitting it on the cells under test is
    forbidden and this fixture must not do it either.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    cells = ["GOOD", "DEBRIS"] + [f"BG{i:03d}" for i in range(_N_BACKGROUND)]
    empties = [f"E{i:04d}" for i in range(_N_EMPTY)]

    inner: Dict[str, Dict[str, Dict[str, int]]] = {}
    # 7 latency UMIs across 4 loci, 1 late-lytic: log2(7.5/1.5) = +2.32,
    # 4 loci -> passes both clauses.
    inner["GOOD"] = {
        "EBNA1": _umis(2, "g1"),
        "LMP1": _umis(2, "g2"),
        "LMP2A": _umis(2, "g3"),
        "BART": _umis(1, "g4"),
        "BLLF1": _umis(1, "g5"),
    }
    # The measured false-positive shape: the same 7 latency UMIs, but all in
    # ONE locus and swamped by late/structural ORFs. log2(7.5/40.5) = -2.43,
    # 1 locus -> fails both clauses.
    inner["DEBRIS"] = {
        "EBNA1": _umis(7, "d1"),
        "BLLF1": _umis(20, "d2"),
        "BNRF1": _umis(12, "d3"),
        "BcLF1": _umis(8, "d4"),
    }
    for bc in cells[2:]:
        inner[bc] = {}
    for i, bc in enumerate(empties):
        soup: Dict[str, Dict[str, int]] = {
            _LATE_SEEDS[i % len(_LATE_SEEDS)]: _umis(1, f"e{i}a")
        }
        if i % 4 == 0:
            soup[_LATENCY_PANEL[(i // 4) % len(_LATENCY_PANEL)]] = _umis(1, f"e{i}b")
        if i % 13 == 0:
            soup[_LYTIC_PANEL[i % len(_LYTIC_PANEL)]] = _umis(1, f"e{i}c")
        inner[bc] = soup

    with open(out_dir / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump({"S1": {0.1: inner}}, f)

    with open(out_dir / "rebveal_ncount.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "nCount_RNA"])
        for bc in cells:
            w.writerow([f"S1_{bc}", 5000])
        for bc in empties:
            w.writerow([f"S1_{bc}", 120])

    with open(out_dir / "rebveal_metadata.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "is_b_cell"])
        for bc in cells:
            w.writerow([f"S1_{bc}", "TRUE"])

    cfg = out_dir / "config.yaml"
    cfg.write_text(
        f'samples:\n  - name: "S1"\noutput_dir: "{out_dir}"\n'
        "pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}\n"
        "latency_genes: [" + ", ".join(_LATENCY_PANEL) + "]\n"
        "lytic_genes: [" + ", ".join(_LYTIC_PANEL) + "]\n"
    )
    return cfg


def _run_caller(cfg: Path, extra: Optional[List[str]] = None) -> Path:
    cmd = [sys.executable, str(_CALL_PY), "--config", str(cfg),
           "--threshold", "0.1"]
    if extra:
        cmd += extra
    r = subprocess.run(cmd, capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-6000:] + r.stderr[-4000:]
    return cfg.parent


def _called(out: Path) -> set:
    with open(out / "positive_cells.csv") as f:
        return {r["barcode"] for r in csv.DictReader(f)}


def test_end_to_end_filter_drops_lytic_debris_and_keeps_the_programme(tmp_path):
    cfg = _build_fixture(tmp_path / "on")
    out = _run_caller(cfg)
    called = _called(out)
    assert "GOOD" in called, "the filter must not eat a real latency programme"
    assert "DEBRIS" not in called, "lytic-burst debris must not survive"

    summary = json.loads((out / "summary.json").read_text())
    pf = summary["precision_filter"]
    assert pf["applied"] is True
    assert pf["n_removed"] >= 1


def test_end_to_end_opt_out_restores_the_baseline_call(tmp_path):
    cfg = _build_fixture(tmp_path / "off")
    out = _run_caller(cfg, ["--no-precision-filter"])
    called = _called(out)
    assert {"GOOD", "DEBRIS"} <= called, (
        "with the filter off the caller must reproduce its old behaviour; "
        "if DEBRIS is not called here the fixture, not the filter, is wrong"
    )
    summary = json.loads((out / "summary.json").read_text())
    assert summary["precision_filter"]["applied"] is False


def test_end_to_end_yaml_can_opt_out(tmp_path):
    """`rebveal call` builds its argv by hand, so the YAML route has to work on
    its own -- that is how --eber-policy became unreachable (defect D6)."""
    cfg = _build_fixture(tmp_path / "yamloff")
    cfg.write_text(cfg.read_text().replace(
        "pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}",
        "pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false, "
        "precision_filter: false}",
    ))
    out = _run_caller(cfg)
    assert {"GOOD", "DEBRIS"} <= _called(out)
    summary = json.loads((out / "summary.json").read_text())
    assert summary["precision_filter"]["applied"] is False


def test_end_to_end_optional_amount_floor_is_reachable(tmp_path):
    """The floor is off by default; when asked for, it has to actually bind and
    be recorded, so a reader of summary.json can see the recall it cost."""
    cfg = _build_fixture(tmp_path / "floor")
    out = _run_caller(cfg, ["--precision-min-latency-umi", "20"])
    # both target cells carry 7 latency UMIs, so a floor of 20 takes both
    assert _called(out) == set()
    summary = json.loads((out / "summary.json").read_text())
    pf = summary["precision_filter"]
    assert pf["config"]["min_latency_umi"] == 20
    assert pf["samples_zeroed"] == ["S1"]


def test_end_to_end_capture_panel_reference_stands_the_filter_down(tmp_path):
    """THE load-bearing safety property, exercised through the real caller and
    not just the unit: a reference with no late/structural ORFs (a TWIST-style
    capture panel) must leave every call alone and record why.

    Built from the same fixture with the late-lytic soup stripped out, so the
    only thing that changed is the reference.
    """
    root = tmp_path / "panel"
    cfg = _build_fixture(root)
    pkl_path = root / "rebveal_cell_genes.pkl"
    with open(pkl_path, "rb") as f:
        data = pickle.load(f)
    inner = data["S1"][0.1]
    for bc, genes in list(inner.items()):
        inner[bc] = {g: u for g, u in genes.items() if g not in _LATE_SEEDS}
    with open(pkl_path, "wb") as f:
        pickle.dump(data, f)

    out = _run_caller(cfg)
    summary = json.loads((out / "summary.json").read_text())
    pf = summary["precision_filter"]
    assert pf["applied"] is False
    assert pf["n_removed"] == 0
    assert "late" in pf["reason"].lower()
    # and it really did leave the calls alone -- DEBRIS is now latency-only in
    # this reference, so the filter would have had an opinion if it had run
    assert summary["n_t3_calls"] > 0


def test_cli_forwards_the_precision_flags():
    """A flag the click wrapper does not list is unreachable from `rebveal call`."""
    from click.testing import CliRunner

    from rebveal.cli import main

    help_text = CliRunner().invoke(main, ["call", "--help"]).output
    assert "--no-precision-filter" in help_text
    assert "--precision-min-latency-umi" in help_text
    assert "--precision-lytic-programme-umi" in help_text


def test_end_to_end_lytic_exemption_rescues_the_debris_shaped_cell(tmp_path):
    """DEBRIS carries no immediate-early evidence, so the exemption must NOT
    rescue it. A second cell with the same lytic-heavy shape PLUS a real IE
    burst must be rescued."""
    root = tmp_path / "ie"
    cfg = _build_fixture(root)
    # add a lytic-programme cell to the existing fixture
    pkl_path = root / "rebveal_cell_genes.pkl"
    with open(pkl_path, "rb") as f:
        data = pickle.load(f)
    data["S1"][0.1]["LYTICCELL"] = {
        "EBNA1": _umis(7, "L1"),
        "BLLF1": _umis(20, "L2"),
        "BNRF1": _umis(12, "L3"),
        "BcLF1": _umis(8, "L4"),
        "BZLF1": _umis(6, "L5"),
    }
    with open(pkl_path, "wb") as f:
        pickle.dump(data, f)
    with open(root / "rebveal_ncount.csv", "a", newline="") as f:
        csv.writer(f).writerow(["S1_LYTICCELL", 5000])
    with open(root / "rebveal_metadata.csv", "a", newline="") as f:
        csv.writer(f).writerow(["S1_LYTICCELL", "TRUE"])

    called_default = _called(_run_caller(cfg))
    assert "LYTICCELL" not in called_default
    assert "DEBRIS" not in called_default

    called_exempt = _called(_run_caller(cfg, ["--precision-lytic-programme-umi", "5"]))
    assert "LYTICCELL" in called_exempt, "a real IE burst must survive"
    assert "DEBRIS" not in called_exempt, "the exemption must not readmit debris"
