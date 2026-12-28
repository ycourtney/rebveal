#!/usr/bin/env python3
"""Hard-assert a Tier-1 end-to-end run. Exact counts, no tolerances.

Reads the truth table ``tier1_fixture.py`` wrote (``expected.json``) and the output directory
``rebveal run`` produced, and checks every layer in turn, so a failure names the stage that
broke instead of just "wrong answer":

    index       the STAR index holds chr14 plus the frame's EBV contigs
    alignment   every planted EBV read is in ebv_only.bam at its planted locus, under its
                planted cell barcode; NO host read is on an EBV contig; nothing is unmapped
    counting    the count pickle holds exactly the planted molecules per gene per cell, the
                strand filter engaged, and no antisense lytic gene picked up a BART read
    splicing    the junction-crossing reads are reported as canonical splices
    calling     the answer file calls the planted cells, and only them
"""
from __future__ import annotations

import argparse
import csv
import json
import pickle
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional

READS_PER_MOLECULE_KEY = "reads_per_molecule"


class Checker:
    """Collects pass/fail lines so one run reports every broken layer, not just the first."""

    def __init__(self) -> None:
        self.failures: List[str] = []

    def check(self, ok: bool, label: str, detail: str = "") -> bool:
        """Record one assertion and print it."""
        print(f"  [{'PASS' if ok else 'FAIL'}] {label}{('  (' + detail + ')') if detail else ''}")
        if not ok:
            self.failures.append(f"{label} -- {detail}" if detail else label)
        return ok

    def equal(self, got: object, want: object, label: str) -> bool:
        """Record an exact-equality assertion."""
        return self.check(got == want, label, f"got {got!r}, want {want!r}")


def _final_log_counts(path: Path) -> Dict[str, int]:
    """Integer fields of STAR's ``Log.final.out``, keyed by their label."""
    out: Dict[str, int] = {}
    for line in path.read_text().splitlines():
        if "|" not in line:
            continue
        key, value = (part.strip() for part in line.split("|", 1))
        if value.isdigit():
            out[key] = int(value)
    return out


def check_index(c: Checker, index: Path, expected: dict) -> None:
    """The index `rebveal build-index` wrote carries the host decoy and the frame."""
    print("\n--- index (rebveal build-index) ---")
    names_file = index / "chrName.txt"
    if not c.check(names_file.is_file(), "index/chrName.txt exists"):
        return
    names = names_file.read_text().split()
    c.equal(sorted(names), sorted([expected["host_contig"]] + expected["ebv_contigs"]),
            "index contigs are the host decoy plus this frame's EBV contigs")


def check_alignment(c: Checker, star_dir: Path, expected: dict) -> None:
    """Read placement, discovered by the aligner and compared with the plan."""
    import pysam

    print("\n--- alignment (rebveal extract + rebveal align) ---")
    bam_path = star_dir / "ebv_only.bam"
    if not c.check(bam_path.is_file(), "ebv_only.bam exists"):
        return
    label_of = {cell["barcode"]: label for label, cell in expected["planted_cells"].items()}
    label_of[expected["weak_cell"]["barcode"]] = expected["weak_cell"]["label"]
    for cell in expected.get("eber_cells", []):
        label_of[cell["barcode"]] = cell["label"]

    seen: Dict[str, set] = defaultdict(set)
    host_on_ebv = wrong_barcode = off_contig = 0
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            cls, label, _gene, contig, start = read.query_name.split(":")[:5]
            if read.reference_name not in expected["ebv_contigs"]:
                off_contig += 1
            if cls != "ebv":
                host_on_ebv += 1
                continue
            cb = read.get_tag("CB") if read.has_tag("CB") else None
            if label_of.get(cb) != label:
                wrong_barcode += 1
            if read.reference_name == contig and read.reference_start + 1 == int(start):
                seen[read.query_name].add("planted_locus")
            seen[read.query_name].add("any")

    c.equal(host_on_ebv, 0, "host (IGH) reads aligned to an EBV contig")
    c.equal(off_contig, 0, "records in ebv_only.bam that are not on an EBV contig")
    c.equal(len(seen), expected["n_ebv_reads"], "planted EBV reads present in ebv_only.bam")
    c.equal(sum(1 for hits in seen.values() if "planted_locus" in hits), expected["n_ebv_reads"],
            "EBV reads with an alignment at their planted contig and position")
    c.equal(wrong_barcode, 0, "EBV reads carrying a corrected barcode (CB) other than their cell's")

    log = star_dir / "Log.final.out"
    if c.check(log.is_file(), "STAR Log.final.out exists"):
        counts = _final_log_counts(log)
        total = expected["n_ebv_reads"] + expected["n_host_reads"]
        c.equal(counts.get("Number of input reads"), total, "reads STAR was given")
        mapped = (counts.get("Uniquely mapped reads number", 0)
                  + counts.get("Number of reads mapped to multiple loci", 0))
        c.equal(mapped, total, "reads STAR mapped (every read is cut from the reference)")

    solo = star_dir / "Solo.out" / "GeneFull_ExonOverIntron" / "raw"
    if c.check((solo / "matrix.mtx").is_file(), "STARsolo GeneFull_ExonOverIntron matrix exists"):
        genes = [ln.split("\t")[1] for ln in (solo / "features.tsv").read_text().splitlines()]
        cells = (solo / "barcodes.tsv").read_text().split()
        got: Dict[str, Dict[str, int]] = defaultdict(dict)
        for line in (solo / "matrix.mtx").read_text().splitlines()[3:]:
            row, col, value = line.split()[:3]
            got[cells[int(col) - 1]][genes[int(row) - 1]] = int(float(value))
        # Genes with one unambiguous locus only: STARsolo's unique matrix drops a read that
        # is multi-gene (LMP2A/LMP2B share exons) by design, which is not what this checks.
        for label, cell in expected["planted_cells"].items():
            for gene in ("EBNA1", "EBNA3A", "BART"):
                c.equal(got[cell["barcode"]].get(gene, 0), cell["molecules"][gene],
                        f"STARsolo UMI count, {label} {gene}")


def check_counts(c: Checker, results: Path, expected: dict) -> None:
    """The count pickle `rebveal run` built from the BAM."""
    print("\n--- counting (build stage) ---")
    pkl_path = results / "rebveal_cell_genes.pkl"
    if not c.check(pkl_path.is_file(), "rebveal_cell_genes.pkl exists"):
        return
    with pkl_path.open("rb") as fh:
        pkl = pickle.load(fh)
    sample = expected["sample"]
    if not c.check(sample in pkl, f"sample {sample!r} is in the pickle", f"keys {list(pkl)}"):
        return
    c.check(all(isinstance(k, float) for k in pkl[sample]), "threshold keys are floats",
            str(list(pkl[sample])))
    cells = pkl[sample][min(pkl[sample])]

    def molecules(barcode: str) -> Dict[str, int]:
        return {gene: len(umis) for gene, umis in cells.get(barcode, {}).items()}

    for label, cell in expected["planted_cells"].items():
        want = dict(cell["molecules"])
        for mirror, source in expected["co_assigned_genes"].items():
            if source in want:
                want[mirror] = want[source]
        c.equal(molecules(cell["barcode"]), want, f"molecules per gene, {label}")
    weak = expected["weak_cell"]
    c.equal(molecules(weak["barcode"]), {weak["gene"]: 1}, "molecules per gene, the weak cell")

    for cell in expected.get("eber_cells", []):
        c.equal(cells.get(cell["barcode"], {}), {cell["gene"]: {cell["umi"]: cell["reads"]}},
                f"UMI and read count of the single EBER molecule, {cell['label']}")

    known = {cell["barcode"] for cell in expected["planted_cells"].values()} | {weak["barcode"]}
    known |= {cell["barcode"] for cell in expected.get("eber_cells", [])}
    c.equal(sorted(set(cells) - known), [], "barcodes with EBV molecules that were planted none")
    antisense = Counter(gene for genes in cells.values() for gene in genes
                        if gene in expected["antisense_genes"])
    c.equal(dict(antisense), {}, "BART reads credited to an antisense lytic gene")

    sidecar = results / "rebveal_cell_genes.pkl.reference.json"
    if c.check(sidecar.is_file(), "reference sidecar exists"):
        ref = json.loads(sidecar.read_text())
        c.equal(ref.get("build"), expected["frame"], "reference build resolved from the BAM")
        lib = (ref.get("libraries") or {}).get(sample, {})
        c.equal(lib.get("strand_filter"), "antisense",
                "strand filter engaged (10x 5' reads are antisense to the mRNA)")
        c.equal(lib.get("n_dropped_no_gene"), 0, "EBV reads that matched no annotated gene")


def check_splicing(c: Checker, results: Path, expected: dict) -> None:
    """The junction-crossing BART reads, as the splice scanner reports them."""
    print("\n--- splicing (splice-scan stage) ---")
    path = results / "splice" / "splice_scanner.csv"
    if not c.check(path.is_file(), "splice/splice_scanner.csv exists"):
        return
    with path.open() as fh:
        rows = {row["barcode"]: row for row in csv.DictReader(fh)}
    per_molecule = expected[READS_PER_MOLECULE_KEY]
    for label, cell in expected["planted_cells"].items():
        row = rows.get(cell["barcode"], {})
        c.equal(int(row.get("canonical_spliced", 0)), cell["spliced_molecules"] * per_molecule,
                f"canonical spliced reads, {label}")
        c.equal(int(row.get("noncanonical_spliced", 0)), 0, f"non-canonical spliced reads, {label}")


def _answer_rows(path: Path) -> List[Dict[str, str]]:
    """Rows of ``ebv_positive_cells.csv`` below its ``#`` header block."""
    with path.open() as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def check_calls(c: Checker, results: Path, expected: dict, version: Optional[str]) -> None:
    """The answer file and the run summary."""
    print("\n--- calling (annotate + call stages) ---")
    answer = results / "ebv_positive_cells.csv"
    if c.check(answer.is_file(), "ebv_positive_cells.csv exists"):
        by_barcode = {row["barcode"]: row for row in _answer_rows(answer)}
        planted = {cell["barcode"]: label for label, cell in expected["planted_cells"].items()}
        for barcode, label in planted.items():
            c.equal(by_barcode.get(barcode, {}).get("call"), "high", f"call for {label}")
        weak = expected["weak_cell"]["barcode"]
        c.check(weak in by_barcode and by_barcode[weak]["call"] != "high",
                "the single-read cell is reported as evidence, not as a positive",
                f"call={by_barcode.get(weak, {}).get('call')!r}")
        for cell in expected.get("eber_cells", []):
            c.equal(by_barcode.get(cell["barcode"], {}).get("call"), cell["call"],
                    f"call for {cell['label']} (1 EBER molecule, UMI {cell['umi']})")
        high = sorted(b for b, row in by_barcode.items() if row["call"] == "high")
        c.equal(high, sorted(planted), "barcodes called high are exactly the planted cells")
        c.equal(sorted(set(by_barcode) & set(expected["negative_barcodes"])), [],
                "EBV-free cells listed in the answer file")

    summary_path = results / "summary.json"
    if c.check(summary_path.is_file(), "summary.json exists"):
        summary = json.loads(summary_path.read_text())
        c.equal(summary.get("n_calls"), len(expected["planted_cells"]), "summary.json n_calls")
        c.equal(summary.get("n_eber_candidates"),
                sum(1 for cell in expected.get("eber_cells", [])
                    if cell["call"] == "eber_candidate"),
                "summary.json n_eber_candidates")
        c.equal(summary.get("n_b_cells"), expected["n_b_cells"], "summary.json n_b_cells")
        c.equal(summary.get("n_nonb_cells"), expected["n_cells"] - expected["n_b_cells"],
                "summary.json n_nonb_cells")
        c.equal(summary.get("t_cell_fp"), 0, "summary.json t_cell_fp")
        if version:
            c.equal(summary.get("rebveal_version"), version, "summary.json rebveal_version")

    diag = results / "rebveal_diagnostics.json"
    if c.check(diag.is_file(), "rebveal_diagnostics.json exists"):
        data = json.loads(diag.read_text())
        c.check("error" not in data, "diagnostics were written without an error",
                str(data.get("error", "")))


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fixture", type=Path, required=True, help="tier1_fixture.py --out-dir")
    ap.add_argument("--index", type=Path, required=True, help="rebveal build-index --out")
    ap.add_argument("--results", type=Path, required=True, help="study.yaml output_dir")
    args = ap.parse_args(argv)

    try:
        expected = json.loads((args.fixture / "expected.json").read_text())
    except (OSError, ValueError) as exc:
        print(f"cannot read {args.fixture / 'expected.json'}: {exc}", file=sys.stderr)
        return 2
    try:
        from rebveal import __version__ as version
    except ImportError:
        version = None

    c = Checker()
    print(f"=== Tier 1 assertions: frame {expected['frame']} ===")
    check_index(c, args.index, expected)
    check_alignment(c, args.results / expected["sample"] / "star", expected)
    check_counts(c, args.results, expected)
    check_splicing(c, args.results, expected)
    check_calls(c, args.results, expected, version)

    if c.failures:
        print(f"\n=== TIER 1 FAILED, frame {expected['frame']} ({len(c.failures)}) ===")
        for failure in c.failures:
            print(f"  - {failure}")
        return 1
    print(f"\n=== TIER 1 PASSED, frame {expected['frame']} ===")
    return 0


if __name__ == "__main__":
    sys.exit(main())
