#!/usr/bin/env python3
"""Hard-assert the adapter dry run. Exact counts, no tolerances.

Reads the BAM ``dryrun_make_bam.py`` wrote and the pickles the adapter produced from it.
Every check below corresponds to a defect that actually shipped:

===============================  ==============================================================
check                            what it would have caught
===============================  ==============================================================
host reads on EBV contigs == 0   structural here (placement is written); tier1_run.sh tests it
LMP2A / EBNA1 / LMP1 present     the ~114 kb GTF shift (they were labelled BGLF1/BGLF2/BNRF1)
BGLF1 / BGLF2 / BNRF1 absent     the same shift, from the other side
BARF0 present, BALF3/4/5 absent  unstranded counting crediting BARTs to antisense lytic ORFs
LMP2_TRfusion present           the episome marker that only exists as its own contig
TR junction absent from SJ       why it has to be a contig: acceptor 58 precedes donor 166,916
EBV_DEL_region present           the 11,831 bp wild-type region that B95-8 deletes
EBER molecules == 0              EBER as top-weighted evidence when it is a bulk amplicon
singletons dropped at >=2        a sample whose signal was 100% single-read molecules
threshold keys are floats        the adapter bug that resolved every sample to {}
===============================  ==============================================================
"""
from __future__ import annotations

import argparse
import json
import logging
import pickle
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pysam

logger = logging.getLogger(__name__)

TR_DONOR = 166_916  # V01555.2 LMP2A TR-fusion donor; acceptor is 58, i.e. upstream of it


class Failures:
    """Collects every failure so one run reports all of them, not just the first."""

    def __init__(self) -> None:
        self.items: List[str] = []

    def check(self, ok: bool, label: str, detail: str = "") -> None:
        mark = "PASS" if ok else "FAIL"
        line = f"  [{mark}] {label}"
        if detail:
            line += f"  ({detail})"
        print(line)
        if not ok:
            self.items.append(f"{label}{': ' + detail if detail else ''}")

    def equal(self, got, want, label: str) -> None:
        self.check(got == want, label, f"got {got!r}, want {want!r}")


def read_class(query_name: str) -> str:
    """Read names are ``class|contig|start|strand|idx_rep``."""
    return query_name.split("|", 1)[0]


def bam_summary(bam_path: Path, ebv_contigs: List[str]) -> Tuple[Counter, Dict[str, Counter], int]:
    """Per-class contig tallies, plus total primary alignments."""
    per_class: Dict[str, Counter] = defaultdict(Counter)
    contigs = Counter()
    n_primary = 0
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped:
                continue
            if read.is_secondary or read.is_supplementary:
                continue
            n_primary += 1
            name = read.reference_name or "?"
            contigs[name] += 1
            per_class[read_class(read.query_name)][name] += 1
    return contigs, per_class, n_primary


def gene_molecule_counts(pkl_path: Path) -> Tuple[Dict[str, int], List[float]]:
    """``{gene: n_molecules}`` at the lowest threshold key, plus the key list."""
    with pkl_path.open("rb") as fh:
        pkl = pickle.load(fh)
    if not pkl:
        return {}, []
    sample = next(iter(pkl))
    keys = sorted(pkl[sample])
    counts: Counter = Counter()
    for genes in pkl[sample][keys[0]].values():
        for gene, umis in genes.items():
            counts[gene] += len(umis)
    return dict(counts), keys


def sj_rows(path: Path) -> List[List[str]]:
    if not path.exists():
        return []
    return [line.split("\t") for line in path.read_text().splitlines() if line.strip()]


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--dry-run", action="store_true",
                    help="accepted for backward compatibility; this script only ever checks "
                         "the dry run")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    work = args.work_dir
    expected = json.loads((work / "reads" / "expected.json").read_text())
    ebv_contigs = expected["ebv_contigs"]
    host_contig = expected["host_contig"]
    bam = work / "align" / "Aligned.sortedByCoord.out.bam"

    f = Failures()

    print("\n--- alignment ---")
    contigs, per_class, n_primary = bam_summary(bam, ebv_contigs)
    total_reads = sum(expected["reads"].values())
    f.equal(n_primary, total_reads, "every read has exactly one primary alignment")
    for contig, n in sorted(contigs.items()):
        print(f"       {contig:<16} {n:>5}")

    print("\n--- host reads (structural only: placement is written, not discovered) ---")
    host = per_class.get("host_igh", Counter())
    on_ebv = sum(host[c] for c in ebv_contigs)
    f.equal(on_ebv, expected["host_reads_on_ebv"], "IGH-derived host reads on any EBV contig")
    f.equal(host[host_contig], expected["reads"]["host_igh"], f"IGH-derived host reads on {host_contig}")

    print("\n--- viral reads stay on viral contigs ---")
    for cls, contig in (("trfusion", "V01555_TRJUNC"), ("ebvdel", "EBV_DEL")):
        f.equal(per_class.get(cls, Counter())[contig], expected["reads"][cls],
                f"{cls} reads on {contig}")
    for cls in ("latency_LMP2A", "latency_EBNA1", "latency_LMP1", "bart", "eber"):
        got = per_class.get(cls, Counter())["V01555.2"]
        f.equal(got, expected["reads"][cls], f"{cls} reads on V01555.2")
    f.equal(sum(per_class.get(c, Counter())[host_contig] for c in expected["reads"] if c != "host_igh"),
            0, "no viral read lands on the host decoy")

    print("\n--- SJ.out.tab: the TR fusion is structurally invisible to it ---")
    rows = sj_rows(work / "align" / "SJ.out.tab")
    tr_rows = [r for r in rows if r[0] == "V01555_TRJUNC"]
    v_tr_rows = [r for r in rows if r[0] == "V01555.2" and int(r[1]) >= TR_DONOR]
    f.equal(len(tr_rows), 0, "junctions reported on V01555_TRJUNC")
    f.equal(len(v_tr_rows), 0, f"V01555.2 junctions with donor >= {TR_DONOR:,}")
    print(f"       ({len(rows)} junction rows total; the TR fusion is present as 15 molecules "
          f"on its own contig instead)")

    print("\n--- gene assignment, no >=2-read floor ---")
    counts1, keys1 = gene_molecule_counts(work / "smoke_minreads1.pkl")
    f.check(bool(keys1) and all(isinstance(k, float) for k in keys1),
            "threshold keys are floats", f"{keys1}")
    f.equal(keys1, [0.1, 0.2, 0.3, 0.4], "all four THRESHOLD_OPTIONS present")
    for gene, want in sorted(expected["genes_min_reads_1"].items()):
        f.equal(counts1.get(gene, 0), want, f"{gene} molecules")
    for gene in expected["forbidden_genes"]:
        f.equal(counts1.get(gene, 0), 0, f"{gene} molecules (must be zero)")
    f.equal(sorted(counts1), sorted(expected["genes_min_reads_1"]), "gene set exactly as planned")

    print("\n--- >=2-read floor: singletons are UMI error, not molecules ---")
    counts2, _ = gene_molecule_counts(work / "smoke_minreads2.pkl")
    for gene, want in sorted(expected["genes_min_reads_2"].items()):
        f.equal(counts2.get(gene, 0), want, f"{gene} molecules at min_reads=2")
    dropped = counts1.get("BALF2", 0) - counts2.get("BALF2", 0)
    f.equal(dropped, 50, "singleton molecules dropped by the floor")

    print()
    label = "ADAPTER DRY RUN"
    if f.items:
        print(f"=== {label} FAILED ({len(f.items)}) ===")
        for item in f.items:
            print(f"  - {item}")
        return 1
    print(f"=== {label} PASSED ===")
    print("  Latency genes carry their real names, not the ~114 kb shifted ones.")
    print("  BARTs beat their antisense lytic overlaps. Both rescue contigs recover molecules.")
    print("  EBER is masked. The >=2-read floor removes every singleton. Keys are floats.")
    print()
    print("  The BAM came from dryrun_make_bam.py, not STAR. Read placement was written, not")
    print("  discovered, so nothing here tests the aligner or the host decoy.")
    print("  examples/smoke/tier1_run.sh (STAR + hg38 chr14) is the test that does.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
