#!/usr/bin/env python3
"""Place the dry-run read plan directly into a BAM, no aligner.

Used by ``adapter_dry_run.sh``. It writes one alignment per planned read at its planned locus: same contigs, same positions, same FLAG 0x10 orientation implied by
``--soloStrand Reverse``, same CB/UB tags, same read names.

What it proves and what it does not
-----------------------------------
It exercises everything downstream of the aligner with real code and exact counts: the EBER
window mask, the low-complexity mask, alignment-strand -> transcript-strand conversion, GTF
gene assignment (BART vs BALF, the corrected latency names), the two rescue contigs, the
>=2-read floor, and float threshold keys.

It proves **nothing about the aligner**. Read placement is asserted, not discovered, so
"0 host reads on an EBV contig" is true by construction here, and a real aligner places the
plan's terminal reads differently (V01555_TRJUNC duplicates both ends of V01555.2, so those
reads multimap). ``tier1_run.sh`` is the test that runs STAR and the packaged pipeline.
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pysam

logger = logging.getLogger(__name__)

SMOKE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SMOKE_DIR))

import dryrun_reads as gen  # noqa: E402

CONTIG_LENGTHS: Dict[str, int] = {
    "chr14": 107_043_718,
    "V01555.2": 172_281,
    "EBV_DEL": 11_831,
    "V01555_TRJUNC": 7_881,
}


def alignment_is_reverse(transcript_strand: str) -> bool:
    """Under ``--soloStrand Reverse`` a ``+`` transcript aligns to the minus strand."""
    return transcript_strand == "+"


def build(out_bam: Path, host_starts: List[int]) -> Tuple[int, Dict[str, int]]:
    """Write the synthetic BAM. Returns (n_records, per-contig counts)."""
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": ln} for name, ln in CONTIG_LENGTHS.items()],
        "PG": [{"ID": "adapter_dry_run", "PN": "examples.smoke.dryrun_make_bam", "VN": "1"}],
    }
    hdr = pysam.AlignmentHeader.from_dict(header)
    ref_id = {name: i for i, name in enumerate(CONTIG_LENGTHS)}

    records: List[pysam.AlignedSegment] = []
    per_contig: Dict[str, int] = {}
    seq = "A" * gen.READ_LEN
    qual = pysam.qualitystring_to_array("I" * gen.READ_LEN)

    def add(name: str, contig: str, start_1b: int, reverse: bool, cb: str, ub: str) -> None:
        rec = pysam.AlignedSegment(hdr)
        rec.query_name = name
        rec.flag = 16 if reverse else 0
        rec.reference_id = ref_id[contig]
        rec.reference_start = start_1b - 1
        rec.mapping_quality = 255
        rec.cigar = [(0, gen.READ_LEN)]
        rec.query_sequence = seq
        rec.query_qualities = qual
        rec.set_tag("NH", 1, value_type="i")
        rec.set_tag("CB", cb, value_type="Z")
        rec.set_tag("UB", ub, value_type="Z")
        records.append(rec)
        per_contig[contig] = per_contig.get(contig, 0) + 1

    for idx, mol in enumerate(gen.build_molecules()):
        rev = alignment_is_reverse(mol.transcript_strand)
        for rep in range(mol.n_reads):
            name = (f"{mol.read_class}|{mol.contig}|{mol.start_1b}|"
                    f"{mol.transcript_strand}|{idx}_{rep}")
            add(name, mol.contig, mol.start_1b, rev, mol.barcode, mol.umi)

    alloc = gen.UmiAllocator()
    for i, start in enumerate(host_starts):
        barcode = gen.BARCODES[i % len(gen.BARCODES)]
        umi = alloc.next_for(barcode)
        for rep in range(2):
            add(f"host_igh|chr14|{start}|+|{i}_{rep}", "chr14", start, bool(rep), barcode, umi)

    records.sort(key=lambda r: (r.reference_id, r.reference_start))
    out_bam.parent.mkdir(parents=True, exist_ok=True)
    with pysam.AlignmentFile(str(out_bam), "wb", header=hdr) as out:
        for rec in records:
            out.write(rec)
    pysam.index(str(out_bam))
    return len(records), per_contig


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--align-dir", type=Path, required=True,
                    help="written as if it were STAR's --outFileNamePrefix directory")
    ap.add_argument("--host-fa", type=Path, default=None,
                    help="hg38 chr14; only used to pick IGH start coordinates. Omit to use "
                         "evenly spaced placeholder starts inside the IGH window.")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    try:
        if args.host_fa is not None:
            chr14 = gen.read_fasta(args.host_fa)["chr14"]
            host_starts = gen.pick_igh_windows(chr14, 50)
        else:
            lo, hi = gen.IGH_WINDOW
            host_starts = gen._spread(lo, hi - gen.READ_LEN, 50)
        n, per_contig = build(args.align_dir / "Aligned.sortedByCoord.out.bam", host_starts)
    except (FileNotFoundError, OSError, KeyError, ValueError) as exc:
        logger.error("dry-run BAM construction failed: %s", exc)
        return 1

    # STAR would emit SJ.out.tab. Every synthetic read is contiguous, and the TR fusion cannot
    # be a junction at all (acceptor 58 precedes donor 166,916), so the file is empty.
    (args.align_dir / "SJ.out.tab").write_text("")
    (args.align_dir / "Log.final.out").write_text(
        f"                          Number of input reads |\t{n}\n"
        f"                   Uniquely mapped reads number |\t{n}\n"
    )
    logger.info("wrote %d records: %s", n, dict(sorted(per_contig.items())))
    return 0


if __name__ == "__main__":
    sys.exit(main())
