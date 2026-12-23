#!/usr/bin/env python3
"""The read plan for the adapter dry run (``adapter_dry_run.sh``).

``PLAN`` and ``EXPECTED`` are what the dry run places into a BAM and asserts. Run as a script
it can also write the same plan as a FASTQ pair; the real alignment test does not use that,
it has its own fixture (``tier1_fixture.py``).

No sequencing data ships with rebveal. This script *derives* ~460 reads from files already in
the repo (``src/rebveal/reference/V01555.2.fna``, ``reference/rescue/EBV_DEL.fa``,
``reference/rescue/V01555_TRJUNC.fa``) plus a host chromosome the user supplies, and writes a
10x-style R1/R2 pair. Every read is an exact substring of a reference, so alignment is
deterministic and the expected counts are exact.

Host decoy = **chr14, specifically**. chr14 carries the IGH locus, and IGH is where the
EBNA2 host-mismapping artifact came from. A host decoy made of some quiet chromosome would
pass while the pipeline was still broken.

Read composition (460 reads / 100 molecules of host + 335 viral molecules):

===================  =====  ==============  ===============================================
class                reads  molecules       property under test
===================  =====  ==============  ===============================================
latency               100   50 (x2 reads)   LMP2A/EBNA1/LMP1 recovered under the RIGHT names
                                            (a corrupted GTF once called them BGLF1/BGLF2/BNRF1)
bart                   50   25 (x2 reads)   antisense over BALF3/4/5 -> BART under
                                            --soloStrand Reverse, never lytic BALF
trfusion               30   15 (x2 reads)   land on V01555_TRJUNC; the junction is absent
                                            from SJ.out.tab (acceptor precedes donor)
ebvdel                 30   15 (x2 reads)   land on EBV_DEL, the 11,831 bp B95-8 deletion
host_igh              100   50 (x2 reads)   map to chr14, ZERO to any EBV contig
eber                   50   25 (x2 reads)   inside 6,629-7,128; masked, zero molecules
singleton              50   50 (x1 read)    dropped by the >=2-read floor
duplicate              50   25 (x2 reads)   survive the floor
===================  =====  ==============  ===============================================

Strand convention
-----------------
10x 5' libraries are aligned with ``--soloStrand Reverse``: the cDNA read is antisense to the mRNA. So for a
``+`` strand transcript the emitted R2 is the reverse complement of the genomic ``+`` strand
and aligns with FLAG 0x10 set. Getting this backwards is exactly the failure that credits
BART reads to lytic ORFs, so the generator is explicit about it.
"""
from __future__ import annotations

import argparse
import gzip
import json
import logging
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

logger = logging.getLogger(__name__)

REPO_ROOT = Path(__file__).resolve().parents[2]
REF_DIR = REPO_ROOT / "src" / "rebveal" / "reference"
RESCUE_DIR = REF_DIR / "rescue"

V01555_FA = REF_DIR / "V01555.2.fna"
EBV_DEL_FA = RESCUE_DIR / "EBV_DEL.fa"
TRJUNC_FA = RESCUE_DIR / "V01555_TRJUNC.fa"

READ_LEN = 91
CB_LEN = 16
UMI_LEN = 12

#: hg38 IGH locus on chr14 (GRCh38). The reads come from here on purpose.
IGH_WINDOW: Tuple[int, int] = (105_586_437, 106_879_844)

#: TR fusion point inside V01555_TRJUNC: V01555.2 ends at 172,281 and the contig continues
#: with V01555.2:1. Verified against the tracked FASTAs, not assumed.
TRJUNC_FUSION_POS: int = 5_881

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


# --------------------------------------------------------------------------- #
# FASTA
# --------------------------------------------------------------------------- #


def read_fasta(path: Path) -> Dict[str, str]:
    """Load a (possibly gzipped) FASTA into ``{contig: sequence}``.

    Raises:
        FileNotFoundError: If the FASTA is missing.
        ValueError: If it contains no records.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    seqs: Dict[str, str] = {}
    name: Optional[str] = None
    buf: List[str] = []
    try:
        with opener(path, "rt") as fh:  # type: ignore[operator]
            for line in fh:
                if line.startswith(">"):
                    if name is not None:
                        seqs[name] = "".join(buf)
                    name = line[1:].split()[0]
                    buf = []
                else:
                    buf.append(line.strip())
    except OSError as exc:
        logger.error("cannot read %s: %s", path, exc)
        raise
    if name is not None:
        seqs[name] = "".join(buf)
    if not seqs:
        raise ValueError(f"no FASTA records in {path}")
    return seqs


# --------------------------------------------------------------------------- #
# Barcodes and UMIs
# --------------------------------------------------------------------------- #


def _tiled_codes(k: int, length: int) -> List[str]:
    """All ``k``-mers tiled up to ``length``. Two distinct codes differ in >= length/k bases."""
    if length % k:
        raise ValueError(f"{length} is not a multiple of {k}")
    reps = length // k
    out: List[str] = []
    for i in range(4 ** k):
        kmer = ""
        n = i
        for _ in range(k):
            kmer = "ACGT"[n % 4] + kmer
            n //= 4
        if len(set(kmer)) == 1:
            continue  # homopolymers are filtered by real pipelines
        out.append(kmer * reps)
    return out


BARCODES: List[str] = _tiled_codes(4, CB_LEN)[:12]
UMI_POOL: List[str] = _tiled_codes(4, UMI_LEN)


@dataclass
class UmiAllocator:
    """Hands out UMIs that are unique within a barcode and >= 3 mismatches apart."""

    used: Dict[str, int] = field(default_factory=dict)

    def next_for(self, barcode: str) -> str:
        idx = self.used.get(barcode, 0)
        if idx >= len(UMI_POOL):
            raise RuntimeError(f"UMI pool exhausted for {barcode}")
        self.used[barcode] = idx + 1
        return UMI_POOL[idx]


# --------------------------------------------------------------------------- #
# Read plan
# --------------------------------------------------------------------------- #


@dataclass(frozen=True)
class Molecule:
    """One (barcode, UMI) molecule and the locus its reads come from."""

    read_class: str
    contig: str
    start_1b: int
    transcript_strand: str
    barcode: str
    umi: str
    n_reads: int


def _spread(lo: int, hi: int, n: int) -> List[int]:
    """``n`` evenly spread integer starts in ``[lo, hi]`` (inclusive), all distinct."""
    if n <= 0:
        return []
    if hi - lo + 1 < n:
        raise ValueError(f"cannot fit {n} distinct starts in [{lo}, {hi}]")
    step = (hi - lo) / max(n - 1, 1)
    return [lo + int(round(i * step)) for i in range(n)]


#: (class, contig, start_lo, start_hi, transcript_strand, n_molecules, reads_per_molecule)
#:
#: Windows avoid ``ebv_lowcomplexity_all.bed`` (EBNA1's Gly-Ala repeat at 108,205-108,945,
#: BARF0's 160,591-160,672, EBV_DEL's 4,272-4,328). V01555_TRJUNC now carries a
#: projected mask too (it duplicates V01555.2's ends, so the same bases are
#: low-complexity on both). The trfusion window at 5,822-5,850 DOES overlap it,
#: which is unavoidable: the fusion's arm-1 side is the TR array and therefore
#: genuinely low-complexity. It is also harmless -- the filter drops a read only
#: when its ENTIRE footprint is masked, and these cross into unmasked arm 2. The ``bart`` window sits wholly inside
#: BART's own 170 bp exon at 159,898-160,067, which is the smallest exon overlapping it, so
#: those reads resolve to BART. Before BART was annotated in the rescue GTF this window had
#: to be aimed at BARF0 instead -- the class was named for a gene the build did not carry.
PLAN: Sequence[Tuple[str, str, int, int, str, int, int]] = (
    ("latency_LMP2A",  "V01555.2",      540,     690, "+", 17, 2),
    ("latency_EBNA1",  "V01555.2",  109_000, 109_700, "+", 17, 2),
    ("latency_LMP1",   "V01555.2",  168_200, 168_850, "-", 16, 2),
    ("bart",           "V01555.2",  159_900, 159_975, "+", 25, 2),
    ("trfusion",       "V01555_TRJUNC", 5_822, 5_850, "+", 15, 2),
    ("ebvdel",         "EBV_DEL",     4_500,   6_400, "+", 15, 2),
    ("eber",           "V01555.2",    6_640,   6_700, "+", 25, 2),
    ("singleton",      "V01555.2",  161_500, 163_000, "-", 50, 1),
    ("duplicate",      "V01555.2",  163_200, 164_600, "-", 25, 2),
)

#: What each class must produce after extraction + adaptation. Consumed by dryrun_assert.py.
EXPECTED = {
    "reads": {
        "latency_LMP2A": 34, "latency_EBNA1": 34, "latency_LMP1": 32,
        "bart": 50, "trfusion": 30, "ebvdel": 30, "eber": 50,
        "singleton": 50, "duplicate": 50, "host_igh": 100,
    },
    "genes_min_reads_1": {
        "LMP2A": 17, "EBNA1": 17, "LMP1": 16,
        "BART": 25, "LMP2_TRfusion": 15, "EBV_DEL_region": 15,
        "BALF2": 75,
    },
    "genes_min_reads_2": {
        "LMP2A": 17, "EBNA1": 17, "LMP1": 16,
        "BART": 25, "LMP2_TRfusion": 15, "EBV_DEL_region": 15,
        "BALF2": 25,
    },
    "forbidden_genes": ["BGLF1", "BGLF2", "BNRF1", "BDLF4", "BALF3", "BALF4", "BALF5",
                        "EBER1", "EBER2", "V01555.2", "EBV_DEL", "V01555_TRJUNC"],
    "host_reads_on_ebv": 0,
    "ebv_contigs": ["V01555.2", "EBV_DEL", "V01555_TRJUNC"],
    "host_contig": "chr14",
    "read_len": READ_LEN,
}


def build_molecules() -> List[Molecule]:
    """Deterministic molecule plan. No RNG: identical output on every machine."""
    alloc = UmiAllocator()
    molecules: List[Molecule] = []
    bc_cycle = 0
    for read_class, contig, lo, hi, strand, n_mol, n_reads in PLAN:
        for start in _spread(lo, hi, n_mol):
            barcode = BARCODES[bc_cycle % len(BARCODES)]
            bc_cycle += 1
            molecules.append(
                Molecule(read_class, contig, start, strand, barcode, alloc.next_for(barcode), n_reads)
            )
    return molecules


# --------------------------------------------------------------------------- #
# Host reads
# --------------------------------------------------------------------------- #


def pick_igh_windows(chr14: str, n: int, read_len: int = READ_LEN) -> List[int]:
    """``n`` 1-based starts inside the IGH locus, uppercase (non-repeat) and N-free.

    UCSC soft-masks repeats to lowercase. Requiring uppercase keeps the host reads uniquely
    mappable, so "0 host reads on EBV" is a statement about the decoy working rather than
    about multimappers being filtered.

    Raises:
        ValueError: If fewer than ``n`` usable windows exist (wrong chromosome, or a
            non-UCSC FASTA with no soft-masking).
    """
    lo, hi = IGH_WINDOW
    hi = min(hi, len(chr14) - read_len)
    if lo >= hi:
        raise ValueError(
            f"IGH window {IGH_WINDOW} does not fit in a {len(chr14):,} bp sequence. Is this "
            f"really hg38 chr14?"
        )
    starts: List[int] = []
    stride = max((hi - lo) // (n * 4), read_len)
    pos = lo
    while pos < hi and len(starts) < n:
        chunk = chr14[pos - 1: pos - 1 + read_len]
        if len(chunk) == read_len and chunk.isupper() and "N" not in chunk:
            if len(set(chunk)) >= 4:
                starts.append(pos)
                pos += stride
                continue
        pos += read_len
    if len(starts) < n:
        raise ValueError(
            f"only {len(starts)} usable IGH windows found (wanted {n}); if your chr14 FASTA "
            f"is not soft-masked, repeats cannot be excluded"
        )
    return starts


# --------------------------------------------------------------------------- #
# FASTQ emission
# --------------------------------------------------------------------------- #


def cdna_read(seq_plus: str, transcript_strand: str) -> str:
    """R2 under ``--soloStrand Reverse``: antisense to the mRNA.

    A ``+`` strand transcript therefore yields the reverse complement of the genomic ``+``
    strand, and the alignment carries FLAG 0x10.
    """
    if transcript_strand == "+":
        return revcomp(seq_plus)
    if transcript_strand == "-":
        return seq_plus
    raise ValueError(f"transcript strand must be + or -, got {transcript_strand!r}")


def _fastq_record(name: str, seq: str) -> str:
    return f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n"


def emit(
    molecules: Sequence[Molecule],
    host_starts: Sequence[int],
    seqs: Dict[str, str],
    chr14: str,
    out_dir: Path,
) -> Dict[str, int]:
    """Write ``smoke_R1.fastq`` / ``smoke_R2.fastq`` / ``whitelist.txt``.

    Returns:
        Per-class read counts actually written.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    counts: Dict[str, int] = {}
    r1_lines: List[str] = []
    r2_lines: List[str] = []
    idx = 0

    for mol in molecules:
        seq = seqs.get(mol.contig)
        if seq is None:
            raise KeyError(f"contig {mol.contig!r} not in the loaded references")
        genomic = seq[mol.start_1b - 1: mol.start_1b - 1 + READ_LEN].upper()
        if len(genomic) != READ_LEN or "N" in genomic:
            raise ValueError(f"bad window {mol.contig}:{mol.start_1b} ({genomic!r})")
        cdna = cdna_read(genomic, mol.transcript_strand)
        for rep in range(mol.n_reads):
            name = f"{mol.read_class}|{mol.contig}|{mol.start_1b}|{mol.transcript_strand}|{idx}_{rep}"
            r2_lines.append(_fastq_record(name, cdna))
            r1_lines.append(_fastq_record(name, mol.barcode + mol.umi))
            counts[mol.read_class] = counts.get(mol.read_class, 0) + 1
        idx += 1

    alloc = UmiAllocator()
    for i, start in enumerate(host_starts):
        barcode = BARCODES[i % len(BARCODES)]
        umi = alloc.next_for(barcode)
        genomic = chr14[start - 1: start - 1 + READ_LEN].upper()
        for rep in range(2):
            name = f"host_igh|chr14|{start}|+|{i}_{rep}"
            # Host reads are emitted sense to the genome; orientation is irrelevant to the
            # assertion (0 host reads on any EBV contig) and both orientations occur in a
            # real library anyway.
            r2_lines.append(_fastq_record(name, genomic if rep else revcomp(genomic)))
            r1_lines.append(_fastq_record(name, barcode + umi))
            counts["host_igh"] = counts.get("host_igh", 0) + 1

    (out_dir / "smoke_R1.fastq").write_text("".join(r1_lines))
    (out_dir / "smoke_R2.fastq").write_text("".join(r2_lines))
    (out_dir / "whitelist.txt").write_text("\n".join(BARCODES) + "\n")
    (out_dir / "expected.json").write_text(json.dumps(EXPECTED, indent=2, sort_keys=True) + "\n")
    return counts


def verify_trjunc_fusion(seqs: Dict[str, str]) -> None:
    """Confirm TRJUNC really is V01555.2's tail joined to its head at :data:`TRJUNC_FUSION_POS`.

    Raises:
        ValueError: If the tracked FASTAs disagree, which would silently make the TR-fusion
            reads ordinary V01555.2 reads.
    """
    v = seqs["V01555.2"].upper()
    t = seqs["V01555_TRJUNC"].upper()
    left = t[:TRJUNC_FUSION_POS]
    right = t[TRJUNC_FUSION_POS:]
    if not v.endswith(left):
        raise ValueError("V01555_TRJUNC prefix is not the tail of V01555.2")
    if not v.startswith(right):
        raise ValueError("V01555_TRJUNC suffix is not the head of V01555.2")
    logger.info(
        "TR fusion verified: V01555.2:%d (end) -> V01555.2:1, at V01555_TRJUNC:%d",
        len(v), TRJUNC_FUSION_POS,
    )


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--host-fa", type=Path, required=True,
                    help="hg38 chr14 FASTA (.fa or .fa.gz). Same file used to build the index.")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(levelname)s %(message)s")

    try:
        seqs: Dict[str, str] = {}
        for path in (V01555_FA, EBV_DEL_FA, TRJUNC_FA):
            seqs.update(read_fasta(path))
        verify_trjunc_fusion(seqs)

        host = read_fasta(args.host_fa)
        if "chr14" not in host:
            raise ValueError(
                f"{args.host_fa} has contigs {sorted(host)}; the decoy must be chr14 "
                f"(it carries IGH, the source of the EBNA2 mismapping artifact)"
            )
        chr14 = host["chr14"]
        host_starts = pick_igh_windows(chr14, 50)
        counts = emit(build_molecules(), host_starts, seqs, chr14, args.out_dir)
    except (FileNotFoundError, OSError, KeyError, ValueError, RuntimeError) as exc:
        logger.error("read generation failed: %s", exc)
        return 1

    total = sum(counts.values())
    for cls in sorted(counts):
        expected = EXPECTED["reads"].get(cls)
        flag = "" if expected == counts[cls] else f"  != expected {expected}"
        logger.info("  %-16s %4d reads%s", cls, counts[cls], flag)
    logger.info("wrote %d reads to %s", total, args.out_dir)
    if counts != EXPECTED["reads"]:
        logger.error("emitted composition does not match EXPECTED['reads']")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
