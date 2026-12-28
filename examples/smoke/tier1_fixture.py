#!/usr/bin/env python3
"""Generate the Tier-1 end-to-end fixture: one tiny 10x 5' library with a known answer.

Everything `rebveal run` needs, for one of the two shipped reference frames:

    <out>/ebv_reference.fa                     the frame's EBV contigs, for `rebveal build-index`
    <out>/fastq/SMOKE_S1_L001_R{1,2}_001.fastq.gz   raw reads (R1 = 16 bp CB + 12 bp UMI)
    <out>/whitelist.txt                        every barcode in the library
    <out>/outs/filtered_feature_bc_matrix/     Cell Ranger-style host matrix (B / T markers)
    <out>/expected.json                        the planted truth, read by tier1_assert.py

Nothing is committed: reads are cut from the EBV FASTAs that ship in the package plus the
hg38 chr14 you supply, with no RNG, so the output is identical on every machine.

The library
-----------
* ``POS1`` / ``POS2``   B cells carrying a latency program (EBNA1, EBNA3A, LMP1, LMP2A, BART,
                         including reads that cross a real BART splice junction).
* ``WEAK``               a B cell with ONE single-read EBNA1 molecule: real signal the caller
                         must count and must not promote to a confident call.
* negative B cells       B markers, no EBV.
* background cells       T markers, no EBV.
* host reads             every cell also carries reads cut from the IGH locus on chr14. IGH is
                         where host reads mismap onto EBV when the index has no host decoy, so
                         "zero host reads on an EBV contig" is the assertion that guards it.
"""
from __future__ import annotations

import argparse
import gzip
import json
import logging
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

logger = logging.getLogger(__name__)

SMOKE_DIR = Path(__file__).resolve().parent
REF_DIR = SMOKE_DIR.parents[1] / "src" / "rebveal" / "reference"

SAMPLE = "SMOKE"
READ_LEN = 91
CB_LEN = 16
UMI_LEN = 12
READS_PER_MOLECULE = 4
N_NEGATIVE_B = 20
N_BACKGROUND = 180
HOST_MOLECULES_PER_CELL = 2
#: IGH on hg38 chr14, 1-based. Host reads are cut from here.
IGH_WINDOW: Tuple[int, int] = (105_600_000, 106_850_000)

_COMP = str.maketrans("ACGT", "TGCA")
_ROT = str.maketrans("ACGT", "CGTA")


@dataclass(frozen=True)
class Locus:
    """Where one gene's reads are cut from. Coordinates are 1-based, inclusive.

    ``blocks`` is one (start, end) pair for an unspliced read window, or the two exon
    segments either side of an intron for a junction-crossing read.
    """

    gene: str
    contig: str
    strand: str
    blocks: Tuple[Tuple[int, int], ...]
    spliced: bool = False


@dataclass(frozen=True)
class Frame:
    """One shipped reference frame: its sequence files, annotation and read loci."""

    name: str
    fastas: Tuple[Path, ...]
    gtf: Path
    ebv_contigs: Tuple[str, ...]
    loci: Tuple[Locus, ...]
    #: Genes that overlap a planted locus on the OPPOSITE strand. Any count here means the
    #: library strand was ignored.
    antisense_genes: Tuple[str, ...]


def _bart_junction(contig: str, donor_end: int, acceptor_start: int) -> Locus:
    """A read spanning the last 31 bp of one BART exon and the first 60 bp of the next.

    Uneven on purpose: the builder drops a read whose longest aligned block is under 50 bp
    (its guard against template-switch chimeras), so an even 45/46 split is never counted.
    """
    return Locus("BART", contig, "+",
                 ((donor_end - 30, donor_end), (acceptor_start, acceptor_start + 59)), True)


FRAMES: Dict[str, Frame] = {
    # What `rebveal build-index --fasta NC_007605.fna` users get.
    "nc007605": Frame(
        name="nc007605",
        fastas=(REF_DIR / "NC_007605.fna",),
        gtf=REF_DIR / "ebv_nc007605.gtf",
        ebv_contigs=("NC_007605.1",),
        loci=(
            Locus("EBNA1", "NC_007605.1", "+", ((96_750, 97_400),)),
            Locus("EBNA3A", "NC_007605.1", "+", ((80_500, 82_700),)),
            Locus("LMP1", "NC_007605.1", "-", ((167_750, 168_450),)),
            Locus("LMP2A", "NC_007605.1", "+", ((540, 788),)),
            Locus("BART", "NC_007605.1", "+", ((159_440, 159_609),)),
            Locus("EBER1", "NC_007605.1", "+", ((6_629, 6_795),)),
            _bart_junction("NC_007605.1", 158_751, 159_781),
        ),
        antisense_genes=("BALF3", "BALF4", "BALF5"),
    ),
    # What `rebveal fetch-index` users get: V01555.2 plus the two rescue contigs.
    "rescue": Frame(
        name="rescue",
        fastas=(REF_DIR / "V01555.2.fna", REF_DIR / "rescue" / "EBV_DEL.fa",
                REF_DIR / "rescue" / "V01555_TRJUNC.fa"),
        gtf=REF_DIR / "rescue" / "ebv_rescue.gtf",
        ebv_contigs=("V01555.2", "EBV_DEL", "V01555_TRJUNC"),
        loci=(
            Locus("EBNA1", "V01555.2", "+", ((109_040, 109_690),)),
            Locus("EBNA3A", "V01555.2", "+", ((92_790, 94_990),)),
            Locus("LMP1", "V01555.2", "-", ((168_210, 168_910),)),
            Locus("LMP2A", "V01555.2", "+", ((540, 788),)),
            Locus("BART", "V01555.2", "+", ((159_898, 160_067),)),
            Locus("EBER1", "V01555.2", "+", ((6_629, 6_795),)),
            _bart_junction("V01555.2", 159_209, 160_239),
            Locus("EBV_DEL_region", "EBV_DEL", "+", ((5_400, 6_500),)),
            # Every read here spans the terminal-repeat fusion at V01555_TRJUNC:5881, the
            # join that only exists in a circularised episome.
            Locus("LMP2_TRfusion", "V01555_TRJUNC", "+", ((5_822, 5_940),)),
        ),
        antisense_genes=("BALF3", "BALF4", "BALF5"),
    ),
}

#: Molecules per gene for each planted cell. ``BART_spliced`` is the junction locus.
PLANTED: Dict[str, Dict[str, int]] = {
    "POS1": {"EBNA1": 20, "EBNA3A": 16, "LMP1": 5, "LMP2A": 4, "BART": 4, "BART_spliced": 3,
             "EBV_DEL_region": 3, "LMP2_TRfusion": 3},
    "POS2": {"EBNA1": 12, "EBNA3A": 10, "LMP1": 3, "LMP2A": 2, "BART": 2, "BART_spliced": 2,
             "EBV_DEL_region": 2, "LMP2_TRfusion": 2},
}
#: LMP2A and LMP2B share their exons at identical coordinates, so a read in one is counted
#: for both. The builder keeps that tie on purpose; the truth table has to say so.
CO_ASSIGNED_GENES: Dict[str, str] = {"LMP2B": "LMP2A"}
#: The under-threshold cell: one molecule, one read.
WEAK_CELL = "WEAK"
#: B cells holding 1 EBER1 molecule on 2 reads, below the 2-molecule calling floor:
#: ``{label: (UMI, the call it must get)}``. The first UMI is clean. The second holds 10
#: bases of the 10x template-switch oligo, so the `eber_candidate` UMI screen rejects it.
EBER_CELLS: Dict[str, Tuple[str, str]] = {
    "EBERC": ("TTCGTCTTTGAC", "eber_candidate"),
    "EBERTSO": ("ACTCTTATATGG", "evidence_only"),
}
EBER_CELL_READS = 2

B_MARKERS = ("MS4A1", "CD19", "CD79A", "CD79B")
T_MARKERS = ("CD3D", "CD3E", "CD3G", "TRAC")
FILLER_GENES = tuple(f"HOST{i:02d}" for i in range(1, 25))


# --------------------------------------------------------------------------- #
# Sequence helpers
# --------------------------------------------------------------------------- #


def revcomp(seq: str) -> str:
    """Reverse complement of an upper-case ACGT string."""
    return seq.translate(_COMP)[::-1]


def read_fasta(path: Path) -> Dict[str, str]:
    """Load a (possibly gzipped) FASTA into ``{contig: sequence}``."""
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs: Dict[str, List[str]] = {}
    name: Optional[str] = None
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def _encode(value: int, width: int) -> str:
    """Base-4 encode ``value`` as ``width`` nucleotides."""
    return "".join("ACGT"[(value >> (2 * i)) & 3] for i in range(width))


def distinct_oligo(index: int, length: int) -> str:
    """Deterministic oligo number ``index``; any two differ at >= 2 positions.

    The second half is a base-wise rotation of the first, so one difference in the first
    half is always mirrored in the second. That keeps every barcode and UMI out of reach of
    STARsolo's 1-mismatch whitelist correction and 1-mismatch UMI collapsing.
    """
    half = length // 2
    scrambled = (index * 2654435761 + 12345) % (4 ** half)
    first = _encode(scrambled, half)
    return first + first.translate(_ROT)


def cell_barcodes() -> Dict[str, str]:
    """``{cell label: 16 bp barcode}`` for every cell in the library, in a fixed order."""
    labels = list(PLANTED) + [WEAK_CELL] + list(EBER_CELLS)
    labels += [f"NEGB{i:03d}" for i in range(N_NEGATIVE_B)]
    labels += [f"BKG{i:03d}" for i in range(N_BACKGROUND)]
    return {label: distinct_oligo(i, CB_LEN) for i, label in enumerate(labels)}


# --------------------------------------------------------------------------- #
# Read plan
# --------------------------------------------------------------------------- #


def _locus_key(locus: Locus) -> str:
    return f"{locus.gene}_spliced" if locus.spliced else locus.gene


def _template(locus: Locus, seq: str, i: int, n: int) -> Tuple[str, int]:
    """Genomic + strand sequence for molecule ``i`` of ``n`` at ``locus``, and its start."""
    if locus.spliced:
        (d0, d1), (a0, a1) = locus.blocks
        return (seq[d0 - 1:d1] + seq[a0 - 1:a1]).upper(), d0
    lo, hi = locus.blocks[0]
    last = hi - READ_LEN + 1
    start = lo + (i * (last - lo)) // max(n - 1, 1)
    return seq[start - 1:start - 1 + READ_LEN].upper(), start


def _check_locus(locus: Locus, exons: Sequence[Tuple[str, int, int, str, str]]) -> None:
    """Every block of ``locus`` must sit inside an exon of its gene on its strand."""
    for lo, hi in locus.blocks:
        if not any(c == locus.contig and g == locus.gene and s == locus.strand
                   and a <= lo and hi <= b for c, a, b, s, g in exons):
            raise ValueError(f"{locus.gene} block {locus.contig}:{lo}-{hi} is not inside a "
                             f"{locus.strand}-strand exon of {locus.gene} in the frame's GTF")


def gtf_exons(gtf: Path) -> List[Tuple[str, int, int, str, str]]:
    """``(contig, start, end, strand, gene_name)`` for every exon row of ``gtf``."""
    rows = []
    for line in gtf.read_text().splitlines():
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] != "exon" or 'gene_name "' not in cols[8]:
            continue
        gene = cols[8].split('gene_name "')[1].split('"')[0]
        rows.append((cols[0], int(cols[3]), int(cols[4]), cols[6], gene))
    return rows


def plan_reads(frame: Frame, seqs: Dict[str, str], chr14: str,
               barcodes: Dict[str, str]) -> Tuple[List[Tuple[str, str, str]], dict]:
    """Build every read pair and the truth table that describes them.

    Returns:
        ``([(name, r1, r2), ...], expected)``.
    """
    exons = gtf_exons(frame.gtf)
    loci = {_locus_key(loc): loc for loc in frame.loci}
    for locus in frame.loci:
        _check_locus(locus, exons)

    reads: List[Tuple[str, str, str]] = []
    cells: Dict[str, dict] = {}
    umi_index = 0

    def add(label: str, cls: str, template: str, strand: str, tag: str, n_reads: int,
            umi: Optional[str] = None) -> None:
        nonlocal umi_index
        if len(template) != READ_LEN or set(template) - set("ACGT"):
            raise ValueError(f"unusable {READ_LEN} bp window for {tag}: {template!r}")
        # 10x 5' R2 is antisense to the mRNA (`--soloStrand Reverse`).
        r2 = revcomp(template) if strand == "+" else template
        r1 = barcodes[label] + (umi or distinct_oligo(umi_index, UMI_LEN))
        for rep in range(n_reads):
            reads.append((f"{cls}:{label}:{tag}:{umi_index}_{rep}", r1, r2))
        umi_index += 1

    for label, genes in PLANTED.items():
        truth: Dict[str, int] = {}
        for key, n_mol in genes.items():
            locus = loci.get(key)
            if locus is None:          # a gene this frame does not carry
                continue
            for i in range(n_mol):
                template, start = _template(locus, seqs[locus.contig], i, n_mol)
                add(label, "ebv", template, locus.strand,
                    f"{key}:{locus.contig}:{start}", READS_PER_MOLECULE)
            truth[locus.gene] = truth.get(locus.gene, 0) + n_mol
        cells[label] = {"barcode": barcodes[label], "molecules": truth,
                        "spliced_molecules": genes.get("BART_spliced", 0)}

    ebna1 = loci["EBNA1"]
    template, start = _template(ebna1, seqs[ebna1.contig], 0, 1)
    add(WEAK_CELL, "ebv", template, "+", f"EBNA1:{ebna1.contig}:{start}", 1)

    eber1 = loci["EBER1"]
    template, start = _template(eber1, seqs[eber1.contig], 0, 1)
    for label, (umi, _call) in EBER_CELLS.items():
        add(label, "ebv", template, "+", f"EBER1:{eber1.contig}:{start}",
            EBER_CELL_READS, umi=umi)

    host_starts = igh_windows(chr14, len(barcodes) * HOST_MOLECULES_PER_CELL)
    for i, label in enumerate(barcodes):
        for j in range(HOST_MOLECULES_PER_CELL):
            start = host_starts[i * HOST_MOLECULES_PER_CELL + j]
            add(label, "host", chr14[start - 1:start - 1 + READ_LEN].upper(),
                "+" if j else "-", f"IGH:chr14:{start}", 2)

    expected = {
        "frame": frame.name, "sample": SAMPLE, "read_len": READ_LEN,
        "ebv_contigs": list(frame.ebv_contigs), "host_contig": "chr14",
        "planted_cells": cells,
        "weak_cell": {"label": WEAK_CELL, "barcode": barcodes[WEAK_CELL], "gene": "EBNA1"},
        "negative_barcodes": [bc for label, bc in barcodes.items()
                              if label not in PLANTED and label != WEAK_CELL
                              and label not in EBER_CELLS],
        "eber_cells": [{"label": label, "barcode": barcodes[label], "gene": "EBER1",
                        "umi": umi, "reads": EBER_CELL_READS, "call": call}
                       for label, (umi, call) in EBER_CELLS.items()],
        "antisense_genes": list(frame.antisense_genes),
        "co_assigned_genes": CO_ASSIGNED_GENES,
        "reads_per_molecule": READS_PER_MOLECULE,
        "n_ebv_reads": sum(1 for name, _, _ in reads if name.startswith("ebv:")),
        "n_host_reads": sum(1 for name, _, _ in reads if name.startswith("host:")),
        "n_cells": len(barcodes),
        "n_b_cells": len(PLANTED) + 1 + len(EBER_CELLS) + N_NEGATIVE_B,
    }
    return reads, expected


def igh_windows(chr14: str, n: int) -> List[int]:
    """``n`` 1-based starts in IGH that are upper-case (non-repeat) and N-free.

    UCSC soft-masks repeats to lower case; requiring upper case keeps each host read
    uniquely mappable, so its absence from EBV says something about the decoy.

    Raises:
        ValueError: Fewer than ``n`` usable windows (wrong chromosome, or no soft-masking).
    """
    lo, hi = IGH_WINDOW
    hi = min(hi, len(chr14) - READ_LEN)
    starts: List[int] = []
    stride = max((hi - lo) // (n * 3), READ_LEN) if hi > lo else READ_LEN
    pos = lo
    while pos < hi and len(starts) < n:
        chunk = chr14[pos - 1:pos - 1 + READ_LEN]
        if chunk.isupper() and "N" not in chunk and len(set(chunk)) == 4:
            starts.append(pos)
            pos += stride
        else:
            pos += READ_LEN
    if len(starts) < n:
        raise ValueError(f"only {len(starts)} usable IGH windows on chr14 (wanted {n}); "
                         "--host-fa must be UCSC hg38 chr14 (soft-masked)")
    return starts


# --------------------------------------------------------------------------- #
# Writers
# --------------------------------------------------------------------------- #


def write_fastqs(reads: Sequence[Tuple[str, str, str]], out_dir: Path) -> Tuple[Path, Path]:
    """Write gzipped R1/R2 with Cell Ranger-style names."""
    out_dir.mkdir(parents=True, exist_ok=True)
    r1 = out_dir / f"{SAMPLE}_S1_L001_R1_001.fastq.gz"
    r2 = out_dir / f"{SAMPLE}_S1_L001_R2_001.fastq.gz"
    with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
        for name, s1, s2 in reads:
            f1.write(f"@{name}\n{s1}\n+\n{'I' * len(s1)}\n")
            f2.write(f"@{name}\n{s2}\n+\n{'I' * len(s2)}\n")
    return r1, r2


def write_filtered_matrix(barcodes: Dict[str, str], out_dir: Path) -> None:
    """Write a Cell Ranger ``filtered_feature_bc_matrix/`` (features x cells, 10x layout)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    genes = B_MARKERS + T_MARKERS + FILLER_GENES
    entries: List[Tuple[int, int, int]] = []
    for col, label in enumerate(barcodes, start=1):
        is_b = not label.startswith("BKG")
        markers = B_MARKERS if is_b else T_MARKERS
        for row, gene in enumerate(genes, start=1):
            if gene in markers:
                entries.append((row, col, 12 + (col + row) % 7))
            elif gene in FILLER_GENES:
                entries.append((row, col, 60 + (col * 7 + row * 13) % 41))
    with gzip.open(out_dir / "features.tsv.gz", "wt") as fh:
        for i, gene in enumerate(genes, start=1):
            fh.write(f"ENSGSMOKE{i:05d}\t{gene}\tGene Expression\n")
    with gzip.open(out_dir / "barcodes.tsv.gz", "wt") as fh:
        for barcode in barcodes.values():
            fh.write(f"{barcode}-1\n")
    with gzip.open(out_dir / "matrix.mtx.gz", "wt") as fh:
        fh.write("%%MatrixMarket matrix coordinate integer general\n")
        fh.write(f"{len(genes)} {len(barcodes)} {len(entries)}\n")
        for row, col, value in entries:
            fh.write(f"{row} {col} {value}\n")


def build_fixture(frame_name: str, host_fa: Path, out_dir: Path) -> dict:
    """Write the whole fixture for ``frame_name`` and return its truth table.

    Raises:
        ValueError: The host FASTA is not chr14, or a planted window is unusable.
    """
    frame = FRAMES[frame_name]
    seqs: Dict[str, str] = {}
    for fasta in frame.fastas:
        seqs.update(read_fasta(fasta))
    host = read_fasta(host_fa)
    if "chr14" not in host:
        raise ValueError(f"{host_fa} has contigs {sorted(host)[:5]}; the decoy must be hg38 "
                         "chr14 (it carries IGH)")
    barcodes = cell_barcodes()
    if len(set(barcodes.values())) != len(barcodes):
        raise ValueError("barcode generator produced a collision")
    reads, expected = plan_reads(frame, seqs, host["chr14"], barcodes)

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "ebv_reference.fa").write_text(
        "".join(f.read_text().rstrip("\n") + "\n" for f in frame.fastas))
    r1, r2 = write_fastqs(reads, out_dir / "fastq")
    (out_dir / "whitelist.txt").write_text("\n".join(barcodes.values()) + "\n")
    write_filtered_matrix(barcodes, out_dir / "outs" / "filtered_feature_bc_matrix")
    expected.update({"r1": str(r1), "r2": str(r2)})
    (out_dir / "expected.json").write_text(json.dumps(expected, indent=2, sort_keys=True) + "\n")
    return expected


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--frame", choices=sorted(FRAMES), required=True)
    ap.add_argument("--host-fa", type=Path, required=True, help="hg38 chr14 (.fa or .fa.gz)")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    try:
        expected = build_fixture(args.frame, args.host_fa, args.out_dir)
    except (OSError, KeyError, ValueError) as exc:
        logger.error("fixture generation failed: %s", exc)
        return 1
    logger.info("frame %s: %d EBV reads, %d host reads, %d cells (%d B) -> %s",
                args.frame, expected["n_ebv_reads"], expected["n_host_reads"],
                expected["n_cells"], expected["n_b_cells"], args.out_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
