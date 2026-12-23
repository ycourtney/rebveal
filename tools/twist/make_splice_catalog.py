#!/usr/bin/env python3
"""Derive a catalog of documented canonical EBV splice junctions in NC_007605.

The NC_007605 GTF (Task 1) encodes each transcript's exon structure straight
from RefSeq. The gap between two consecutive exons of the *same transcript* is,
by construction, a documented EBV splice junction (intron). This script walks
those introns, records donor/acceptor coordinates on the transcript's strand,
and validates each junction's canonical splice motif against the NC_007605
sequence.

Motif convention mirrors ``rebveal._splice_scan.check_splice_site``:
  - Forward strand intron: donor=GT, acceptor=AG  (minor GC-AG)
  - Reverse strand intron: donor=CT, acceptor=AC  (minor CT-GC)
    (the reverse complement of GT-AG / GC-AG read off the plus-strand reference)

Coordinate convention: ``donor`` is the 1-based coordinate of the intron's
first base (lowest reference coordinate); ``acceptor`` is the 1-based
coordinate of the intron's last base (highest reference coordinate). This is
exactly ``_splice_scan``'s ``intron_start`` (0-based) + 1 and ``intron_end``
(0-based exclusive), so the recorded coordinates can be validated with the
same donor = seq[donor-1:donor+1], acceptor = seq[acceptor-2:acceptor] slices.

LMP2A wraps the genome origin: its 5' exon sits near 166 kb and splices across
the origin into the exon cluster at 58-1,680 bp. That junction is flagged
``origin_wrapping: true`` and its intron length is computed around the origin
rather than as a bogus ~164 kb span.
"""

from __future__ import annotations

import argparse
import logging
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import yaml

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

_REPO_ROOT = Path(__file__).resolve().parents[2]
_REFERENCE_DIR = _REPO_ROOT / "src" / "rebveal" / "reference"
DEFAULT_GTF = _REFERENCE_DIR / "ebv_nc007605.gtf"
DEFAULT_FASTA = _REFERENCE_DIR / "NC_007605.fna"
DEFAULT_OUT = _REFERENCE_DIR / "ebv_nc007605_splice_catalog.yaml"

CONTIG = "NC_007605.1"

# A gap larger than this between coordinate-sorted exons of one (+)-strand
# transcript signals an origin-wrapping transcript, not a real ~164 kb intron.
ORIGIN_WRAP_THRESHOLD = 50_000

# Real EBV introns are short; flag anything longer for human review.
LONG_INTRON_FLAG = 10_000

# Latency program assignment per caller gene_id. Genes not listed that still
# carry introns are treated as lytic.
LATENCY_GENES = {
    "LMP1", "LMP2A", "LMP2B", "EBNA1", "BYRF1_EBNA2",
    "EBNA3A", "EBNA3B", "EBNA3C",
    # BART is the whole locus post-merge; RPMS1/A73/BARF0 were its pre-merge ORF
    # names and no longer exist as genes in any packaged GTF. EBNA-LP_locus is
    # the rescue build's spelling. Omitting these labelled every one of their
    # junctions `program: lytic`.
    "BART", "RPMS1", "A73", "BARF0",
    "EBNA-LP_locus", "EBNA-LP_exon", "EBNA_leader",
    "EBER1", "EBER2",
}
LEADER_GENES = {"EBNA-LP_exon"}

_GENE_ID_RE = re.compile(r'gene_id "([^"]+)"')
_TX_ID_RE = re.compile(r'transcript_id "([^"]+)"')
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def program_for_gene(gene_id: str) -> str:
    """Classify a gene's splice program as latency / leader / lytic."""
    if gene_id in LEADER_GENES:
        return "leader"
    if gene_id in LATENCY_GENES:
        return "latency"
    return "lytic"


def load_fastas(fasta_paths: List[Path]) -> Dict[str, str]:
    """Read one or more FASTAs into ``{contig_name: sequence}``.

    Keyed by the first whitespace-delimited token of each ``>`` header, which is
    what a GTF's column 1 holds. The previous single-contig version flattened
    every record into ONE string and indexed it regardless of which contig an
    exon sat on, so on the 3-contig rescue set it read EBV_DEL and
    V01555_TRJUNC junction motifs out of V01555.2 -- the same wrong-genome class
    of bug this project has already paid for once.
    """
    seqs: Dict[str, str] = {}
    for fasta_path in fasta_paths:
        name, parts = None, []
        with fasta_path.open() as handle:
            for line in handle:
                if line.startswith(">"):
                    if name is not None:
                        seqs[name] = "".join(parts).upper()
                    name, parts = line[1:].split()[0], []
                else:
                    parts.append(line.strip())
        if name is not None:
            seqs[name] = "".join(parts).upper()
    if not seqs:
        raise ValueError(f"No sequence found in {fasta_paths}")
    return seqs


def resolve_fasta(fasta_arg: Optional[Path]) -> str:
    """Locate the NC_007605 FASTA, seeding the packaged copy if needed."""
    if fasta_arg is not None:
        return str(fasta_arg)
    if DEFAULT_FASTA.exists():
        return str(DEFAULT_FASTA)
    raise FileNotFoundError(
        "NC_007605 FASTA not found. Pass --fasta or place it at "
        f"{DEFAULT_FASTA}"
    )


def load_transcripts(
    gtf_path: Path,
) -> Dict[str, Tuple[str, str, List[Tuple[int, int]]]]:
    """Group GTF exon features by transcript_id.

    Returns transcript_id -> (gene_id, strand, contig, [(start, end), ...])
    with coordinates 1-based inclusive as written in the GTF. Contig is carried
    because a multi-contig GTF's coordinates are only meaningful alongside it.
    """
    exons: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    meta: Dict[str, Tuple[str, str]] = {}
    for line in gtf_path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9 or cols[2] != "exon":
            continue
        gene_match = _GENE_ID_RE.search(cols[8])
        tx_match = _TX_ID_RE.search(cols[8])
        if not gene_match or not tx_match:
            raise ValueError(f"missing gene_id/transcript_id: {line}")
        gene_id, tx_id, strand = gene_match.group(1), tx_match.group(1), cols[6]
        # Key by (transcript, contig). A transcript annotated on TWO contigs --
        # the NC GTF does this for LF2/LF3/BART, which straddle the B95-8
        # deletion -- would otherwise have its exons pooled and yield a junction
        # whose donor is in one contig's coordinates and acceptor in another's,
        # scored against whichever sequence happened to be looked up. That is
        # not a junction; a CIGAR N op cannot span contigs. Splitting by contig
        # keeps each side internally consistent and simply emits no junction for
        # the cross-contig hop, which is the honest answer until a bridge contig
        # exists.
        exons[(tx_id, cols[0])].append((int(cols[3]), int(cols[4])))
        meta[(tx_id, cols[0])] = (gene_id, strand, cols[0])
    return {f'{k[0]}@{k[1]}': (meta[k][0], meta[k][1], meta[k][2], sorted(v))
            for k, v in exons.items()}


def _base(seq: str, pos_1based: int) -> str:
    """1-based base lookup with wrap around the circular genome origin."""
    idx = (pos_1based - 1) % len(seq)
    return seq[idx]


def dinuc(seq: str, first_pos_1based: int) -> str:
    """Two bases starting at a 1-based position (origin-wrap safe)."""
    return _base(seq, first_pos_1based) + _base(seq, first_pos_1based + 1)


def classify_motif(
    donor_dinuc: str, acceptor_dinuc: str, strand: str
) -> Tuple[bool, str]:
    """Return (is_canonical, motif_label) mirroring check_splice_site."""
    pair = f"{donor_dinuc}-{acceptor_dinuc}"
    if strand == "+":
        if pair in ("GT-AG", "GC-AG"):
            return True, pair
    else:  # minus strand: reverse complement of GT-AG / GC-AG
        if pair in ("CT-AC", "CT-GC"):
            return True, pair
    return False, "non-canonical"


def order_exons(
    strand: str, exons: List[Tuple[int, int]], genome_len: int
) -> Tuple[List[Tuple[int, int]], Optional[int]]:
    """Return exons in transcript order and the index of an origin-wrap gap.

    Only (+)-strand transcripts can wrap the origin in NC_007605 (LMP2A). If a
    coordinate-sorted (+)-strand transcript has a gap wider than the threshold,
    the high-coordinate cluster is the true 5' end; rotate it to the front. The
    returned index points at the junction (in transcript order) that crosses
    the origin, or None if there is no wrap.
    """
    ordered = list(exons)  # already coordinate-sorted
    if strand != "+":
        return ordered, None
    gaps = [ordered[i + 1][0] - ordered[i][1] for i in range(len(ordered) - 1)]
    if not gaps:
        return ordered, None
    max_gap = max(gaps)
    if max_gap <= ORIGIN_WRAP_THRESHOLD:
        return ordered, None
    split = gaps.index(max_gap) + 1  # first exon of the low (3') cluster
    rotated = ordered[split:] + ordered[:split]
    wrap_junction_idx = len(ordered) - split - 1  # junction into the origin
    return rotated, wrap_junction_idx


def build_junctions(
    transcripts: Dict[str, Tuple[str, str, str, List[Tuple[int, int]]]],
    seqs: Dict[str, str],
) -> List[dict]:
    """Emit one deduplicated catalog entry per distinct splice junction.

    Deduplicated on ``(contig, donor, acceptor)``: alternative transcripts of one
    gene share most of their junctions, and the previous per-transcript emission
    wrote 12 byte-identical Y1->Y2 entries under a single name, of which the
    name-keyed consumer in `_capture_splice` kept exactly one.
    """
    entries: List[dict] = []
    seen: set = set()
    used_names: set = set()
    for _tx_id, (gene_id, strand, contig, exons) in sorted(
        transcripts.items(), key=lambda kv: (kv[1][2], kv[1][3][0][0])
    ):
        if len(exons) < 2:
            continue
        seq = seqs.get(contig)
        if seq is None:
            logger.warning("no sequence for contig %s; skipping its junctions", contig)
            continue
        genome_len = len(seq)
        ordered, wrap_idx = order_exons(strand, exons, genome_len)
        program = program_for_gene(gene_id)
        for j in range(len(ordered) - 1):
            left_end = ordered[j][1]
            right_start = ordered[j + 1][0]
            is_wrap = wrap_idx is not None and j == wrap_idx
            donor = left_end + 1                     # intron first base
            acceptor = right_start - 1               # intron last base
            if is_wrap:
                # Intron runs donor..genome_len then 1..acceptor.
                intron_len = (genome_len - donor + 1) + acceptor
            else:
                intron_len = acceptor - donor + 1
            donor_di = dinuc(seq, donor)
            acceptor_di = dinuc(seq, acceptor - 1)   # last two intron bases
            is_canon, motif = classify_motif(donor_di, acceptor_di, strand)
            if (contig, donor, acceptor) in seen:
                continue
            seen.add((contig, donor, acceptor))
            name = f"{gene_id}_intron{j + 1}"
            if name in used_names:                       # names must be unique:
                name = f"{gene_id}_{donor}_{acceptor}"   # consumers key on them
            used_names.add(name)
            entry = {
                "name": name,
                "gene": gene_id,
                "contig": contig,
                "donor": donor,
                "acceptor": acceptor,
                "strand": strand,
                "intron_len": intron_len,
                "program": program,
                "motif": motif,
                "donor_dinuc": donor_di,
                "acceptor_dinuc": acceptor_di,
                "canonical": is_canon,
            }
            if is_wrap:
                entry["origin_wrapping"] = True
            if intron_len > LONG_INTRON_FLAG:
                entry["long_intron_review"] = True
            entries.append(entry)
    return entries


def write_catalog(entries: List[dict], out_path: Path) -> None:
    """Serialize the catalog to YAML with a documentation header."""
    n_canon = sum(1 for e in entries if e["canonical"])
    header = (
        "# Documented EBV splice junctions in NC_007605 coordinates.\n"
        "# Derived from src/rebveal/reference/ebv_nc007605.gtf by\n"
        "# tools/twist/make_splice_catalog.py. Do not hand-edit.\n"
        "#\n"
        "# donor    = 1-based coord of the intron's first base (low ref coord)\n"
        "# acceptor = 1-based coord of the intron's last base (high ref coord)\n"
        "# motif    = observed splice type (GT-AG/GC-AG forward, CT-AC/CT-GC\n"
        "#            reverse) or 'non-canonical'. canonical: bool.\n"
        f"# {len(entries)} junctions, {n_canon} canonical, "
        f"{len(entries) - n_canon} flagged non-canonical.\n"
    )
    out_path.write_text(header + yaml.safe_dump(entries, sort_keys=False))
    logger.info(
        "Wrote %d junctions (%d canonical, %d non-canonical) to %s",
        len(entries), n_canon, len(entries) - n_canon, out_path,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gtf", type=Path, default=DEFAULT_GTF)
    parser.add_argument("--fasta", type=Path, nargs="+", default=None,
                        help="One or more FASTAs. Pass every contig the GTF "
                             "names, or their junctions are skipped.")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    paths = ([Path(x) for x in args.fasta] if args.fasta
             else [Path(resolve_fasta(None))])
    seqs = load_fastas(paths)
    logger.info("loaded %d contig(s): %s", len(seqs),
                ", ".join(f"{k}={len(v)}" for k, v in sorted(seqs.items())))
    transcripts = load_transcripts(args.gtf)
    named = {c for _t, (_g, _s, c, _e) in transcripts.items()}
    missing = sorted(named - set(seqs))
    if missing:
        raise SystemExit(
            f"GTF names contig(s) with no sequence supplied: {missing}. "
            f"Pass every contig via --fasta; guessing would read motifs off the "
            f"wrong contig.")
    entries = build_junctions(transcripts, seqs)
    write_catalog(entries, args.out)
    flagged = [e for e in entries if not e["canonical"]]
    for e in flagged:
        logger.warning(
            "NON-CANONICAL %s donor=%d(%s) acceptor=%d(%s) strand=%s",
            e["name"], e["donor"], e["donor_dinuc"],
            e["acceptor"], e["acceptor_dinuc"], e["strand"],
        )


if __name__ == "__main__":
    main()
