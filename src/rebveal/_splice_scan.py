#!/usr/bin/env python3
"""
Splice-site-aware EBV ground truth scanner.

Checks for canonical GT-AG (and minor GC-AG) splice sites at intron
boundaries in the EBV reference genome, separating real spliced transcripts
from template-switching chimeras (e.g. BALF2-BTRF1 ~47kb gap).

For each N gap in the CIGAR (>= 500bp, flanking M blocks >= 20bp):
  - Extract intron start/end from alignment
  - Check reference for donor (GT or GC) and acceptor (AG) dinucleotides
  - Forward strand: GT...AG  |  Reverse strand: CT...AC
  - Also accept minor: GC...AG (forward) / CT...GC (reverse)

Outputs:
  1. Per-barcode CSV: canonical vs non-canonical spliced reads per cell
  2. Junction frequency table: how many barcodes/reads use each junction

Usage: EBV_COHORT=ritux python ebv_splice_scanner.py
"""
import os, sys, csv, pysam
from collections import Counter, defaultdict
from collections.abc import Mapping

sys.stdout.reconfigure(line_buffering=True)

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
# Prefer the packaged NCBI-corrected GTF and FASTA (bundled under
# src/rebveal/reference/ so a wheel install finds them). Fall back to
# cluster cache paths when running outside an installed package.
import os as _os
from pathlib import Path as _Path
_PACKAGE_DIR = _Path(__file__).resolve().parent
_PACKAGED_GTF = _PACKAGE_DIR / "reference" / "ebv_nc007605.gtf"
_PACKAGED_FASTA = _PACKAGE_DIR / "reference" / "NC_007605.fna"
if _PACKAGED_GTF.exists():
    GTF_PATH = str(_PACKAGED_GTF)
else:
    GTF_PATH = os.environ.get("REBVEAL_GTF", "./reference/ebv_nc007605.gtf")
if _PACKAGED_FASTA.exists():
    EBV_FASTA = str(_PACKAGED_FASTA)
else:
    EBV_FASTA = os.environ.get("REBVEAL_FASTA", "./reference/NC_007605.fna")
OUT_DIR = os.environ.get("REBVEAL_OUT_DIR", "./splice_scanner_out")
#: Contig for the standalone `main()` path only. `run_splice_scan` (the path
#: `_run.py` uses) takes a resolved ReferenceSet and ignores this. Overridable
#: via REBVEAL_CONTIG so a rescue-substrate cohort scan is not pinned to a
#: genome its reads are not on.
CONTIG_NAME = os.environ.get("REBVEAL_CONTIG", "NC_007605.1")

MIN_M_BP = 20
MIN_N_GAP = 500

# Short canonical introns to accept below MIN_N_GAP.
# Each entry: (donor_pos, acceptor_pos, tol_bp) in 1-based NC_007605 coords,
# mechanically lifted from the V01555.2 coordinates below via
# tools/twist/lift_v01555_to_nc007605.py (Task 0.4). The empirical LCL
# provenance was observed against V01555.2 alignments; only the coordinates
# moved.
# Source: data-driven scan of 8 LCL samples (HC/MS/RA/SLE x VLCL/SLCL) for
# canonical splice motifs (GT-AG forward, CT-AC reverse) in >=6/8 samples with
# >=20 unique reads and >=30bp max overhang. Validated 2026-05-14.
# Defenses applied at scoring time: MIN_M_BP overhang + check_splice_site motif.
SHORT_INTRON_TARGETS = [
    # Lytic IE (BZLF1 multi-exon, BSLF2->BMLF1)
    (90051,  90134,  5),   # BZLF1 intron 1, 8/8 samples (V01555.2 102339, 102422)
    (90243,  90366,  5),   # BZLF1 intron 2, 8/8 samples (V01555.2 102531, 102654)
    (71834,  71939,  5),   # BSLF2->BMLF1, 28715 reads 8/8 (V01555.2 84122, 84227)
    # RPMS1 short canonical
    (156738, 156845, 5),   # RPMS1 exon 3-4, 4859 reads, GTF-annotated, 8/8 (V01555.2 157196, 157303)
    # W repeat internal short splices (Cp/Wp transcription, Lat III diagnostic)
    (273,    359,    5),   # 8/8 samples (unchanged: pre-repeat block, offset 0)
    (459,    539,    5),   # 8/8
    (789,    870,    5),   # 8/8
    (1197,   1279,   5),   # 8/8
    (11156,  11337,  5),   # 8/8
    (11480,  11625,  5),   # 8/8
    (35506,  35589,  5),   # EBNA-LP terminal acceptor (Y1/Y2), 8/8 (V01555.2 47794, 47877)
    # EBNA2 internal alternative splices (donor cluster -> acceptor, V01555.2 ~54334)
    (41548,  42046,  5),   # 8/8 (V01555.2 53836, 54334)
    (41557,  42046,  5),   # 8/8 (V01555.2 53845, 54334)
    (41608,  42046,  5),   # 8/8, 4851 reads (dominant EBNA2 alt-splice) (V01555.2 53896, 54334)
    (41629,  42046,  5),   # 7/8 (V01555.2 53917, 54334)
    (41688,  42046,  5),   # 8/8 (V01555.2 53976, 54334)
    (41696,  42046,  5),   # 8/8 (V01555.2 53984, 54334)
    (41707,  42046,  5),   # 8/8 (V01555.2 53995, 54334)
    (41791,  42046,  5),   # 8/8 (V01555.2 54079, 54334)
    (41903,  42046,  5),   # 7/8 (V01555.2 54191, 54334)
    # BART region alternative short splices
    (124155, 124381, 5),   # V01555.2 136443, 136669
    (124537, 124951, 5),   # V01555.2 136825, 137239
    (155549, 155631, 5),   # V01555.2 156007, 156089
    (158508, 158624, 5),   # RPMS1 alt donor -> exon 5 (V01555.2 158966, 159082)
    (159610, 159780, 5),   # V01555.2 160068, 160238
]
# --------------------------------------------------------------------------
# Liftover: the targets above are NC_007605 coordinates, but the current
# substrate (star_RESCUE) aligns to V01555.2.
#
# THE OFFSET IS NOT A CONSTANT. The chain has four blocks and the
# BART/RPMS1/LMP1 region shifts by -458, not -12,288, so a flat offset silently
# misses RPMS1. Measured on the Raji fixture: the NC list keeps 65 short-intron
# reads where the lifted list keeps 147 (2.26x). The two biggest losses are
# latency-defining -- EBNA-LP terminal acceptor Y1/Y2 (n=70) and RPMS1 exon 3-4
# (n=12) -- because a sub-MIN_N_GAP intron that misses this list is DROPPED
# before anything can classify it.
# --------------------------------------------------------------------------
_CHAIN_PATH = _PACKAGE_DIR / "reference" / "v01555_to_nc007605.chain.tsv"


def _load_chain():
    """[(nc_start, nc_end, offset)] where ``nc = v01555 + offset``."""
    blocks = []
    try:
        for line in _CHAIN_PATH.read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            _vs, _ve, ns, ne, off = (int(x) for x in parts[:5])
            blocks.append((ns, ne, off))
    except (OSError, ValueError):
        return []
    return blocks


_CHAIN = _load_chain()


def nc_to_v01555(coord):
    """Lift an NC_007605 coordinate into V01555.2, or None if unmappable.

    Returns None rather than guessing: V01555.2 12,160-47,613 has no NC
    counterpart, and inventing one would place a junction target at a
    fabricated locus.
    """
    for ns, ne, off in _CHAIN:
        if ns <= coord <= ne:
            return coord - off
    return None


def _expand(targets):
    out = set()
    for d, a, tol in targets:
        for dd in range(d - tol, d + tol + 1):
            for aa in range(a - tol, a + tol + 1):
                out.add((dd, aa))
    return out


def _lift_targets(targets):
    """Lift the NC target list into V01555.2, dropping unmappable entries."""
    lifted = []
    for d, a, tol in targets:
        dv, av = nc_to_v01555(d), nc_to_v01555(a)
        if dv is not None and av is not None:
            lifted.append((dv, av, tol))
    return lifted


# Pre-compute per build; a read is matched against its OWN genome's targets.
_SHORT_INTRON_SET = _expand(SHORT_INTRON_TARGETS)            # NC_007605
_SHORT_INTRON_SET_V01555 = _expand(_lift_targets(SHORT_INTRON_TARGETS))

_SHORT_INTRON_SETS = {
    "NC_007605.1": _SHORT_INTRON_SET,
    "NC_007605": _SHORT_INTRON_SET,
    "V01555.2": _SHORT_INTRON_SET_V01555,
    # EBV_DEL / V01555_TRJUNC are separate short contigs in the rescue build
    # with their own coordinate frames; no targets were ever derived on them,
    # so they legitimately match nothing rather than borrowing V01555.2's.
}


def is_targeted_short_intron(start_1based: int, end_1based: int,
                             contig: str = None) -> bool:
    """True if an intron at (start, end) matches a short-intron target.

    Args:
        contig: The read's own contig. Targets are matched against THAT
            genome's coordinate frame. ``None`` falls back to the NC_007605
            list, preserving the pre-1.9.1 behaviour for callers that have no
            contig to offer.
    """
    if contig is None:
        return (start_1based, end_1based) in _SHORT_INTRON_SET
    targets = _SHORT_INTRON_SETS.get(contig)
    if targets is None:
        base = str(contig).split(".")[0]
        for k, v in _SHORT_INTRON_SETS.items():
            if k.split(".")[0] == base:
                targets = v
                break
    if targets is None:
        return False
    return (start_1based, end_1based) in targets

# Cohort registry for built-in --cohort shortcuts. Empty in the public
# release; users supply their own configuration via --config <yaml> or
# extend this dict locally with their cluster paths.
COHORTS = {}

# Per-barcode CSV schema written by BOTH the ad-hoc cohort CLI (`main()`,
# below) and the standard-path production stage (`run_splice_scan`, used by
# `rebveal._run.run_pipeline`). `_call_internal.py`'s `scanner_csv` reader
# (its `CFG['splice_scanner_csv']` contract) depends on this EXACT field
# list -- keep both writers pinned to this one constant rather than letting
# them drift.
SCANNER_CSV_FIELDS = [
    'sample', 'barcode', 'cell_key', 'canonical_spliced',
    'noncanonical_spliced', 'total_spliced', 'mapq255_canonical',
    'total_ebv_reads', 'mapq255_total', 'genes_canonical',
    'junction_coords', 'junction_read_counts', 'is_known_cell', 'is_b_cell',
]


# ---------------------------------------------------------------------------
# Gene name mapping (GenBank accession -> common name)
# ---------------------------------------------------------------------------
GENBANK_TO_GENE = {
    'CAA24862.1': 'EBNA-LP_exon',
    'CAA24863.1': 'BWRF1', 'CAA24864.1': 'BWRF1', 'CAA24865.1': 'BWRF1',
    'CAA24866.1': 'BWRF1', 'CAA24867.1': 'BWRF1', 'CAA24868.1': 'BWRF1',
    'CAA24869.1': 'BWRF1', 'CAA24870.1': 'BWRF1', 'CAA24871.1': 'BWRF1',
    'CAA24872.1': 'BWRF1', 'CAA24873.1': 'BWRF1', 'CAA24874.1': 'BWRF1',
    'CAA24875.1': 'BWRF1',
    'CAB56339.1': 'BYRF1_EBNA2', 'CAA24877.1': 'BYRF1_EBNA2',
    'CAA24878.1': 'BHRF1',
    'CAA24879.1': 'BFLF2', 'CAA24880.1': 'BFLF1',
    'CAA24838.1': 'BFRF1', 'CAA24839.1': 'BFRF2', 'CAA24840.1': 'BFRF3',
    'CAA24841.1': 'BPLF1', 'CAA24842.1': 'BOLF1', 'CAA24843.1': 'BORF1',
    'CAA24844.1': 'BORF2', 'CAA24845.1': 'BaRF1', 'CAA24846.1': 'BMRF1',
    'CAB56340.1': 'BMRF2', 'CAA24848.1': 'BMLF1', 'CAA24849.1': 'BSLF2_BMLF1',
    'CAA24850.1': 'BSRF1', 'CAA24851.1': 'BLLF3', 'CAA24852.1': 'BLRF1',
    'CAA24853.1': 'BLRF2', 'CAA24854.1': 'BLLF1',
    'CAA24856.1': 'BKRF2', 'CAB56341.1': 'BKRF3', 'CAA24794.1': 'BKRF4',
    'CAA24795.1': 'BBRF1', 'CAA24796.1': 'BBRF2', 'CAA24797.1': 'BBLF4',
    'CAA24798.1': 'BBRF3', 'CAA24799.1': 'BBLF2_BBLF3', 'CAA24800.1': 'BBLF1',
    'CAA24801.1': 'BGLF5', 'CAA24802.1': 'BGLF4', 'CAA24803.1': 'BGLF3',
    'CAA24804.1': 'BGLF3.5', 'CAA24805.1': 'BGLF2', 'CAA24806.1': 'BGLF1',
    'CAA24807.1': 'BDLF4', 'CAA24808.1': 'BDLF3', 'CAA24809.1': 'BDLF2',
    'CAA24810.1': 'BDLF1', 'CAA24811.1': 'BcLF1', 'CAA24812.1': 'BcRF1',
    'CAA24813.1': 'BTRF1', 'CAA24814.1': 'BXLF2', 'CAA24815.1': 'BXLF1',
    'CAA24816.1': 'BXRF1', 'CAA24817.1': 'BVRF1', 'CAA24818.1': 'BVRF2',
    'CAA24819.1': 'BVLF1',
    'CAA24820.1': 'BILF1', 'CAA24821.1': 'BILF2',
    'CAA24822.1': 'BALF5', 'CAA24823.1': 'BALF4', 'CAA24824.1': 'BALF3',
    'CAA24825.1': 'BALF2', 'CAA24826.1': 'BALF1',
    'CAA24827.1': 'BARF0', 'CAA24828.1': 'BARF1',
    'CAA24829.1': 'BNLF2a', 'CAA24830.1': 'BNLF2b',
    'CAA24831.1': 'LMP1', 'CAA24832.1': 'LMP2A', 'CAA24833.1': 'LMP2B',
    'EBNA3B_EBNA4A_latent_protein': 'EBNA3B',
    'EBNA3C_EBNA_4B_latent_protein': 'EBNA3C',
    'CAA24860.1': 'BZLF1', 'CAA24861.1': 'BRLF1',
    'CAA24835.1': 'BNRF1', 'CAA24836.1': 'BCRF1', 'CAA24837.1': 'BCRF2',
    'EBER1': 'EBER1', 'EBER2': 'EBER2',
}

INTERGENIC_GENE = 'EBV_intergenic_1'


def get_gene_name(genbank_id):
    return GENBANK_TO_GENE.get(genbank_id, genbank_id)


# ---------------------------------------------------------------------------
# GTF loading
# ---------------------------------------------------------------------------
def load_gtf(gtf_path):
    """Load exon records as ``(start, end, gene_name, strand, contig)``.

    The contig (``fields[0]``) used to be discarded. With a single-contig
    NC_007605 GTF that was harmless; on the star_RESCUE build (V01555.2 +
    EBV_DEL + V01555_TRJUNC) it merged three genomes into one coordinate
    space, so a read at V01555.2:5,000 collected gene names from whatever
    spanned 5,000 on any contig. Pass ``contig=`` to
    :func:`find_overlapping_genes_range` to filter; omitting it preserves the
    old match-everything behaviour for existing single-contig callers.
    """
    genes = []
    with open(gtf_path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9 or fields[2] != 'exon':
                continue
            contig = fields[0]
            start = int(fields[3])
            end = int(fields[4])
            strand = fields[6]
            attrs = fields[8]
            gene_name = None
            for attr in attrs.split(';'):
                attr = attr.strip()
                if attr.startswith('gene_name'):
                    gene_name = attr.split('"')[1]
                    break
            if gene_name:
                genes.append((start, end, gene_name, strand, contig))
    genes.sort(key=lambda x: x[0])
    return genes


def _same_contig(a, b):
    """Compare contig names tolerating a versioned suffix.

    BAM headers and GTFs disagree on ``NC_007605`` vs ``NC_007605.1`` often
    enough that an exact match would silently drop every gene.
    """
    if a == b:
        return True
    return a.split('.')[0] == b.split('.')[0]


def find_overlapping_genes_range(start, end, genes, contig=None):
    """Find genes overlapping a 1-based [start, end] range.

    Args:
        contig: Restrict to genes on this contig. ``None`` (the default)
            matches every contig, which is the pre-existing behaviour and is
            correct only for a single-contig reference. On a multi-contig
            build, leaving it ``None`` reports genes from other genomes.
    """
    overlapping = []
    for rec in genes:
        g_start, g_end, gene_name, g_strand = rec[0], rec[1], rec[2], rec[3]
        g_contig = rec[4] if len(rec) > 4 else None
        if gene_name == INTERGENIC_GENE:
            continue
        if g_start > end:
            break
        if contig is not None and g_contig is not None \
                and not _same_contig(g_contig, contig):
            continue
        if g_end >= start:
            overlapping.append(get_gene_name(gene_name))
    return overlapping


# ---------------------------------------------------------------------------
# Reference loading and splice site checking
# ---------------------------------------------------------------------------
def load_reference(fasta_path, contig):
    """Load entire EBV reference sequence into memory for fast lookups."""
    ref = pysam.FastaFile(fasta_path)
    seq = ref.fetch(contig).upper()
    ref.close()
    print(f"  Loaded reference: {contig} ({len(seq):,} bp)")
    return seq


def resolve_contig_seq(ref_seq, contig):
    """Pick the sequence for ``contig`` out of ``ref_seq``.

    ``ref_seq`` may be a plain ``str`` (one contig, the historic form -- always
    returned as-is) or a mapping of ``{contig: sequence}`` for a multi-contig
    build. Returns ``''`` when the mapping has no entry for the contig, which
    makes :func:`check_splice_site` report ``out-of-bounds`` rather than
    scoring the junction against some other genome's bases.
    """
    if not isinstance(ref_seq, Mapping):
        return ref_seq
    if contig in ref_seq:
        return ref_seq[contig]
    for k, v in ref_seq.items():
        if _same_contig(k, contig):
            return v
    return ''


def check_splice_site(ref_seq, intron_start, intron_end, read_is_reverse):
    """Check if an intron has canonical splice site dinucleotides.

    Coordinates are 0-based: intron spans [intron_start, intron_end).
    Donor = first 2 bases of intron, acceptor = last 2 bases of intron.

    Forward strand splicing: donor=GT, acceptor=AG
    Reverse strand splicing: donor=CT, acceptor=AC (reverse complement of GT-AG)
    Minor forward: donor=GC, acceptor=AG
    Minor reverse: donor=CT, acceptor=GC (reverse complement of GC-AG)

    Returns: (is_canonical, donor_dinuc, acceptor_dinuc, splice_type)
      splice_type: 'GT-AG', 'GC-AG', 'CT-AC', 'CT-GC', or 'non-canonical'
    """
    genome_len = len(ref_seq)

    # Bounds check
    if intron_start < 0 or intron_end > genome_len or intron_end - intron_start < 4:
        return (False, '??', '??', 'out-of-bounds')

    donor = ref_seq[intron_start:intron_start + 2]
    acceptor = ref_seq[intron_end - 2:intron_end]

    # Forward strand: GT-AG (canonical) or GC-AG (minor)
    if donor == 'GT' and acceptor == 'AG':
        return (True, donor, acceptor, 'GT-AG')
    if donor == 'GC' and acceptor == 'AG':
        return (True, donor, acceptor, 'GC-AG')

    # Reverse strand: CT-AC (canonical) or CT-GC (minor)
    # These are the reverse complement of GT-AG and GC-AG when the gene
    # is on the minus strand but STAR aligns to the plus strand reference.
    if donor == 'CT' and acceptor == 'AC':
        return (True, donor, acceptor, 'CT-AC')
    if donor == 'CT' and acceptor == 'GC':
        return (True, donor, acceptor, 'CT-GC')

    return (False, donor, acceptor, 'non-canonical')


# ---------------------------------------------------------------------------
# Read processing
# ---------------------------------------------------------------------------
def get_barcode(read):
    try:
        cb = read.get_tag('CB')
        if cb != '-':
            return cb
    except KeyError:
        pass
    try:
        return read.get_tag('CR')
    except KeyError:
        return None


def extract_splice_junctions(read, ref_seq):
    """Extract all qualifying N-gap splice junctions from a read.

    Returns list of dicts, one per qualifying N gap:
      {intron_start, intron_end, gap_length, left_m, right_m,
       is_canonical, donor, acceptor, splice_type}

    Only returns junctions where N gap >= MIN_N_GAP and flanking M >= MIN_M_BP.
    """
    ct = read.cigartuples
    if ct is None:
        return []

    junctions = []
    ref_pos = read.reference_start  # 0-based

    for i, (op, length) in enumerate(ct):
        if op == 3:
            # 1-based intron coords: ref_pos is 0-based start of N, so intron
            # is (ref_pos+1, ref_pos+length) in 1-based closed-interval form.
            is_long_enough = length >= MIN_N_GAP
            is_targeted = (length < MIN_N_GAP) and is_targeted_short_intron(
                ref_pos + 1, ref_pos + length,
                contig=getattr(read, "reference_name", None))
            if not (is_long_enough or is_targeted):
                if op in (0, 2, 3, 7, 8):
                    ref_pos += length
                continue
            # Check flanking M blocks
            left_m = 0
            for j in range(i - 1, -1, -1):
                if ct[j][0] == 0:  # M
                    left_m = ct[j][1]
                    break
            right_m = 0
            for j in range(i + 1, len(ct)):
                if ct[j][0] == 0:  # M
                    right_m = ct[j][1]
                    break

            if left_m >= MIN_M_BP and right_m >= MIN_M_BP:
                intron_start = ref_pos  # 0-based start of intron
                intron_end = ref_pos + length  # 0-based exclusive end

                is_canon, donor, acceptor, stype = check_splice_site(
                    resolve_contig_seq(ref_seq,
                                       getattr(read, 'reference_name', None)),
                    intron_start, intron_end, read.is_reverse
                )

                junctions.append({
                    'intron_start': intron_start,
                    'intron_end': intron_end,
                    'gap_length': length,
                    'left_m': left_m,
                    'right_m': right_m,
                    'is_canonical': is_canon,
                    'donor': donor,
                    'acceptor': acceptor,
                    'splice_type': stype,
                })

        # Advance reference position for reference-consuming ops
        if op in (0, 2, 3, 7, 8):  # M, D, N, =, X
            ref_pos += length

    return junctions


# ---------------------------------------------------------------------------
# Metadata loading
# ---------------------------------------------------------------------------
def load_metadata(cohort, config):
    """Load metadata CSV. Returns dict: cell_key -> {'is_b_cell': bool}

    Auto-detects column format:
      - cell column (DM, RITUX, CART, BCMA)
      - sample + barcode columns
      - sample_id/orig.ident + barcode/barcode_only (TWIST)
    """
    meta = {}
    suffix = config.get('barcode_suffix', '')
    csv_path = config['metadata_csv']
    if not os.path.exists(csv_path):
        print(f"  WARNING: metadata CSV not found: {csv_path}")
        return meta

    # For cohorts with sample filtering (TWIST metadata has all cohorts)
    valid_samples = set(config.get('samples', []))

    with open(csv_path) as f:
        reader = csv.DictReader(f)
        headers = reader.fieldnames

        # Auto-detect format
        has_cell = 'cell' in headers
        has_sample_bc = 'sample' in headers and 'barcode' in headers

        # TWIST format: sample_id/orig.ident + barcode/barcode_only
        twist_sample_col, twist_bc_col = None, None
        if not has_cell and not has_sample_bc:
            for sc in ['sample_id', 'orig.ident']:
                if sc in headers:
                    twist_sample_col = sc
                    break
            for bc in ['barcode_only', 'barcode']:
                if bc in headers:
                    twist_bc_col = bc
                    break

        # Auto-detect B cell / celltype column
        bcell_col = None
        for col in ['is_b_cell', 'is_bcell']:
            if col in headers:
                bcell_col = col
                break
        celltype_col = None
        if not bcell_col:
            for col in ['celltype', 'cell_type']:
                if col in headers:
                    celltype_col = col
                    break

        for row in reader:
            if has_cell:
                cell_raw = row['cell'].strip().strip('"')
                # Rebuild key with correct suffix
                bc_bare = cell_raw
                if cell_raw.endswith('-1'):
                    bc_bare = cell_raw[:-2]
                cell_key = f"{bc_bare}{suffix}"
            elif has_sample_bc:
                sample = row['sample'].strip()
                bc = row['barcode'].strip()
                bc_bare = bc[:-2] if bc.endswith('-1') else bc
                cell_key = f"{sample}_{bc_bare}{suffix}"
            elif twist_sample_col and twist_bc_col:
                sample = row[twist_sample_col].strip()
                bc = row[twist_bc_col].strip()
                if valid_samples and sample not in valid_samples:
                    continue
                bc_bare = bc[:-2] if bc.endswith('-1') else bc
                cell_key = f"{sample}_{bc_bare}{suffix}"
            else:
                continue

            if bcell_col:
                is_b = row[bcell_col].strip() in ('True', 'TRUE', 'true', '1')
            elif celltype_col:
                ct = row[celltype_col].strip().lower()
                is_b = 'b cell' in ct or 'b_cell' in ct or ct.startswith('b ')
            else:
                is_b = True

            meta[cell_key] = {'is_b_cell': is_b}

    n_bcells = sum(1 for v in meta.values() if v['is_b_cell'])
    print(f"  Loaded {len(meta):,} cells from metadata ({n_bcells:,} B cells)")
    return meta


def make_cell_key(sample, barcode, suffix):
    """Build cell key from sample + BAM barcode to match v9 caller format.

    Always strips -1 from the BAM barcode (if present), then appends the
    cohort's barcode_suffix. This ensures keys match v9's
    key_to_splice_cellkey() output exactly.
    """
    bc_bare = barcode[:-2] if barcode.endswith('-1') else barcode
    return f"{sample}_{bc_bare}{suffix}"


# ---------------------------------------------------------------------------
# Cohort registry
# ---------------------------------------------------------------------------
# Empty in the public release; users register their own cohort entries by
# extending this dict locally (or by loading from a YAML config). Each entry
# must provide:
#   samples         list[str]   sample identifiers
#   bam_pattern     str         BAM path template with `{sample}` placeholder
#   metadata_csv    str         per-cell metadata CSV path
#   barcode_suffix  str         optional suffix appended to barcodes
#
# When `EBV_COHORT` is set and `SAMPLE` (and optionally `BAM`) environment
# variables are also set, the run is restricted to that one sample and writes
# per-sample output files, letting SLURM array tasks fan out one sample per
# task without overwriting each other's CSVs.
COHORT_CONFIG = {}


# ---------------------------------------------------------------------------
# Standard-path production stage (rebveal._run.run_pipeline)
# ---------------------------------------------------------------------------
# `main()` above is the ad-hoc multi-sample cohort CLI, driven by the (empty,
# public-release) `COHORT_CONFIG` registry + `EBV_COHORT` env var, and reads
# a metadata CSV to annotate `is_known_cell`/`is_b_cell`. The standard
# `rebveal run` pipeline has neither: it needs one function that scans every
# sample's `ebv_only.bam` (the EBV-subset BAM `rebveal align` already writes
# -- see cli.py's `align` command) and writes
# `<outdir>/splice/splice_scanner.csv`, no cohort registry or metadata CSV
# required. `scan_sample_bam` mirrors `main()`'s per-BAM read loop exactly
# (same MIN_M_BP=20 anchor guard via `extract_splice_junctions`, same
# canonical-motif check, same two-pass total-read-count accounting), just
# scoped to one BAM with no metadata lookups.


def scan_sample_bam(bam_path, sample, ref_seq, gtf_genes, bc_data, suffix=""):
    """Scan one sample's EBV-subset BAM, updating `bc_data` in place.

    `bc_data` is a ``{cell_key: {...}}`` dict shared across samples (same
    shape as `main()`'s local `bc_data`); entries are created only for
    barcodes with >=1 qualifying splice-junction read (canonical or not) --
    same convention `main()` uses, since `_call_internal.py`'s scanner-CSV
    reader only needs cells with actual splice evidence.

    A missing or empty BAM (e.g. a sample whose `align` stage was stubbed or
    skipped) is treated as "no splice evidence" and skipped rather than
    raised, so one sample's absent BAM doesn't fail the whole cohort scan.

    Returns the number of qualifying (junction-bearing) reads scanned in
    this BAM, for caller-side logging.
    """
    if not os.path.exists(bam_path) or os.path.getsize(bam_path) == 0:
        return 0
    if not os.path.exists(bam_path + ".bai"):
        pysam.index(bam_path)

    sample_bc_total = defaultdict(lambda: {'total': 0, 'mapq255': 0})
    n_spliced = 0
    bam = pysam.AlignmentFile(bam_path, "rb")
    try:
        for read in bam.fetch():
            if read.cigartuples is None:
                continue
            bc = get_barcode(read)
            if bc is None:
                continue

            sample_bc_total[bc]['total'] += 1
            if read.mapping_quality == 255:
                sample_bc_total[bc]['mapq255'] += 1

            junctions = extract_splice_junctions(read, ref_seq)
            if not junctions:
                continue
            n_spliced += 1

            all_canonical = all(j['is_canonical'] for j in junctions)
            genes_hit = set()
            for block_start, block_end in read.get_blocks():
                for g in find_overlapping_genes_range(
                        block_start + 1, block_end, gtf_genes,
                        contig=read.reference_name):
                    genes_hit.add(g)

            cell_key = make_cell_key(sample, bc, suffix)
            if cell_key not in bc_data:
                bc_data[cell_key] = {
                    'sample': sample,
                    'barcode': bc,
                    'canonical_reads': [],
                    'noncanonical_reads': [],
                    'total_ebv': 0,
                    'mapq255_total': 0,
                }
            read_info = {
                'mapq': read.mapping_quality,
                'genes': genes_hit,
                'junctions': [(j['intron_start'], j['intron_end']) for j in junctions],
                'splice_types': [j['splice_type'] for j in junctions],
            }
            if all_canonical:
                bc_data[cell_key]['canonical_reads'].append(read_info)
            else:
                bc_data[cell_key]['noncanonical_reads'].append(read_info)
    finally:
        bam.close()

    # Merge total EBV read counts (ALL reads with a valid barcode, not just
    # spliced ones) into bc_data -- same two-pass accounting as `main()`.
    for bc, counts in sample_bc_total.items():
        cell_key = make_cell_key(sample, bc, suffix)
        if cell_key in bc_data:
            bc_data[cell_key]['total_ebv'] += counts['total']
            bc_data[cell_key]['mapq255_total'] += counts['mapq255']

    return n_spliced


def build_scanner_rows(bc_data):
    """Build per-barcode summary rows from `bc_data` (same derivation as
    `main()`'s "Build per-barcode summary rows" section), minus the
    metadata-derived `is_known_cell`/`is_b_cell` flags -- always False here,
    since the standard-path stage has no metadata CSV to consult."""
    rows = []
    for cell_key, data in bc_data.items():
        canon = data['canonical_reads']
        noncanon = data['noncanonical_reads']
        n_canonical = len(canon)
        n_noncanonical = len(noncanon)

        mapq255_canonical = sum(1 for r in canon if r['mapq'] == 255)

        canon_genes = set()
        for r in canon:
            canon_genes.update(r['genes'])

        # Reads PER junction, not just the distinct junctions. The caller's
        # splice-certain tier gates on the read support of the one junction it
        # promotes a cell on, and a set throws exactly that number away.
        canon_junctions = Counter()
        for r in canon:
            for jc in r['junctions']:
                canon_junctions[jc] += 1
        junction_str = '|'.join(f"{s}-{e}" for s, e in sorted(canon_junctions))
        junction_counts_str = '|'.join(
            f"{s}-{e}:{canon_junctions[(s, e)]}" for s, e in sorted(canon_junctions))

        rows.append({
            'sample': data['sample'],
            'barcode': data['barcode'],
            'cell_key': cell_key,
            'canonical_spliced': n_canonical,
            'noncanonical_spliced': n_noncanonical,
            'total_spliced': n_canonical + n_noncanonical,
            'mapq255_canonical': mapq255_canonical,
            'total_ebv_reads': data['total_ebv'],
            'mapq255_total': data['mapq255_total'],
            'genes_canonical': '|'.join(sorted(canon_genes)),
            'junction_coords': junction_str,
            'junction_read_counts': junction_counts_str,
            'is_known_cell': False,
            'is_b_cell': False,
        })

    rows.sort(key=lambda x: (-x['canonical_spliced'], -x['total_spliced']))
    return rows


def write_scanner_csv(rows, out_csv):
    """Write `rows` to `out_csv` using `SCANNER_CSV_FIELDS` -- the EXACT
    schema `_call_internal.py`'s `scanner_csv` reader expects."""
    out_dir = os.path.dirname(out_csv)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(out_csv, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=SCANNER_CSV_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def load_reference_multi(fasta_paths, wanted=None):
    """Load every contig from one or more FASTAs into ``{contig: sequence}``.

    The star_RESCUE substrate is three contigs across three files (V01555.2,
    EBV_DEL, V01555_TRJUNC). Loading only the first is a measured defect: it
    skipped about two thirds of one real library's EBV reads. Loading one contig and using it for all
    three is worse -- it scores junctions against the wrong genome silently.

    Args:
        fasta_paths: One path or an iterable of paths.
        wanted: Optional contig allow-list; ``None`` loads everything present.
    """
    if isinstance(fasta_paths, (str, _Path)):
        fasta_paths = [fasta_paths]
    seqs = {}
    for fp in fasta_paths:
        fp = str(fp)
        if not _os.path.exists(fp):
            continue
        fa = pysam.FastaFile(fp)
        try:
            for contig in fa.references:
                if wanted is not None and not any(
                        _same_contig(contig, w) for w in wanted):
                    continue
                if contig not in seqs:
                    seqs[contig] = fa.fetch(contig).upper()
        finally:
            fa.close()
    print(f"  Loaded reference: {len(seqs)} contig(s) "
          f"({', '.join(f'{k} {len(v):,}bp' for k, v in seqs.items())})")
    return seqs


def run_splice_scan(bam_paths, out_csv, suffix="", ref_set=None):
    """Standard-path splice-scan stage: scan every sample's `ebv_only.bam`
    and write `<outdir>/splice/splice_scanner.csv`.

    This is the function `rebveal._run.run_pipeline` calls (via its
    `_splice_scan` thin wrapper) after the `align` stage and before `build`.
    Without it, `_call_internal.py` never finds a `splice_scanner.csv` on
    the standard path, `HAS_SPLICE_SCANNER` stays False, and the
    splice-certain tier (+ EBNA1 splice corroboration) never fires --
    see the module-level rationale above.

    Args:
        bam_paths: ``[(sample_name, ebv_only_bam_path), ...]``.
        out_csv: destination CSV path (parent directory created if needed).
        suffix: optional barcode suffix (see `make_cell_key`); '' matches
            `_call_internal.py`'s `--config` path (`BARCODE_SUFFIX = ''`).
        ref_set: A :class:`rebveal._reference_set.ReferenceSet` resolved from
            the BAM's own contigs. ``None`` falls back to the packaged
            NC_007605 module defaults, which is correct ONLY for an NC_007605
            BAM -- on a star_RESCUE BAM it decides `is_canonical` and gene
            membership from a different assembly.

    Returns:
        Number of per-barcode rows written (cells with >=1 qualifying
        splice-junction read).
    """
    if ref_set is not None:
        ref_seq = load_reference_multi(ref_set.fasta or [EBV_FASTA],
                                       wanted=ref_set.contigs)
        gtf_genes = load_gtf(ref_set.gtf)
        print(f"  [splice-scan] reference build {ref_set.build!r}")
    else:
        # No resolved set: load every contig in the packaged FASTA keyed by
        # name, so a multi-contig substrate is still scored against its own
        # sequence rather than one pinned contig's.
        ref_seq = (load_reference_multi([EBV_FASTA])
                   or load_reference(EBV_FASTA, CONTIG_NAME))
        gtf_genes = load_gtf(GTF_PATH)
    bc_data = {}
    for sample, bam_path in bam_paths:
        n = scan_sample_bam(bam_path, sample, ref_seq, gtf_genes, bc_data, suffix=suffix)
        if n == 0:
            print(f"  [splice-scan] {sample}: no qualifying splice reads "
                  f"in {bam_path} (missing/empty BAM or none found)")
    rows = build_scanner_rows(bc_data)
    write_scanner_csv(rows, out_csv)
    print(f"  [splice-scan] wrote {len(rows)} rows to {out_csv}")
    return len(rows)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    cohort = os.environ.get('EBV_COHORT', '').lower()
    if cohort not in COHORT_CONFIG:
        print(f"ERROR: EBV_COHORT must be one of: {list(COHORT_CONFIG.keys())}")
        print(f"  Got: '{cohort}'")
        sys.exit(1)

    config = COHORT_CONFIG[cohort]
    samples = config['samples']

    # SLURM array job override: if SAMPLE env var is set, restrict to that
    # single sample so each array task does exactly one. If BAM env var is
    # also set, override the BAM path pattern for that single sample.
    env_sample = os.environ.get('SAMPLE')
    env_bam = os.environ.get('BAM')
    if env_sample:
        if env_sample not in samples:
            print(f"ERROR: SAMPLE='{env_sample}' is not in cohort '{cohort}'.")
            print(f"  Valid samples: {samples}")
            sys.exit(1)
        samples = [env_sample]
        if env_bam:
            config = dict(config)
            config['bam_paths'] = {env_sample: env_bam}
        print(f"[SLURM array mode] processing single sample: {env_sample}")

    print("=" * 70)
    print(f"Splice-Site-Aware EBV Scanner: {cohort.upper()}")
    print(f"  Samples: {len(samples)}")
    print(f"  Reference: {EBV_FASTA}")
    print(f"  GTF: {GTF_PATH}")
    print(f"  Min M block: {MIN_M_BP}bp, Min N gap: {MIN_N_GAP}bp")
    print("=" * 70)

    os.makedirs(OUT_DIR, exist_ok=True)

    # Load reference genome
    print(f"\nLoading EBV reference...")
    # Load every contig in the FASTA, keyed by name, so a multi-contig
    # substrate is scored against its own sequence rather than one pinned
    # contig's. `extract_splice_junctions` resolves per read.
    ref_seq = load_reference_multi([EBV_FASTA]) or load_reference(EBV_FASTA, CONTIG_NAME)

    # Load GTF
    gtf_genes = load_gtf(GTF_PATH)
    print(f"Loaded {len(gtf_genes)} GTF exon features")

    # Load metadata
    print(f"\nLoading metadata...")
    metadata = load_metadata(cohort, config)

    # -----------------------------------------------------------------------
    # Per-barcode accumulators
    # -----------------------------------------------------------------------
    # bc_data[cell_key] = {
    #   'sample', 'barcode',
    #   'canonical_reads': [list of read info dicts],
    #   'noncanonical_reads': [list],
    #   'total_ebv': int, 'mapq255_total': int
    # }
    bc_data = {}

    # Junction frequency: (intron_start, intron_end) -> {barcodes: set, n_reads: int,
    #     splice_type: str, donor: str, acceptor: str}
    junction_freq = defaultdict(lambda: {
        'barcodes': set(), 'n_reads': 0,
        'splice_type': None, 'donor': None, 'acceptor': None
    })

    grand_total_reads = 0
    grand_spliced = 0
    grand_canonical = 0
    grand_noncanonical = 0

    suffix = config.get('barcode_suffix', '')

    # -----------------------------------------------------------------------
    # Scan samples
    # -----------------------------------------------------------------------
    for sample in samples:
        if 'bam_paths' in config:
            bam_path = config['bam_paths'][sample]
        else:
            bam_path = config['bam_pattern'].format(sample=sample)

        # Fallback BAM path (e.g. star_aligned_v2 -> star_aligned)
        if not os.path.exists(bam_path) and 'bam_fallback' in config:
            bam_path = config['bam_fallback'].format(sample=sample)

        print(f"\n{'=' * 60}")
        print(f"Sample: {sample}")
        print(f"  BAM: {bam_path}")

        if not os.path.exists(bam_path) or os.path.getsize(bam_path) == 0:
            print(f"  WARNING: BAM not found or empty, skipping!")
            continue

        if not os.path.exists(bam_path + ".bai"):
            print("  Indexing BAM...")
            pysam.index(bam_path)

        bam = pysam.AlignmentFile(bam_path, "rb")

        # Track total reads per barcode for this sample
        sample_bc_total = defaultdict(lambda: {'total': 0, 'mapq255': 0})

        n_total = 0
        n_spliced_reads = 0
        n_canonical_reads = 0
        n_noncanonical_reads = 0

        for read in bam.fetch():
            n_total += 1
            if n_total % 5_000_000 == 0:
                print(f"    ... {n_total:,} reads, {n_spliced_reads:,} spliced "
                      f"({n_canonical_reads:,} canonical, {n_noncanonical_reads:,} non-canonical)")

            if read.cigartuples is None:
                continue

            bc = get_barcode(read)
            if bc is None:
                continue

            sample_bc_total[bc]['total'] += 1
            if read.mapping_quality == 255:
                sample_bc_total[bc]['mapq255'] += 1

            # Extract qualifying splice junctions
            junctions = extract_splice_junctions(read, ref_seq)
            if not junctions:
                continue

            n_spliced_reads += 1

            # Classify: a read is "canonical" if ALL its qualifying junctions
            # have canonical splice sites. If any junction is non-canonical,
            # the whole read is non-canonical.
            all_canonical = all(j['is_canonical'] for j in junctions)

            # Get genes overlapping M blocks
            genes_hit = set()
            for block_start, block_end in read.get_blocks():
                raw_genes = find_overlapping_genes_range(
                    block_start + 1, block_end, gtf_genes
                )
                for g in raw_genes:
                    genes_hit.add(g)

            cell_key = make_cell_key(sample, bc, suffix)

            # Initialize barcode entry if needed
            if cell_key not in bc_data:
                bc_data[cell_key] = {
                    'sample': sample,
                    'barcode': bc,
                    'canonical_reads': [],
                    'noncanonical_reads': [],
                    'total_ebv': 0,
                    'mapq255_total': 0,
                }

            read_info = {
                'mapq': read.mapping_quality,
                'genes': genes_hit,
                'junctions': [(j['intron_start'], j['intron_end']) for j in junctions],
                'splice_types': [j['splice_type'] for j in junctions],
            }

            if all_canonical:
                n_canonical_reads += 1
                bc_data[cell_key]['canonical_reads'].append(read_info)
            else:
                n_noncanonical_reads += 1
                bc_data[cell_key]['noncanonical_reads'].append(read_info)

            # Update junction frequency table
            for j in junctions:
                jkey = (j['intron_start'], j['intron_end'])
                jf = junction_freq[jkey]
                jf['barcodes'].add(cell_key)
                jf['n_reads'] += 1
                jf['splice_type'] = j['splice_type']
                jf['donor'] = j['donor']
                jf['acceptor'] = j['acceptor']

        bam.close()

        # Merge total read counts into bc_data
        for bc, counts in sample_bc_total.items():
            cell_key = make_cell_key(sample, bc, suffix)
            if cell_key in bc_data:
                bc_data[cell_key]['total_ebv'] += counts['total']
                bc_data[cell_key]['mapq255_total'] += counts['mapq255']

        grand_total_reads += n_total
        grand_spliced += n_spliced_reads
        grand_canonical += n_canonical_reads
        grand_noncanonical += n_noncanonical_reads

        print(f"  Total reads: {n_total:,}")
        print(f"  Spliced reads: {n_spliced_reads:,}")
        print(f"    Canonical (GT-AG/GC-AG): {n_canonical_reads:,}")
        print(f"    Non-canonical (chimera?): {n_noncanonical_reads:,}")
        print(f"  Unique barcodes w/ splicing: "
              f"{sum(1 for k, v in bc_data.items() if v['sample'] == sample and (v['canonical_reads'] or v['noncanonical_reads'])):,}")

    # -----------------------------------------------------------------------
    # Build per-barcode summary rows
    # -----------------------------------------------------------------------
    print(f"\n{'=' * 70}")
    print(f"COHORT SUMMARY: {cohort.upper()}")
    print(f"{'=' * 70}")
    print(f"Total reads scanned:         {grand_total_reads:,}")
    print(f"Total spliced reads:         {grand_spliced:,}")
    print(f"  Canonical:                 {grand_canonical:,}")
    print(f"  Non-canonical:             {grand_noncanonical:,}")

    rows = []
    for cell_key, data in bc_data.items():
        canon = data['canonical_reads']
        noncanon = data['noncanonical_reads']
        n_canonical = len(canon)
        n_noncanonical = len(noncanon)
        n_total_spliced = n_canonical + n_noncanonical

        # MAPQ 255 among canonical spliced reads
        mapq255_canonical = sum(1 for r in canon if r['mapq'] == 255)

        # Genes from canonical reads only
        canon_genes = set()
        for r in canon:
            canon_genes.update(r['genes'])

        # Reads PER junction, not just the distinct junctions. The caller's
        # splice-certain tier gates on the read support of the one junction it
        # promotes a cell on, and a set throws exactly that number away.
        canon_junctions = Counter()
        for r in canon:
            for jc in r['junctions']:
                canon_junctions[jc] += 1
        junction_str = '|'.join(f"{s}-{e}" for s, e in sorted(canon_junctions))
        junction_counts_str = '|'.join(
            f"{s}-{e}:{canon_junctions[(s, e)]}" for s, e in sorted(canon_junctions))

        is_known = cell_key in metadata
        is_bcell = metadata.get(cell_key, {}).get('is_b_cell', False)

        rows.append({
            'sample': data['sample'],
            'barcode': data['barcode'],
            'cell_key': cell_key,
            'canonical_spliced': n_canonical,
            'noncanonical_spliced': n_noncanonical,
            'total_spliced': n_total_spliced,
            'mapq255_canonical': mapq255_canonical,
            'total_ebv_reads': data['total_ebv'],
            'mapq255_total': data['mapq255_total'],
            'genes_canonical': '|'.join(sorted(canon_genes)),
            'junction_coords': junction_str,
            'junction_read_counts': junction_counts_str,
            'is_known_cell': is_known,
            'is_b_cell': is_bcell,
        })

    # Sort: canonical count desc, then total spliced desc
    rows.sort(key=lambda x: (-x['canonical_spliced'], -x['total_spliced']))

    n_with_canonical = sum(1 for r in rows if r['canonical_spliced'] > 0)
    n_chimera_only = sum(1 for r in rows if r['canonical_spliced'] == 0 and r['noncanonical_spliced'] > 0)
    print(f"\nUnique barcodes w/ any splicing:  {len(rows):,}")
    print(f"  With canonical splicing:       {n_with_canonical:,}")
    print(f"  Non-canonical only (chimeras): {n_chimera_only:,}")

    n_known = sum(1 for r in rows if r['is_known_cell'])
    n_bcell = sum(1 for r in rows if r['is_b_cell'])
    print(f"  Known cells:                   {n_known:,}")
    print(f"  B cells:                       {n_bcell:,}")

    # Top barcodes
    print(f"\nTop 30 barcodes by canonical spliced read count:")
    print(f"{'sample':<15} {'barcode':<20} {'canon':>5} {'noncan':>6} {'tot_sp':>6} "
          f"{'q255_c':>6} {'tot_ebv':>7} {'known':>5} {'bcell':>5} {'genes'}")
    print("-" * 120)
    for row in rows[:30]:
        genes_str = row['genes_canonical']
        if len(genes_str) > 35:
            genes_str = genes_str[:32] + '...'
        print(f"{row['sample']:<15} {row['barcode']:<20} {row['canonical_spliced']:>5} "
              f"{row['noncanonical_spliced']:>6} {row['total_spliced']:>6} "
              f"{row['mapq255_canonical']:>6} {row['total_ebv_reads']:>7} "
              f"{'Y' if row['is_known_cell'] else 'N':>5} "
              f"{'Y' if row['is_b_cell'] else 'N':>5} {genes_str}")

    # -----------------------------------------------------------------------
    # Write per-barcode CSV
    # -----------------------------------------------------------------------
    # When running one sample per task (SLURM array via SAMPLE env), include
    # the sample id in the output filename so parallel tasks don't overwrite
    # each other's results.
    out_suffix = f"_{env_sample}" if env_sample else ""
    bc_out = os.path.join(OUT_DIR, f"{cohort}{out_suffix}_splice_scanner.csv")
    print(f"\nWriting {len(rows)} rows to {bc_out}...")

    bc_fields = SCANNER_CSV_FIELDS
    with open(bc_out, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=bc_fields)
        writer.writeheader()
        writer.writerows(rows)

    # -----------------------------------------------------------------------
    # Build junction frequency table
    # -----------------------------------------------------------------------
    junc_rows = []
    for (jstart, jend), jdata in junction_freq.items():
        # Determine strand from splice type
        stype = jdata['splice_type']
        if stype in ('GT-AG', 'GC-AG'):
            strand = '+'
        elif stype in ('CT-AC', 'CT-GC'):
            strand = '-'
        else:
            strand = '.'

        # Find genes overlapping the flanking regions (20bp around junction)
        left_genes = find_overlapping_genes_range(
            max(1, jstart - 20), jstart + 1, gtf_genes
        )
        right_genes = find_overlapping_genes_range(
            jend, jend + 20, gtf_genes
        )
        all_genes = sorted(set(left_genes + right_genes))

        junc_rows.append({
            'junction_start': jstart,
            'junction_end': jend,
            'gap_length': jend - jstart,
            'strand': strand,
            'donor_acceptor': f"{jdata['donor']}-{jdata['acceptor']}",
            'splice_type': stype,
            'n_barcodes': len(jdata['barcodes']),
            'n_reads': jdata['n_reads'],
            'genes': '|'.join(all_genes),
        })

    # Sort by barcode count descending
    junc_rows.sort(key=lambda x: (-x['n_barcodes'], -x['n_reads']))

    junc_out = os.path.join(OUT_DIR, f"{cohort}{out_suffix}_junction_freq.csv")
    print(f"Writing {len(junc_rows)} junctions to {junc_out}...")

    junc_fields = [
        'junction_start', 'junction_end', 'gap_length', 'strand',
        'donor_acceptor', 'splice_type', 'n_barcodes', 'n_reads', 'genes',
    ]
    with open(junc_out, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=junc_fields)
        writer.writeheader()
        writer.writerows(junc_rows)

    # -----------------------------------------------------------------------
    # Junction summary
    # -----------------------------------------------------------------------
    print(f"\n{'=' * 70}")
    print(f"JUNCTION FREQUENCY SUMMARY")
    print(f"{'=' * 70}")
    n_canonical_junc = sum(1 for j in junc_rows if j['splice_type'] != 'non-canonical')
    n_noncanon_junc = sum(1 for j in junc_rows if j['splice_type'] == 'non-canonical')
    print(f"Total unique junctions:   {len(junc_rows):,}")
    print(f"  Canonical (GT-AG etc):  {n_canonical_junc:,}")
    print(f"  Non-canonical:          {n_noncanon_junc:,}")

    # Reproducible junctions (used by >= 2 barcodes)
    reproducible = [j for j in junc_rows if j['n_barcodes'] >= 2]
    print(f"\nReproducible junctions (>= 2 barcodes): {len(reproducible):,}")
    print(f"{'start':>8} {'end':>8} {'gap':>7} {'strand':>6} {'donor-acc':>10} "
          f"{'type':>13} {'barcodes':>8} {'reads':>6} {'genes'}")
    print("-" * 100)
    for j in reproducible[:30]:
        genes_str = j['genes']
        if len(genes_str) > 30:
            genes_str = genes_str[:27] + '...'
        print(f"{j['junction_start']:>8} {j['junction_end']:>8} {j['gap_length']:>7} "
              f"{j['strand']:>6} {j['donor_acceptor']:>10} {j['splice_type']:>13} "
              f"{j['n_barcodes']:>8} {j['n_reads']:>6} {genes_str}")

    # Flag likely chimeras
    chimera_junctions = [j for j in junc_rows
                         if j['splice_type'] == 'non-canonical' and j['n_barcodes'] >= 2]
    if chimera_junctions:
        print(f"\nRecurrent NON-CANONICAL junctions (likely chimeras, >= 2 barcodes):")
        for j in chimera_junctions[:20]:
            print(f"  {j['junction_start']}-{j['junction_end']} "
                  f"gap={j['gap_length']:,}bp {j['donor_acceptor']} "
                  f"barcodes={j['n_barcodes']} reads={j['n_reads']} "
                  f"genes={j['genes']}")

    print(f"\nDone. Output written to {OUT_DIR}/")
    print(f"  {cohort}_splice_scanner.csv  (per-barcode)")
    print(f"  {cohort}_junction_freq.csv   (junction frequency)")


if __name__ == '__main__':
    main()
