#!/usr/bin/env python3
"""Universal rebveal pickle builder.

Reads STAR-aligned BAMs, applies gold-standard per-read quality filters,
and bins UMIs into multi-threshold output consumed by rebveal's tiered
caller for adaptive threshold selection.

Gold-standard filters:
    - max_single_M_block >= 50 bp
        Catches STAR hyper-splice artifacts. The `outFilterScoreMinOverLread
        0.1` + `sjdbScore 2` combination allows STAR to glue chimeric reads
        across many annotated junctions using very short (8-13 bp) match
        blocks. Requiring a single contiguous match block of >= 50 bp kills
        these without dropping real spliced reads that have at least one
        substantial anchor.
    - n_splice <= 2
        A 91-98 bp 10x Chromium 5' GEX read cannot biologically span three
        splice junctions for any EBV latency transcript. Three junctions
        requires four exons with internal exons summing to less than the
        read length minus flanking anchors, which does not fit for LMP2A,
        EBNA-LP, EBNA1/2, or the LMP exons. n_splice >= 3 is strong evidence
        of hyper-splice artifact.
    - Primary alignments only (skip secondary, supplementary, unmapped).

Gene assignment: CIGAR-aware via pysam ``read.get_blocks()`` -- walks only
the aligned reference blocks, not the full ``reference_start..reference_end``
span. Essential for correctly counting spliced transcripts on a densely
annotated viral genome.

Output format (v2):
    {sample_id: {threshold: {barcode: {gene_name: {umi_string: read_count}}}}}
    thresholds = [0.1, 0.2, 0.3, 0.4, 0.5]

    ``threshold`` is the match-fraction bin (total M bases / read length).
    A read with match_frac >= t contributes to every bin with cutoff <= t,
    so the caller can pick the most discriminating cutoff per cohort.

    The innermost dict maps each UMI string to its supporting read count so
    downstream code can filter on per-UMI read support (e.g., drop ambient
    singleton UMIs that inflate background in high-viral-load samples).

Usage: run as ``python -m rebveal._build_pickle --help`` for the full
--bam/--manifest/--gtf CLI (single-sample, cohort-manifest, and custom-GTF
invocations).
"""
from __future__ import annotations

import argparse
import csv
import logging
import pickle
import sys
from collections import Counter
from pathlib import Path
from typing import TYPE_CHECKING, Dict, Iterable, List, Optional, Sequence, Tuple, Union

import pysam

from rebveal._enriched import (PanelNotInstalledError, amplicon_genes,
                               in_amplicon, load_panel, passes_low_complexity,
                               set_panel_dir)
from rebveal._lowcomplexity_mask import (
    DEFAULT_LOWCOMPLEXITY_BED,
    _read_entirely_masked,
    load_lowcomplexity_bed,  # noqa: F401 -- re-exported for back-compat imports
    resolve_mask_spans,
)

if TYPE_CHECKING:
    from rebveal._enriched import PrimerPanel

from rebveal._read_support import SIDECAR_UNIT_KEY, UNIT_FRAGMENT, FragmentTally
from rebveal._strand_ambiguity import (ANTISENSE, INDETERMINATE, INDETERMINATE_BAND,
                                       SENSE, classify_strand)
from rebveal._templated_umi import SIDECAR_KEY as TEMPLATED_UMI_KEY
from rebveal._templated_umi import (TemplatedUmiScan, collapse_templated,
                                    count_molecules, warn_if_templated)

logger = logging.getLogger(__name__)

# --------------------------------------------------------------------------- #
# Constants -- gold-standard filter defaults
# --------------------------------------------------------------------------- #

DEFAULT_MIN_M: int = 50
DEFAULT_MAX_SPLICE: int = 2
MATCH_FRAC_THRESHOLDS: Tuple[float, ...] = (0.1, 0.2, 0.3, 0.4, 0.5)

# Pickle format version emitted by this builder. v1 stored {gene: int_count}
# at the innermost level; v2 stores {gene: {umi: read_count}} so downstream
# code can filter on per-UMI read support.
PICKLE_FORMAT_VERSION: int = 2

# Packaged corrected GTF -- lives under src/rebveal/reference/ so that a
# wheel install picks it up via the package-data rule in pyproject.toml.
_PACKAGE_DIR = Path(__file__).resolve().parent
DEFAULT_GTF: Path = _PACKAGE_DIR / "reference" / "ebv_nc007605.gtf"

#: GTF covering all three star_RESCUE contigs (V01555.2 + EBV_DEL +
#: V01555_TRJUNC). Packaged but, until 2026-08-10, never selected automatically.
RESCUE_GTF: Path = _PACKAGE_DIR / "reference" / "rescue" / "ebv_rescue.gtf"

#: V01555.2 only.
V01555_GTF: Path = _PACKAGE_DIR / "reference" / "ebv_v01555.2.gtf"

#: Candidates for contig-based resolution, most specific first.
_GTF_CANDIDATES: Tuple[Path, ...] = (RESCUE_GTF, DEFAULT_GTF, V01555_GTF)


def gtf_contigs(gtf: Path) -> set:
    """Contig names a GTF annotates.

    Args:
        gtf: GTF path.

    Returns:
        Set of sequence names appearing in column 1.
    """
    out = set()
    with Path(gtf).open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 1)
            if f and f[0]:
                out.add(f[0])
    return out


def resolve_gtf_for_contigs(contigs, explicit: Path = None) -> Path:
    """Pick the packaged GTF that actually annotates this BAM's contigs.

    The reference FASTA is already resolved by contig (see `_run.py`), because
    "picking NC_007605.fna for a BAM aligned to V01555.2 loads a reference no
    read can be looked up in". The GTF had no such resolution and defaulted to
    `ebv_nc007605.gtf`, which annotates NC_007605.1 and EBV_DEL only. On a
    star_RESCUE BAM (V01555.2 + EBV_DEL + V01555_TRJUNC) the sole shared contig
    is EBV_DEL, so **V01555.2 -- the main 172 kb genome, 141 exons -- went
    entirely unannotated** and the run continued without comment: "4 EBV genes
    discovered", precision filter standing down on "only 1 late/structural
    lytic genes (need 5)".

    Args:
        contigs: Contig names present in the BAM (or the EBV subset of them).
        explicit: A user-supplied GTF. Returned unchanged -- resolution applies
            only to the default.

    Returns:
        Path to the GTF whose annotation covers the most of `contigs`.

    Raises:
        ValueError: If no packaged GTF annotates any of them. Defaulting here is
            what produced a silently one-third-annotated run.
    """
    if explicit is not None:
        return Path(explicit)
    wanted = {str(c) for c in contigs}
    best, best_n = None, 0
    for cand in _GTF_CANDIDATES:
        if not cand.exists():
            continue
        n = len(wanted & gtf_contigs(cand))
        if n > best_n:
            best, best_n = cand, n
    if best is None or best_n == 0:
        raise ValueError(
            f"no packaged GTF annotates any of {sorted(wanted)}. Candidates: "
            f"{[c.name for c in _GTF_CANDIDATES if c.exists()]}. Pass an "
            "explicit `gtf:` in the config -- defaulting here would annotate "
            "only part of the reference and report the result as though it were "
            "complete."
        )
    return best

# Low-complexity mask BED default lives in `_lowcomplexity_mask` (re-exported above).

# --------------------------------------------------------------------------- #
# EBV contig allowlist
#
# Reads are counted toward an EBV gene ONLY if they aligned to one of these
# contigs. Two separate hazards make this list, and not a single hardcoded
# string, the right shape:
#
#   1. Host decoy. A combined host+EBV index is mandatory -- an EBV-only
#      index force-maps host reads onto the 172 kb viral genome and is what
#      invalidated a whole cohort. On a combined BAM a chr1 read at position
#      6,700 numerically falls inside EBER1's exon window, so gene assignment
#      by coordinate alone credits host sequence to EBV (the "contig-blind
#      _build_pickle" bug). The allowlist is applied BEFORE gene assignment.
#
#   2. Substrate drift. This constant used to be the single string
#      "NC_007605.1". The corrected substrate (`star_RESCUE`) uses
#      `V01555.2`, `EBV_DEL` and `V01555_TRJUNC`. Handing those BAMs to a
#      builder pinned to NC_007605.1 dropped EVERY read, wrote a valid empty
#      pickle and exited 0 -- a silent cohort-wide zero on a tool whose whole
#      selling point is that a calibrated zero is publishable. The shipped
#      `examples/bam_demo` (V01555.2) was broken by exactly this.
#
# Configure via `--ebv-contig` (repeatable) or `pipeline.ebv_contigs` in a
# --config YAML. `build_cohort_pickle` RAISES when zero primary reads survive
# the filter rather than writing the empty pickle.
DEFAULT_EBV_CONTIGS: Tuple[str, ...] = (
    "NC_007605.1",    # Phase-0 canonical reference
    "V01555.2",       # star_RESCUE primary contig
    "EBV_DEL",        # star_RESCUE deletion-spanning contig (11,831 bp)
    "V01555_TRJUNC",  # star_RESCUE terminal-repeat junction contig (7,881 bp)
)

#: Back-compat alias: the canonical single contig. Prefer
#: :data:`DEFAULT_EBV_CONTIGS`; this name is kept because tests and external
#: scripts import it.
EBV_CONTIG: str = DEFAULT_EBV_CONTIGS[0]


#: Which contigs belong to which panel coordinate frame. A panel's amplicon
#: windows are only meaningful against reads on its own genome.
_PANEL_REFERENCE_CONTIGS = {
    "NC_007605.1": {"NC_007605.1", "NC_007605"},
    "V01555.2": {"V01555.2", "EBV_DEL", "V01555_TRJUNC"},
}


def panel_frame_for_contigs(contigs) -> Optional[str]:
    """The panel coordinate frame a BAM's contigs belong to, or None.

    Lets `load_panel` resolve a builtin NAME in the frame the reads are
    actually on, instead of always handing back the packaged NC_007605 build
    and failing `panel_matches_contigs` a day into the run.
    """
    seen = {str(c) for c in (contigs or ())}
    for frame, frame_contigs in _PANEL_REFERENCE_CONTIGS.items():
        if seen & frame_contigs:
            return frame
    return None


def panel_matches_contigs(panel_reference, contigs) -> bool:
    """True if a panel's coordinate frame matches the contigs being counted.

    This replaces a comparison against the module constant ``EBV_CONTIG``
    (permanently ``"NC_007605.1"``), which was INVERTED in practice: on a
    star_RESCUE BAM it accepted the NC panel, whose amplicons land ~12 kb off,
    and rejected the correct V01555.2 panel -- blocking the only valid
    configuration. The check has to be against the data, not a constant.

    Unknown panel references are accepted: a user-supplied panel on a custom
    substrate is their call to make, and refusing it would be a new false
    barrier rather than a fixed one.
    """
    frame = _PANEL_REFERENCE_CONTIGS.get(str(panel_reference))
    if frame is None:
        return True
    seen = {str(c) for c in (contigs or ())}
    if not seen:
        return True
    return bool(seen & frame)


def resolve_gtf_for_bam(bam_path, explicit=None):
    """GTF matching a BAM's own contigs, or the packaged default.

    `DEFAULT_GTF` is NC_007605. Counting a star_RESCUE BAM against it assigns
    V01555.2 reads to NC_007605 exon windows -- measured on one hybrid-capture
    library as 3,209,357 gene-assigned reads collapsing to 532 UMIs across 83 barcodes,
    and "4 EBV genes discovered" on a full library where a 4M-pair subset of
    the same library found 25.

    `_run._build` resolved this from 1.9.0; the standalone `build-pickle` CLI
    did not, which is precisely the path a cohort re-call uses.

    Args:
        explicit: A user-supplied GTF. Always wins -- never silently overridden.

    Returns:
        Path to the GTF. Falls back to `DEFAULT_GTF` (with a warning) when the
        contigs match no packaged build: counting is the core path and should
        degrade rather than abort.
    """
    if explicit is not None:
        return Path(explicit)
    try:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            contigs = list(bam.references)
    except (OSError, ValueError):
        return DEFAULT_GTF
    try:
        from rebveal._reference_set import resolve_reference_set
        gtf = Path(resolve_reference_set(contigs).gtf)
        logger.info("GTF resolved from BAM contigs: %s", gtf.name)
        return gtf
    except ValueError:
        logger.warning(
            "no packaged reference matches this BAM's contigs; falling back to "
            "%s. If these are rescue-substrate reads, every gene assignment "
            "will be made against the wrong genome.", DEFAULT_GTF.name)
        return DEFAULT_GTF


class _Resolve:
    """Sentinel: resolve this from the data.

    `None` already means "no mask at all", so it cannot also mean "work it
    out" -- a caller that explicitly disables masking must keep doing so.
    """

    def __repr__(self):                     # pragma: no cover - debug only
        return "<resolve from BAM>"


RESOLVE = _Resolve()


class NoEbvReadsError(RuntimeError):
    """No read survived the EBV contig filter (or none could be annotated).

    Raised instead of writing an empty pickle. The message always prints the
    BAM's actual ``references`` tuple against the expected contig set, because
    the overwhelmingly common cause is a reference/allowlist mismatch, not a
    biological zero.
    """


def resolve_ebv_contigs(
    cli_contigs: Optional[Iterable[str]] = None,
    config: Optional[Dict] = None,
) -> Tuple[str, ...]:
    """Resolve the EBV contig allowlist: CLI > config > packaged default.

    Args:
        cli_contigs: Values from ``--ebv-contig`` (repeatable). Empty/None
            means "not specified".
        config: A parsed pipeline config; ``pipeline.ebv_contigs`` is read
            when ``cli_contigs`` is empty.

    Returns:
        A non-empty tuple of contig names, de-duplicated, order preserved.

    Raises:
        ValueError: If an explicitly supplied list resolves to empty.
    """
    values: Optional[Iterable[str]] = cli_contigs or None
    source = "--ebv-contig"
    if values is None and config:
        cfg_values = (config.get("pipeline", {}) or {}).get("ebv_contigs")
        if cfg_values:
            values = cfg_values
            source = "pipeline.ebv_contigs"
    if values is None:
        return DEFAULT_EBV_CONTIGS
    if isinstance(values, str):
        values = [values]
    cleaned: List[str] = []
    for name in values:
        name = str(name).strip()
        if name and name not in cleaned:
            cleaned.append(name)
    if not cleaned:
        raise ValueError(f"{source} was given but resolved to an empty contig list")
    return tuple(cleaned)

# pysam CIGAR op codes
_CIGAR_M = 0  # alignment match (can be match or mismatch)
_CIGAR_N = 3  # skipped region (splice)


# --------------------------------------------------------------------------- #
# GTF loading
# --------------------------------------------------------------------------- #


def load_gtf_intervals(gtf_path: Path) -> List[Tuple[int, int, str, str, str]]:
    """Parse a GTF into a sorted list of
    ``(start_0based, end_exclusive, gene_name, contig, strand)`` tuples.

    Only ``exon`` features are used. ``gene_name`` is read from the attributes
    field; if absent, ``gene_id`` is substituted. Converts GTF's 1-based
    inclusive coordinates to 0-based half-open to match pysam. Each interval
    carries its source contig (GTF column 1, e.g. ``NC_007605.1``) so gene
    assignment can require the aligned read's contig to match -- essential on
    a combined host+EBV reference, where a host read's coordinate can
    numerically collide with an EBV gene's exon window (see
    :func:`assign_genes_cigar_aware`).

    Args:
        gtf_path: Path to a GTF file.

    ``strand`` is GTF column 7 verbatim (``"+"`` / ``"-"``). It is required to
    tell the BART ORFs (RPMS1/A73/BARF0, ``+``) apart from the lytic ORFs they
    are nested inside (BALF5/BALF4/BALF3, ``-``). Before it was carried here,
    every BART read also credited a lytic gene. See
    :func:`assign_genes_cigar_aware`.

    Returns:
        List of ``(start, end, gene_name, contig, strand)`` tuples sorted by
        start coordinate.

    Raises:
        FileNotFoundError: If ``gtf_path`` does not exist.
        ValueError: If no usable exon records are found.
    """
    if not gtf_path.exists():
        raise FileNotFoundError(f"GTF not found: {gtf_path}")

    intervals: List[Tuple[int, int, str, str, str]] = []
    with gtf_path.open() as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] != "exon":
                continue
            contig = parts[0]
            start = int(parts[3]) - 1  # GTF 1-based inclusive -> 0-based
            end = int(parts[4])        # GTF end inclusive -> half-open
            strand = parts[6]          # column 7; see assign_genes_cigar_aware
            attrs = parts[8]

            gene_name: Optional[str] = None
            fallback_gene_id: Optional[str] = None
            for attr in attrs.split(";"):
                attr = attr.strip()
                if not attr:
                    continue
                if attr.startswith("gene_name"):
                    gene_name = attr.split('"')[1]
                    break
                if attr.startswith("gene_id") and fallback_gene_id is None:
                    fallback_gene_id = attr.split('"')[1]

            name = gene_name or fallback_gene_id
            if name:
                intervals.append((start, end, name, contig, strand))

    if not intervals:
        raise ValueError(f"No exon records with gene_name/gene_id found in {gtf_path}")

    # A panel gene absent from THIS GTF scores a silent zero: no error, no
    # warning, just a gene that never fires. The star_RESCUE GTF names the
    # EBNA-LP locus `EBNA-LP_locus` while the packaged ones say `EBNA-LP_exon`,
    # and the panel named only the latter -- so on the cohort's own substrate it
    # matched nothing and cost 4.2% of true positives, silently.
    try:
        from rebveal._run import _DEF_LATENCY, check_panel_against_gtf
        missing = check_panel_against_gtf(_DEF_LATENCY, {iv[2] for iv in intervals})
        if missing:
            logger.warning(
                "%s: latency panel gene(s) %s match NOTHING in this GTF and will "
                "score zero for every cell. Check the panel/GTF pair.",
                gtf_path.name, missing)
    except ImportError:
        pass

    intervals.sort(key=lambda iv: iv[0])
    return intervals


# --------------------------------------------------------------------------- #
# Read-level filters + gene assignment
# --------------------------------------------------------------------------- #


def compute_match_frac(cigartuples: Iterable[Tuple[int, int]], read_length: int) -> float:
    """Return total M bases divided by read length.

    Args:
        cigartuples: pysam CIGAR tuples ``(op, length)``.
        read_length: Query length of the read.

    Returns:
        ``match_frac`` in ``[0, 1]``. Returns 0.0 if ``read_length`` is 0.
    """
    if read_length <= 0:
        return 0.0
    total_m = sum(length for op, length in cigartuples if op == _CIGAR_M)
    return total_m / read_length


def passes_quality_filters(
    cigartuples: List[Tuple[int, int]],
    min_M: int,
    max_splice: int,
    *,
    blocks: Optional[List[Tuple[int, int]]] = None,
    read_seq: Optional[str] = None,
    panel: Optional["PrimerPanel"] = None,
    guard: bool = True,
) -> bool:
    """Apply per-read filters.

    Standard path (panel is None): identical to v1.3 -- requires the longest
    single M block >= min_M and n_splice <= max_splice.

    Enriched path (panel supplied): n_splice <= max_splice is ALWAYS enforced;
    the min_M gate may be bypassed for a read whose aligned blocks fall inside
    a validated primer amplicon AND whose sequence passes the low-complexity
    guard. This rescues short primer amplicons without re-admitting the
    polyproline polyC chimeras that min_M was protecting against.

    Args:
        guard: When True (default), the low-complexity guard is enforced on
            rescued reads. When False (``--no-low-complexity-guard``), the
            guard is bypassed -- every read landing in a validated amplicon
            is rescued regardless of sequence complexity. Has no effect on
            the standard (panel=None) path.
    """
    if not cigartuples:
        return False
    # n_splice is always enforced, both paths.
    n_splice = sum(1 for op, _ in cigartuples if op == _CIGAR_N)
    if n_splice > max_splice:
        return False
    m_blocks = [ln for op, ln in cigartuples if op == _CIGAR_M]
    if not m_blocks:
        return False
    if max(m_blocks) >= min_M:
        return True
    # short match: only rescue at a validated primer site, clean sequence
    if panel is not None and blocks is not None:
        # NOTE: spec S3.2 envisioned scoring the aligned segment, but we score
        # read_seq (the FULL read): a polyC-host chimera is polyC-dominated
        # end-to-end, giving stronger chimera rejection. Trade-off: a real
        # short-amplicon read with a soft-clipped low-complexity tail could be
        # over-rejected; MIN_SHANNON_ENTROPY / MAX_HOMOPOLYMER_RUN in
        # _enriched.py are tunable if that shows up on a real amplicon library.
        if in_amplicon(blocks, panel) and (not guard or passes_low_complexity(read_seq)):
            return True
    return False


def assign_genes_cigar_aware(
    blocks: Iterable[Tuple[int, int]],
    intervals: List[Tuple[int, int, str, str]],
    read_contig: Optional[str] = None,
    transcript_strand: Optional[str] = None,
) -> List[str]:
    """Return the gene name(s) whose exons overlap any aligned block.

    Args:
        blocks: Iterable of ``(block_start, block_end)`` from
            ``pysam.AlignedSegment.get_blocks()``. Half-open, 0-based.
        intervals: Sorted GTF exon intervals, each
            ``(start, end, gene_name, contig)`` (from
            :func:`load_gtf_intervals`).
        read_contig: The aligned read's own contig
            (``AlignedSegment.reference_name``). When given, an interval
            only counts as a hit if its contig matches ``read_contig``
            exactly -- this is what stops a host read whose coordinate
            numerically falls inside an EBV gene's exon window (on a
            combined host+EBV reference) from being miscounted as that
            gene. When ``None`` (back-compat; e.g. synthetic intervals with
            no meaningful contig), contig is not checked and assignment
            falls back to numeric overlap only.

        transcript_strand: The strand of the mRNA the read came from, ``"+"``
            or ``"-"``. When given, only exons on that strand can be hit, and
            among those only the **most specific** (shortest) exon wins.

            This is what separates the BART ORFs (RPMS1/A73/BARF0, ``+``) from
            the lytic ORFs they are nested inside (BALF5/BALF4/BALF3, ``-``).
            Without it, measured on the shipped GTF, an A73 exon-4 block
            returned ``['A73', 'BALF3', 'BARF0']`` -- so every BART molecule
            also credited a lytic gene, and a latency-0/I reservoir cell
            acquired a lytic signature it does not have.

            ``None`` (the default) keeps the historical behaviour: match either
            strand and return every overlap. That is correct for genuinely
            unstranded libraries and required for hand-built 4-tuple intervals.

            **Do not pass this without first measuring the library's strand
            purity.** Strandedness is a property of the library, not of the
            protocol on paper: purity was 100.0% in two primary-cell libraries but the LCL
            GEX libraries behave as roughly unstranded, and applying a strand
            filter to those would discard about half of every gene's reads.
            See :func:`measure_strand_purity`.

    Returns:
        Deduplicated list of overlapping gene names. Empty list if no overlap.
        With ``transcript_strand`` set, the genes tied at the shortest exon
        span -- ties are kept because LMP2A and LMP2B genuinely share exons
        2-9 at identical coordinates, and dropping one would be a silent loss.
    """
    if not intervals:
        return []

    # `intervals` is sorted by start, so once an interval starts at or after
    # the block's end no later interval can overlap it. That early exit is what
    # keeps this affordable across millions of reads.
    if transcript_strand is None:
        hits: set = set()
        for b_start, b_end in blocks:
            for interval in intervals:
                iv_start, iv_end, gene, contig = interval[0], interval[1], interval[2], interval[3]
                if iv_start >= b_end:
                    break
                if read_contig is not None and contig != read_contig:
                    continue
                if iv_end > b_start:
                    hits.add(gene)
        return list(hits)

    best_span: Optional[int] = None
    best_genes: set = set()
    for b_start, b_end in blocks:
        for interval in intervals:
            if interval[0] >= b_end:
                break
            if len(interval) < 5:
                # No strand recorded (hand-built intervals): cannot honour the
                # filter, so skip rather than silently mis-assign.
                continue
            iv_start, iv_end, gene, contig, strand = interval[:5]
            if strand != transcript_strand:
                continue
            if read_contig is not None and contig != read_contig:
                continue
            if iv_end <= b_start:
                continue
            span = iv_end - iv_start
            if best_span is None or span < best_span:
                best_span, best_genes = span, {gene}
            elif span == best_span:
                best_genes.add(gene)
    return sorted(best_genes)


#: Below this fraction, a library cannot be treated as stranded. Strand-aware
#: assignment on an effectively-unstranded library discards roughly half of
#: every gene's reads while giving no BART-vs-BALF separation in return.
MIN_STRAND_PURITY = 0.90

#: A contig that duplicates part of another carries no independent information
#: except where a read CROSSES the join between its arms. The geometry lives in
#: the build registry (`BUILDS[...]["duplicate_arms"]`), never here: matching on
#: a contig NAME alone would silently rewrite the coordinates of any third-party
#: reference that happened to reuse it.


def crosses_duplicate_fusion(blocks, spec) -> bool:
    """True when an alignment spans the join between a duplicate contig's arms.

    One test covers both evidence types: a contiguous read whose block straddles
    the boundary, and a spliced read whose N gap opens in one arm and closes in
    the other.

    Args:
        blocks: ``read.get_blocks()`` output, 0-based half-open.
        spec: The build's ``duplicate_arms`` mapping.
    """
    if not blocks or not spec:
        return False
    arms = spec.get("arms") or ()
    if not arms:
        return False

    def _arm_of(pos: int):
        for idx, (a0, a1, _off) in enumerate(arms):
            if a0 <= pos < a1:
                return idx
        return None

    # An alignment crosses if its span starts in one arm and ends in another.
    # Defined over ARMS rather than a single fusion coordinate so a contig with
    # more than two arms works: the deletion bridge has three (V01555.2 left,
    # EBV_DEL, V01555.2 right) and therefore two fusion points, and a
    # single-coordinate test would silently miss the second.
    lo = min(s for s, _ in blocks)
    hi = max(e for _, e in blocks) - 1
    return _arm_of(lo) != _arm_of(hi)


def project_duplicate_blocks(blocks, spec):
    """Map non-crossing blocks onto their true coordinates on the host contig.

    Dropping these instead would LOSE reads rather than recover them: where the
    aligner put the primary on the duplicate, the host alignment is marked
    secondary and already skipped, so the read would vanish entirely.

    Returns:
        Projected blocks, or None when the alignment straddles the boundary
        (which :func:`crosses_duplicate_fusion` should have caught first).
    """
    for arm_start, arm_end, off in spec["arms"]:
        if all(arm_start <= s and e <= arm_end for s, e in blocks):
            return [(s + off, e + off) for s, e in blocks]
    return None


def unambiguous_strand_intervals(
    intervals: List[Tuple[int, int, str, str, str]],
) -> List[Tuple[int, int, str, str, str]]:
    """Exons with no opposite-strand exon overlapping them.

    These are the only places where read orientation reports the library's
    convention cleanly, because there is no antisense feature to confuse it.
    Nested antisense pairs like BART/BALF are excluded by construction, which
    is the point: they are what we are trying to measure our ability to
    separate, so they cannot also be the measuring stick.
    """
    out: List[Tuple[int, int, str, str, str]] = []
    for iv in intervals:
        if len(iv) < 5:
            continue
        start, end, _gene, contig, strand = iv[:5]
        clash = any(
            len(other) >= 5
            and other[3] == contig
            and other[4] != strand
            and other[0] < end
            and start < other[1]
            for other in intervals
        )
        if not clash:
            out.append(iv)
    return out


def measure_strand_purity(
    observations: Iterable[Tuple[str, bool]],
) -> Tuple[float, int]:
    """Fraction of reads whose orientation is antisense to their gene's strand.

    Args:
        observations: ``(gene_strand, read_is_reverse)`` pairs, gathered over
            :func:`unambiguous_strand_intervals` only.

    Returns:
        ``(antisense_fraction, n)``. A value near 1.0 or near 0.0 both mean a
        stranded library (the two protocols differ in sign); a value near 0.5
        means unstranded, whatever the protocol claims on paper.

    Strandedness is a property of the library as built, not of the protocol.
    Measured: 100.0% in one primary-cell library (51,358/51,359) and in a
    second, but the LCL GEX libraries sit near 50%. Junction-level evidence agrees
    -- one GT/AG junction reads 21% reverse in LCL1 and 99% in a hybrid-capture
    library -- so read orientation
    must be checked per library rather than assumed from the kit.
    """
    antisense = total = 0
    for gene_strand, is_reverse in observations:
        total += 1
        if (gene_strand == "+" and is_reverse) or (gene_strand == "-" and not is_reverse):
            antisense += 1
    if total == 0:
        return 0.0, 0
    return antisense / total, total


#: Canonical intron motifs, as read on the genome's forward strand. An intron
#: on the sense strand of its transcript begins GT and ends AG; the same intron
#: read from the other strand appears as CT..AC. GC-AG and AT-AC are the minor
#: spliceosome's, included so a real junction is not thrown away.
_SPLICE_MOTIFS: Dict[Tuple[str, str], str] = {
    ("GT", "AG"): "+", ("CT", "AC"): "-",
    ("GC", "AG"): "+", ("CT", "GC"): "-",
    ("AT", "AC"): "+", ("GT", "AT"): "-",
}


def _load_contig_seqs(fasta_paths) -> Dict[str, str]:
    """contig name -> uppercase sequence, for reading splice motifs.

    Accepts one path or a sequence of paths, and multi-record FASTAs. Multiple
    files matter because the star_RESCUE substrate spans THREE contigs --
    V01555.2, EBV_DEL and V01555_TRJUNC -- each packaged separately. Supplying
    only the primary leaves reads on the other two with no sequence to read a
    motif from, and they are skipped silently.

    Measured on one hybrid-capture library (47% of reads on V01555.2, 50% on
    EBV_DEL):
      V01555.2 alone     ->   803,884 reads strand-resolved by motif
      all three contigs  -> 3,614,995

    That is 4.5x, and that library is effectively unstranded (46.1% purity), so the
    motif is the only thing that can separate BART (+) from BALF (-) there.
    """
    if isinstance(fasta_paths, (str, Path)):
        fasta_paths = [fasta_paths]

    seqs: Dict[str, str] = {}
    for fasta_path in fasta_paths:
        name: Optional[str] = None
        chunks: List[str] = []
        try:
            with Path(fasta_path).open() as handle:
                for line in handle:
                    if line.startswith(">"):
                        if name is not None:
                            seqs.setdefault(name, "".join(chunks).upper())
                        name = line[1:].split()[0]
                        chunks = []
                    else:
                        chunks.append(line.strip())
            if name is not None:
                seqs.setdefault(name, "".join(chunks).upper())
        except OSError as exc:
            logger.warning("could not read reference FASTA %s: %s", fasta_path, exc)
    return seqs


def packaged_contig_fastas() -> Dict[str, Path]:
    """``{contig_name: fasta_path}`` for every sequence shipped in the wheel.

    Built by reading FASTA headers, not by guessing from filenames.
    ``V01555.2.fna``'s record happens to be ``V01555.2``, but
    ``rescue/EBV_DEL.fa``'s is ``EBV_DEL`` and ``ebv_nc007605.gtf`` has no
    ``.fna`` sibling at all -- a filename-derived map silently misses two of
    the four contigs this study's BAMs are aligned to.
    """
    ref_dir = DEFAULT_GTF.parent
    found: Dict[str, Path] = {}
    globs = ("*.fna", "*.fa", "rescue/*.fa", "rescue/*.fna")
    for pattern in globs:
        for path in sorted(ref_dir.glob(pattern)):
            try:
                with path.open() as handle:
                    for line in handle:
                        if line.startswith(">"):
                            found.setdefault(line[1:].split()[0], path)
            except OSError as exc:
                logger.warning("could not read packaged FASTA %s: %s", path, exc)
    return found


def resolve_reference_fastas(
    wanted_contigs: Iterable[str], gtf: Optional[Path] = None
) -> List[Path]:
    """FASTA paths covering ``wanted_contigs``, nearest source first.

    Order: a ``.fna`` sitting beside the GTF (a user's own combined reference),
    then the packaged per-contig sequences. Returns a de-duplicated list, empty
    when nothing covers anything -- which the caller must announce rather than
    quietly proceed through, because an unmatched reference makes
    ``n_strand_from_motif`` a structural zero.
    """
    chosen: List[Path] = []
    wanted = set(wanted_contigs)

    sibling = Path(gtf).with_suffix(".fna") if gtf else None
    if sibling is not None and sibling.exists():
        chosen.append(sibling)
        wanted -= set(_load_contig_seqs(sibling))

    packaged = packaged_contig_fastas()
    for contig in sorted(wanted):
        path = packaged.get(contig)
        if path is not None and path not in chosen:
            chosen.append(path)
    return chosen


def splice_strand_from_blocks(
    blocks: Sequence[Tuple[int, int]], contig_seq: str
) -> Tuple[Optional[str], int]:
    """Transcript strand implied by a read's intron motifs, or None.

    This is the strand source that does NOT depend on the library. Read
    orientation is only usable when the library is genuinely stranded, and two
    of four libraries probed are not (43.7% and 74.0% purity). A spliced
    read carries its own strand in the genome sequence regardless.

    Args:
        blocks: Aligned blocks from ``AlignedSegment.get_blocks()``, half-open
            and 0-based. Gaps between consecutive blocks are the introns.
        contig_seq: The read's contig sequence, uppercase.

    Returns:
        ``(strand, n_informative_introns)``. Strand is None when the read is
        unspliced, when no intron carries a canonical motif, or when its
        introns disagree -- all cases where guessing would be worse than
        declining.
    """
    votes: set = set()
    informative = 0
    ordered = sorted(blocks)
    for (_s1, end1), (start2, _e2) in zip(ordered, ordered[1:]):
        if start2 <= end1:
            continue
        donor = contig_seq[end1:end1 + 2].upper()
        acceptor = contig_seq[start2 - 2:start2].upper()
        if len(donor) < 2 or len(acceptor) < 2:
            continue
        strand = _SPLICE_MOTIFS.get((donor, acceptor))
        if strand is not None:
            votes.add(strand)
            informative += 1
    if len(votes) != 1:
        return None, 0
    return votes.pop(), informative


#: Fewer observations than this and the purity estimate is not worth acting on.
_STRAND_PROBE_MIN_READS = 200


#: Genes that carry no usable strand information and must not enter the
#: strand-purity estimate. EBERs are Pol III transcripts -- small, heavily
#: structured, and in an EBER-enriched library they dominate the read pool.
#:
#: Measured on one GEX BAM, per unambiguous exon:
#:     BART   n=155  antisense 0.00   <- a real mRNA, perfectly stranded
#:     EBER1  n= 88  antisense 0.25
#:     EBER2  n= 58  antisense 0.67
#: Including EBER pulled the estimate to 0.236; on the EBER arm it reached
#: 0.489, which the probe read as "unstranded". The strand filter was then
#: switched off and reads were credited to BOTH members of every
#: antisense-overlapping pair -- which is how BALF3 scored 25 molecules and
#: BARF0 23 from the same reads, and was read as a lytic programme.
#: Excluding EBER, that GEX library measures 0.117: stranded, as the protocol says.
_STRAND_UNINFORMATIVE_PREFIXES: Tuple[str, ...] = ("EBER",)


def _is_strand_uninformative(gene: str) -> bool:
    """True for genes whose orientation says nothing about library convention."""
    g = str(gene or "").upper()
    return any(g.startswith(p) for p in _STRAND_UNINFORMATIVE_PREFIXES)


def _probe_strand_purity(
    bam_path: Path,
    intervals: List[Tuple[int, int, str, str, str]],
    contig_set: "frozenset[str]",
    max_reads: int = 200_000,
) -> Tuple[float, int]:
    """Measure this BAM's strand purity over unambiguous exons.

    Reads are sampled from exons with no opposite-strand neighbour, so the
    nested BART/BALF pairs -- the thing the strand filter exists to separate --
    are excluded from the measurement that decides whether to trust it.

    Returns ``(antisense_fraction, n_observed)``; ``(0.0, 0)`` if the BAM has no
    index or no usable reads, which the caller treats as "cannot judge".
    """
    # 1.16.0: filter to contig_set BEFORE the O(N^2) clash scan, not after.
    #
    # `unambiguous_strand_intervals` is O(N^2). With a combined host+EBV GTF that
    # is N = 1.3M exons to produce a list of ~145 EBV intervals -- measured at
    # 57.6 h per sample on a cluster, which silently exceeded a 48 h walltime and killed
    # three jobs with no output.
    #
    # Filtering first is exactly equivalent: the clash test requires
    # `other[3] == contig`, so two intervals on different contigs can never
    # clash, and restricting the list to one contig cannot change the result for
    # intervals on that contig. Verified on real GTF intervals at N = 4,145 /
    # 12,145 / 25,145: identical output, speedups 719x / 5,551x / 9,865x.
    clean = unambiguous_strand_intervals(
        [iv for iv in intervals
         if len(iv) >= 5 and iv[3] in contig_set and not _is_strand_uninformative(iv[2])])
    if not clean:
        return 0.0, 0

    # Cap each exon's contribution. Intervals arrive in coordinate order, so a
    # single global budget spent front-to-back would sample only the first few
    # kb of the genome -- which here is the terminal-repeat and W-repeat block,
    # the worst possible place to judge strandedness. Every clean exon must get
    # a turn, and no single deep locus may dominate the estimate.
    per_interval_cap = max(50, max_reads // max(1, len(clean)))

    observations: List[Tuple[str, bool]] = []
    try:
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            for start, end, _gene, contig, strand in (iv[:5] for iv in clean):
                try:
                    fetched = bam.fetch(contig, start, end)
                except (ValueError, KeyError):
                    continue
                taken = 0
                for read in fetched:
                    if read.is_unmapped or read.is_secondary or read.is_supplementary:
                        continue
                    # Multimappers only: a read placed arbitrarily among many
                    # identical repeat copies says nothing about which strand
                    # its transcript was on.
                    if read.has_tag("NH") and read.get_tag("NH") != 1:
                        continue
                    observations.append((strand, bool(read.is_reverse)))
                    taken += 1
                    if taken >= per_interval_cap:
                        break
    except (OSError, ValueError) as exc:
        # `Path(...)` because this is reached with a plain str on some paths and
        # `str.name` raises AttributeError -- the handler would then throw the
        # wrong exception from inside the "cannot judge" branch, masking the
        # real open failure.
        logger.warning("could not probe strand purity on %s: %s",
                       Path(bam_path).name, exc)
        return 0.0, 0
    return measure_strand_purity(observations)


# --------------------------------------------------------------------------- #
# Per-BAM counting
# --------------------------------------------------------------------------- #


def _qualifying_thresholds(match_frac: float) -> List[float]:
    """Return every MATCH_FRAC_THRESHOLDS bin the read qualifies for.

    The v10 caller expects the **cumulative** interpretation of bins: a
    read with ``match_frac >= t`` contributes to every bin ``t'`` where
    ``t' <= t``. Pickle consumers index directly by a chosen threshold
    and expect that bin to already contain all higher-quality reads.

    Example: a read with match_frac = 0.7 returns ``[0.1, 0.2, 0.3, 0.4, 0.5]``
    and will be counted at each of those levels.
    """
    return [t for t in MATCH_FRAC_THRESHOLDS if match_frac >= t]


#: An EBV genome is 1-4 contigs. A host+virus GTF is hundreds. Above this many
#: distinct contigs the GTF is clearly not EBV-only and must not be used to
#: widen the allowlist, or every host chromosome becomes an "EBV contig".
_MAX_DERIVED_EBV_CONTIGS = 8


def _derive_ebv_contigs(intervals) -> Tuple[str, ...]:
    """The EBV contig allowlist, taken from the annotation actually in use.

    A closed list of four packaged names silently dropped EVERY read for anyone
    whose EBV contig is called something else -- `chrEBV`, a patient-derived
    assembly, another strain. Deriving it from the GTF means a reference this
    package has never seen works without editing this file, while the packaged
    names stay allowlisted so nothing about an in-house run changes.
    """
    annotated = {iv[3] for iv in intervals} if intervals else set()
    if not annotated or len(annotated) > _MAX_DERIVED_EBV_CONTIGS:
        return DEFAULT_EBV_CONTIGS
    return DEFAULT_EBV_CONTIGS + tuple(sorted(annotated - set(DEFAULT_EBV_CONTIGS)))


def count_bam(
    bam_path: Path,
    intervals: List[Tuple[int, int, str, str]],
    min_M: int = DEFAULT_MIN_M,
    max_splice: int = DEFAULT_MAX_SPLICE,
    barcode_tag: str = "CB",
    umi_tag: str = "UB",
    panel: Optional["PrimerPanel"] = None,
    guard: bool = True,
    mask_bed=RESOLVE,
    ebv_contigs: Optional[Iterable[str]] = None,
    strand_mode: str = "auto",
    reference_fasta: Optional[Union[Path, Iterable[Path]]] = None,
    duplicate_arms=RESOLVE,
) -> Tuple[Dict[float, Dict[str, Dict[str, Dict[str, int]]]], Dict[str, object]]:
    """Count UMIs (with per-UMI read support) per (threshold, barcode, gene).

    Args:
        bam_path: Path to an indexed BAM. May be a combined host+EBV BAM
            (Phase 1) -- only reads aligned to one of ``ebv_contigs`` are
            counted; see the contig guard below.
        intervals: Sorted GTF exon intervals, each
            ``(start, end, gene_name, contig)``.
        min_M: max_single_M_block filter threshold.
        max_splice: n_splice filter threshold.
        barcode_tag: SAM tag holding the cell barcode (default ``CB``).
        umi_tag: SAM tag holding the UMI (default ``UB``).
        panel: Optional loaded primer panel (see ``rebveal._enriched``). When
            ``None`` (the default), behavior is byte-identical to v1.3 -- the
            enriched-path blocks/read_seq computation is skipped entirely.
            When supplied, short reads landing inside a validated primer
            amplicon (and passing the low-complexity guard) are rescued past
            the ``min_M`` gate; see :func:`passes_quality_filters`.
        guard: Low-complexity guard toggle forwarded to
            :func:`passes_quality_filters` (default True = guard ON). Only
            meaningful when ``panel`` is supplied.
        mask_bed: Low-complexity mask BED (default packaged, mask ON). None disables it.
        ebv_contigs: The EBV contig allowlist. ``None`` (default) uses
            :data:`DEFAULT_EBV_CONTIGS`. Reads on any other contig -- and
            unmapped reads, whose ``reference_name`` is ``None`` -- are
            dropped BEFORE gene assignment, which is what stops a host read
            whose coordinate numerically falls inside an EBV gene window from
            being counted as that gene.
        strand_mode: How to resolve which strand a read's transcript came from.

            ``"auto"`` (default) measures the library's own strand purity over
            exons that have no opposite-strand neighbour, then applies a strand
            filter only if that purity clears :data:`MIN_STRAND_PURITY`.
            ``"antisense"`` / ``"sense"`` force the convention. ``"unstranded"``
            disables the filter, reproducing pre-fix behaviour.

            Auto is the default because strandedness is a property of the
            library as built, not of the protocol on paper. Measured: 100.0%
            in two primary-cell libraries, but the LCL GEX libraries sit
            near 50%. Forcing a filter onto those would discard about half
            of every gene's reads and return no BART-vs-BALF separation for it.

            The stats dict reports ``strand_purity``, ``strand_purity_n`` and
            the ``strand_filter`` actually applied, so a run never leaves this
            decision implicit.
        reference_fasta: One path, or several, whose sequences let a spliced
            read's GT..AG / CT..AC intron motif name its own transcript strand.
            ``None`` disables the motif path entirely.

            The contig NAMES in these files must match the contigs the reads
            are aligned to; lookup is by name. A reference for the wrong contig
            leaves ``n_strand_from_motif`` at 0 in a way that is otherwise
            indistinguishable from a library with no spliced reads, so that
            case is warned about and counted in ``n_motif_no_contig_seq``.

    Returns:
        Tuple of:
            - ``{threshold: {barcode: {gene_name: {umi: read_count}}}}``.
              Each innermost dict records every UMI that contributed reads
              to this (barcode, gene, threshold) cell and how many distinct
              sequenced fragments backed it. Two filter-passing alignments
              with one query name (the R2 read and the R1 cDNA of one read
              pair) count once. This enables downstream ambient-singleton
              rejection.
            - Stats dict with counts of reads at each filter stage. When
              ``panel`` is supplied, also includes ``n_in_amplicon`` (quality-
              passing reads overlapping a panel amplicon) and
              ``n_amplicon_rescued`` (the subset rescued past ``min_M`` only
              via the amplicon). Both are 0 when ``panel`` is ``None``.
              ``n_dropped_lowcomplexity`` counts mask drops (0 if none).
              ``n_strand_from_motif`` / ``n_strand_motif_disagreed`` /
              ``n_motif_no_contig_seq`` / ``reference_fasta_contigs`` report
              whether splice-motif strand assignment actually ran, which a
              bare zero cannot.
              Three non-counter diagnostic keys are also present:
              ``bam_references`` (the BAM header's contig tuple),
              ``ebv_contigs`` (the allowlist actually applied) and
              ``primary_by_contig`` (``{contig: n_primary}``) -- these are
              what turn a zero into an actionable error message rather than
              a silent empty pickle.
    """
    contigs: Tuple[str, ...] = (
        tuple(ebv_contigs) if ebv_contigs is not None
        else _derive_ebv_contigs(intervals)
    )
    contig_set = frozenset(contigs)
    # Read support is counted in sequenced fragments: the R2 read and the R1
    # cDNA of one read pair share a query name and count once per molecule.
    tally = FragmentTally(MATCH_FRAC_THRESHOLDS)
    umi_scan = TemplatedUmiScan()

    # Imported here: `_capture_mode` imports this module at load time.
    from rebveal._capture_mode import strip_bc_suffix

    stats: Dict[str, object] = {
        "n_total": 0,
        "n_primary": 0,
        "n_with_cb_ub": 0,
        "n_pass_quality": 0,
        "n_gene_assigned": 0,
        "n_dropped_no_cigar": 0,
        "n_dropped_quality": 0,
        "n_dropped_no_tags": 0,
        "n_dropped_no_gene": 0,
        "n_dropped_wrong_contig": 0,
        "n_trjunc_crossing": 0,
        "n_trjunc_projected": 0,
        "n_trjunc_unprojectable": 0,
        "n_amplicon_rescued": 0,
        "n_in_amplicon": 0,
        "n_dropped_lowcomplexity": 0,
        "strand_purity": None,
        "strand_purity_n": 0,
        "strand_filter": "unstranded",
        "n_strand_from_motif": 0,
        "n_strand_motif_disagreed": 0,
        "n_motif_no_contig_seq": 0,
        "reference_fasta_contigs": (),
    }

    # Contig sequences, for reading splice motifs. Optional: without them the
    # motif path is simply skipped and strand falls back to read orientation.
    #
    # Accepts several FASTAs because the rescue substrate is three contigs in
    # three separate packaged files (V01555.2, EBV_DEL, V01555_TRJUNC). Loading
    # only one of them leaves the others' reads with no sequence to read a
    # motif out of -- on one real library, 9.3M of 17.7M primary reads sit on
    # EBV_DEL / V01555_TRJUNC.
    contig_seqs: Optional[Dict[str, str]] = None
    if reference_fasta is not None:
        fasta_paths = (
            [Path(reference_fasta)]
            if isinstance(reference_fasta, (str, Path))
            else [Path(p) for p in reference_fasta]
        )
        contig_seqs = {}
        for fasta_path in fasta_paths:
            contig_seqs.update(_load_contig_seqs(fasta_path))
        stats["reference_fasta_contigs"] = tuple(sorted(contig_seqs))
        logger.info("loaded %d contig sequences for splice-motif strand: %s",
                    len(contig_seqs), sorted(contig_seqs))
        # A FASTA that names a different contig than the annotation is the
        # failure this guard exists for: `contig_seqs.get(read_contig)` then
        # returns None for every read and the motif path silently never runs.
        # `n_strand_from_motif == 0` on its own cannot be told apart from a
        # library with no spliced reads, so say it out loud here.
        annotated = {iv[3] for iv in intervals}
        if annotated and not (annotated & set(contig_seqs)):
            logger.warning(
                "reference FASTA provides %s but the annotation is on %s -- "
                "no read can be looked up, so splice-motif strand assignment "
                "will NOT run. In an effectively-unstranded library that "
                "leaves BART (+) and BALF (-) inseparable.",
                sorted(contig_seqs) or "<nothing>", sorted(annotated),
            )

    if strand_mode not in ("auto", "antisense", "sense", "unstranded"):
        raise ValueError(
            f"unknown strand_mode {strand_mode!r}; expected one of "
            "'auto', 'antisense', 'sense', 'unstranded'"
        )

    strand_filter = None if strand_mode in ("auto", "unstranded") else strand_mode
    if strand_mode == "auto":
        purity, n_obs = _probe_strand_purity(bam_path, intervals, contig_set)
        stats["strand_purity"] = purity
        stats["strand_purity_n"] = n_obs
        # The verdict comes from `_strand_ambiguity.classify_strand`, which is
        # the module that owns this decision. It used to be made inline here
        # against MIN_STRAND_PURITY = 0.90, demanding <=10.0% antisense to call
        # a library sense-stranded -- so two GEX libraries at 10.1% and 12.9%
        # were both declared "effectively UNSTRANDED" and got the SAME treatment
        # as a third at 47.0%, which really is unstranded. Under that rule the
        # filter was switched off on plainly stranded libraries and reads were
        # credited to BOTH members of every antisense-overlapping pair.
        #
        # Measured blast radius before the change (filter forced on vs auto):
        # molecules 76->75, 80->80, 77->77, 52->50 across four libraries. Per-cell
        # counts, and therefore calls, barely move. What moves is GENE
        # ATTRIBUTION -- BALF3 30->27, EBER2 19->6 -- which is exactly what the
        # filter exists to fix.
        state = classify_strand(purity, n_obs, min_obs=_STRAND_PROBE_MIN_READS)
        stats["strand_state"] = state
        if state == ANTISENSE:
            strand_filter = "antisense"
        elif state == SENSE:
            strand_filter = "sense"
        elif n_obs < _STRAND_PROBE_MIN_READS:
            logger.warning(
                "%s: only %d reads over unambiguous exons; too few to judge "
                "strandedness, leaving the strand filter OFF. This is "
                "INDETERMINATE, not a finding that the library is unstranded.",
                bam_path.name, n_obs,
            )
        else:
            logger.warning(
                "%s: strand purity %.1f%% over %d reads sits in the "
                "indeterminate band %s -- leaving the strand filter off. BART "
                "(+) and BALF (-) counts CANNOT be separated for this sample.",
                bam_path.name, 100.0 * purity, n_obs, INDETERMINATE_BAND,
            )
    if strand_filter:
        stats["strand_filter"] = strand_filter

    # Coordinate-system guard. `panel.amplicons` are intervals on the panel's
    # OWN reference, compared (via `in_amplicon`/`amplicon_genes`) against read
    # blocks. A panel from the wrong genome silently mislocates every amplicon:
    # the references differ in length (172,281 vs 171,823 bp) and the offset is
    # not even constant (see reference/v01555_to_nc007605.chain.tsv).
    #
    # This must be checked against the BAM's OWN contigs. It used to compare
    # `panel.reference != EBV_CONTIG`, a module constant permanently equal to
    # "NC_007605.1", which inverted the check in practice: on a star_RESCUE BAM
    # it ACCEPTED the NC panel (amplicons ~12 kb off) and REJECTED the correct
    # V01555.2 one. The `contigs` allowlist is no good either -- its default
    # names both genomes, so it matches whatever it is asked about.
    try:
        with pysam.AlignmentFile(str(bam_path), "rb") as _hdr:
            _bam_refs = tuple(_hdr.references)
    except (OSError, ValueError):
        _bam_refs = ()
    _ebv_present = tuple(c for c in _bam_refs if c in set(contigs)) or _bam_refs

    # Resolve the mask from THIS BAM's build. The old default was the
    # NC_007605 mask, whose only contig a rescue BAM does not have -- so it
    # matched nothing and 8,249 bp of V01555.2 (4.79%) plus 2,456 bp of
    # EBV_DEL (20.8%) were counted unmasked. `None` still means "no mask".
    # Same sentinel discipline as the mask: a parameter that must be wired by
    # every caller is a parameter that silently is not. This fix was inert until
    # it resolved itself -- exactly how the NC_007605 mask matched nothing on a
    # rescue BAM. `None` still means "do not project".
    if duplicate_arms is RESOLVE:
        try:
            from rebveal._reference_set import resolve_reference_set
            duplicate_arms = resolve_reference_set(_ebv_present).duplicate_arms
        except ValueError:
            duplicate_arms = None
        if duplicate_arms and duplicate_arms["contig"] not in _ebv_present:
            duplicate_arms = None      # build declares it; this BAM lacks it
        if duplicate_arms:
            # Name equality is NOT identity. Verify the contig in THIS BAM has
            # the geometry the spec describes before rewriting any coordinate.
            with pysam.AlignmentFile(str(bam_path), "rb") as _hdr:
                _lens = dict(zip(_hdr.references, _hdr.lengths))
            _got = _lens.get(duplicate_arms["contig"])
            if _got != duplicate_arms["length"]:
                logger.warning(
                    "%s: contig %s is %s bp, but the %s build describes it as %s bp. "
                    "Not projecting -- a contig that only shares the name is not "
                    "the same contig.", bam_path.name, duplicate_arms["contig"],
                    _got, "rescue", duplicate_arms["length"])
                duplicate_arms = None

    if mask_bed is RESOLVE:
        try:
            from rebveal._reference_set import resolve_reference_set
            mask_bed = resolve_reference_set(_ebv_present).lowcomplexity_bed
        except ValueError:
            logger.warning(
                "no packaged reference matches contigs %s; no low-complexity "
                "mask applied", sorted(set(_ebv_present))[:4])
            mask_bed = None
    if panel is not None and not panel_matches_contigs(panel.reference, _ebv_present):
        raise ValueError(
            f"Primer panel '{panel.name}' is built in {panel.reference} "
            f"coordinates, but this BAM's EBV contigs are {sorted(_ebv_present)}. "
            f"Amplicon "
            f"windows would land on the wrong loci. Use a panel whose "
            f"'reference:' matches this BAM (panel names resolve to "
            f"NC_007605 builds by default; V01555.2 builds sit one level up "
            f"in the panel directory, e.g. reference/primers/v1.yaml), or "
            f"re-derive this panel against the substrate."
        )

    # Mask spans are per-contig: the packaged BED is keyed on contig name, and
    # V01555.2 / EBV_DEL coordinates are NOT interchangeable with NC_007605.1
    # (the reference genomes differ by a ~12 kb deletion). Resolving one
    # contig's spans and applying them to every contig would mask the wrong
    # windows. This supersedes the single-contig `mask_spans` that stood here:
    # the read loop below resolves per-contig spans itself, so a module-level
    # single-contig binding would be dead code that reads as authoritative.
    mask_by_contig: Dict[str, List[Tuple[int, int]]] = (
        {c: resolve_mask_spans(mask_bed, c) for c in contigs} if mask_bed else {}
    )
    any_mask = any(mask_by_contig.values())
    primary_by_contig: Counter = Counter()
    # Reads on a KNOWN EBV contig that the active allowlist leaves out. Zero
    # counted reads with any of these is a wrong allowlist, not a zero.
    dropped_ebv_by_contig: Counter = Counter()
    known_ebv_outside_allowlist = set(DEFAULT_EBV_CONTIGS) - contig_set

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        stats["bam_references"] = tuple(bam.references)
        stats["ebv_contigs"] = contigs
        for read in bam.fetch(until_eof=True):
            stats["n_total"] += 1

            # Contig guard: on a combined host+EBV reference, a host read's
            # coordinate can numerically fall inside an EBV gene's exon
            # window. Only reads aligned to an allowlisted EBV contig are
            # eligible to be counted as EBV genes -- everything else (any
            # host contig, or an unmapped read where reference_name is
            # None) is dropped here, before any other filter runs.
            read_contig = read.reference_name
            if read_contig not in contig_set:
                stats["n_dropped_wrong_contig"] += 1
                if read_contig in known_ebv_outside_allowlist:
                    dropped_ebv_by_contig[read_contig] += 1
                continue

            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            stats["n_primary"] += 1
            primary_by_contig[read_contig] += 1

            cigartuples = read.cigartuples
            if not cigartuples:
                stats["n_dropped_no_cigar"] += 1
                continue

            # Eager only when a panel or the mask is active (else legacy-identical).
            blocks = read.get_blocks() if (panel is not None or any_mask) else None
            read_seq = read.query_sequence if panel is not None else None

            # Resolve the TR-junction contig BEFORE the mask lookup and gene
            # assignment, both of which key on read_contig. A read that does not
            # cross the fusion carries no information the host contig lacks, so
            # it is relabelled onto V01555.2 at its true coordinates.
            if duplicate_arms and read_contig == duplicate_arms["contig"]:
                if blocks is None:
                    blocks = read.get_blocks()
                if crosses_duplicate_fusion(blocks, duplicate_arms):
                    stats["n_trjunc_crossing"] += 1
                else:
                    projected = project_duplicate_blocks(blocks, duplicate_arms)
                    if projected is None:
                        stats["n_trjunc_unprojectable"] += 1
                        continue
                    blocks = projected
                    read_contig = duplicate_arms["host"]
                    stats["n_trjunc_projected"] += 1

            if not passes_quality_filters(
                cigartuples, min_M, max_splice,
                blocks=blocks, read_seq=read_seq, panel=panel, guard=guard,
            ):
                stats["n_dropped_quality"] += 1
                continue
            stats["n_pass_quality"] += 1

            mask_spans = mask_by_contig.get(read_contig, [])
            if mask_spans and _read_entirely_masked(blocks, mask_spans):
                stats["n_dropped_lowcomplexity"] += 1
                continue

            # In enriched mode, resolve which amplicon gene(s) this read hits
            # once; the primer defines gene identity for in-amplicon reads
            # (bypasses GTF-exon coordinate mismatches, e.g. LMP1/LMP2/EBNA3B).
            amp_genes = (
                amplicon_genes(blocks, panel)
                if (panel is not None and blocks is not None)
                else []
            )
            if amp_genes:
                stats["n_in_amplicon"] += 1
                longest_m = max(
                    (ln for op, ln in cigartuples if op == _CIGAR_M), default=0
                )
                if longest_m < min_M:
                    stats["n_amplicon_rescued"] += 1

            try:
                cb = read.get_tag(barcode_tag)
                ub = read.get_tag(umi_tag)
            except KeyError:
                stats["n_dropped_no_tags"] += 1
                continue
            if not cb or cb == "-" or not ub:
                stats["n_dropped_no_tags"] += 1
                continue
            stats["n_with_cb_ub"] += 1

            # Strip the GEM-well suffix (`-1`, `-2`, ...) exactly as the
            # per-cell tables do, so both sides of the join agree.
            bc = strip_bc_suffix(cb)

            read_length = read.query_length or read.infer_read_length() or 0
            mf = compute_match_frac(cigartuples, read_length)
            levels = _qualifying_thresholds(mf)
            if not levels:
                continue

            if blocks is None:
                blocks = read.get_blocks()
            # Enriched: an in-amplicon read is assigned to its primer's gene
            # (amp_genes); the primer targets a specific gene and this is
            # correct even where the GTF exon is mis-annotated. Off-amplicon
            # reads (and all reads when panel=None) use exon-overlap assignment,
            # so the standard path stays byte-identical to v1.3.
            #
            # No strand filter is applied here, deliberately: a gene-specific
            # primer anneals to one strand, so it already fixes strand as well
            # as identity. The consequence worth knowing is that in panel mode
            # BART-vs-BALF separation rests on primer design, not on the
            # measured strand purity below.
            if amp_genes:
                genes = amp_genes
            else:
                # Pass the read's OWN contig, not a module constant: with a
                # multi-contig allowlist an interval must match the contig the
                # read actually aligned to. This is also the second half of
                # the host-decoy guard -- it protects against a stale /
                # mismatched-contig `intervals` list (e.g. a GTF describing a
                # different reference build) matching by coordinate alone.
                # Convert the ALIGNMENT strand into the strand of the mRNA the
                # read came from. Under an antisense-convention library the
                # read aligns opposite to its transcript, so the transcript
                # strand is the flip; under a sense-convention library it is
                # the same. `strand_filter` is None for unstranded libraries,
                # which keeps the historical match-either-strand behaviour.
                if strand_filter == "antisense":
                    tx_strand = "+" if read.is_reverse else "-"
                elif strand_filter == "sense":
                    tx_strand = "-" if read.is_reverse else "+"
                else:
                    tx_strand = None

                # Splice motif overrides read orientation, and supplies strand
                # where orientation cannot. An intron reads GT..AG on the sense
                # strand of its transcript and CT..AC from the other side, so a
                # SPLICED read carries its own strand in the genome sequence
                # whatever the library did. That is the only way to separate
                # BART (+) from BALF (-) in an effectively-unstranded sample,
                # and BART is heavily spliced.
                if contig_seqs is not None:
                    ref = contig_seqs.get(read_contig)
                    if ref is None:
                        # Counted, not ignored: this is the difference between
                        # "no spliced reads" and "loaded the wrong reference".
                        stats["n_motif_no_contig_seq"] += 1
                    if ref is not None:
                        motif_strand, _n = splice_strand_from_blocks(blocks, ref)
                        if motif_strand is not None:
                            if tx_strand is not None and motif_strand != tx_strand:
                                stats["n_strand_motif_disagreed"] = (
                                    stats.get("n_strand_motif_disagreed", 0) + 1
                                )
                            tx_strand = motif_strand
                            stats["n_strand_from_motif"] = (
                                stats.get("n_strand_from_motif", 0) + 1
                            )
                genes = assign_genes_cigar_aware(
                    blocks, intervals, read_contig=read_contig,
                    transcript_strand=tx_strand,
                )
            if not genes:
                stats["n_dropped_no_gene"] += 1
                continue
            stats["n_gene_assigned"] += 1

            # Cumulative binning: this read counts in every bin where its
            # match_frac is at or above the threshold. The v10 caller indexes
            # directly by a chosen threshold and expects that bin to contain
            # all reads that pass that threshold.
            for gene in genes:
                tally.add(bc, gene, ub, read.query_name, len(levels))
            # Scanned here, collapsed after the walk (see below).
            if contig_seqs is not None:
                umi_scan.add(bc, ub, contig_seqs.get(read.reference_name),
                             read.reference_start, read.reference_end,
                             cigartuples, read.is_reverse, read_length)

    # {threshold: {barcode: {gene: {umi: n_fragments}}}}
    out = tally.counts()

    # UMIs copied from the reference upstream of the R1 cDNA. A templated UMI
    # is set by the read's position, so one transcript primed at several sites
    # is recorded as several molecules. The viral sequence is real (each of
    # these reads carries a full cDNA alignment), the molecule COUNT is not, so
    # a cell's templated UMIs of one gene collapse to a single molecule.
    # None when no reference sequence was loaded.
    if contig_seqs is not None:
        stats[TEMPLATED_UMI_KEY] = umi_scan.summary(
            count_molecules(out.get(min(MATCH_FRAC_THRESHOLDS), {})))
        flagged = umi_scan.templated_molecules()
        _thr_min = min(MATCH_FRAC_THRESHOLDS)
        _before = count_molecules(out.get(_thr_min, {}))
        groups: List[Dict[str, object]] = []
        for _thr in list(out):
            out[_thr], groups = collapse_templated(out[_thr], flagged)
        # A UMI assigned to 2 genes has an entry under each, so the groups
        # over-count molecules. Take the molecule figure from the molecule
        # counter, which counts a cell's UMI once however many genes hold it.
        _removed = _before - count_molecules(out.get(_thr_min, {}))
        stats[TEMPLATED_UMI_KEY]["collapsed_groups"] = groups
        stats[TEMPLATED_UMI_KEY]["n_molecules_collapsed"] = _removed
        if _removed:
            logger.warning(
                "%s: collapsed %d templated molecule(s) away across %d "
                "(cell, gene) group(s), one molecule left per group. Their "
                "UMI is reference sequence at the read's position, so a "
                "molecule count cannot be read from them; the survivor keeps "
                "the group's largest read support. Calls are recomputed on "
                "the collapsed counts.",
                bam_path.name, _removed, len(groups))
        warn_if_templated(bam_path.name, stats[TEMPLATED_UMI_KEY])
    else:
        stats[TEMPLATED_UMI_KEY] = None

    # A read on a contig whose sequence was not supplied cannot have its splice
    # motif read, and is skipped with no error. That silently cost 2.8M reads on
    # one library when only V01555.2.fna was passed for a three-contig substrate.
    _skipped = int(stats.get("n_motif_no_contig_seq", 0) or 0)
    _resolved = int(stats.get("n_strand_from_motif", 0) or 0)
    if contig_seqs is not None and _skipped > max(1000, _resolved):
        missing = sorted(set(primary_by_contig) - set(contig_seqs))
        logger.warning(
            "splice-motif strand skipped %s read(s) with no contig sequence "
            "(resolved only %s). Contig(s) present in the BAM but absent from the "
            "reference FASTA: %s. Pass every contig's FASTA, not just the primary.",
            f"{_skipped:,}", f"{_resolved:,}", missing or "<none: check names match>")

    # Is EBER genuine per-cell signal in THIS library, or a bulk amplicon?
    # The answer decides whether excluding it protects the call set or destroys
    # it, and it differs by chemistry: amplicon in TWIST/EBVseq panels, genuine
    # in plain 5' GEX. Getting it wrong cost Younis 23.19 -> 0.43 EBV+ B cells
    # per 10K, from inside the biological range to an apparent zero.
    try:
        from rebveal._eber_policy import detect_eber_amplicon
        eber_prof: Dict[str, Dict[str, int]] = {}
        for _bc, _genes in out[max(MATCH_FRAC_THRESHOLDS)].items():
            _u: Dict[str, int] = {}
            for _g, _umis in _genes.items():
                if _g in ("EBER1", "EBER2"):
                    _u.update(_umis)
            if _u:
                eber_prof[_bc] = _u
        verdict = detect_eber_amplicon(eber_prof)
        stats["eber_verdict"] = verdict.reason
        stats["eber_policy_suggested"] = verdict.policy
        # True, False, or None when the library has too few EBER barcodes to
        # judge. `eber_policy_suggested` is "exclude" for None as well, so it
        # cannot tell an amplicon from an unknown; this can.
        stats["eber_is_amplicon"] = verdict.is_amplicon
        if verdict.is_amplicon is False:
            logger.warning(
                "%s: EBER looks GENUINE here (%s). Under eber_policy: exclude "
                "(the default for enriched preps and for `rebveal call` run "
                "by itself) real per-cell signal in this library is dropped. "
                "`rebveal run` with library_prep: none defaults to include.",
                bam_path.name, verdict.reason)
        elif verdict.is_amplicon is True:
            logger.warning(
                "%s: EBER looks like a bulk AMPLICON here (%s). Under "
                "eber_policy: include (the default for library_prep: none) "
                "it would count as per-cell evidence; exclude is the safe "
                "policy for this library.",
                bam_path.name, verdict.reason)
    except ImportError:
        pass

    stats["primary_by_contig"] = dict(primary_by_contig)
    stats["dropped_ebv_by_contig"] = dict(dropped_ebv_by_contig)

    return out, stats


# --------------------------------------------------------------------------- #
# Enriched-mode auto-confirm
# --------------------------------------------------------------------------- #


def check_amplicon_concentration(stats: Dict[str, object], threshold: float = 0.5) -> Optional[str]:
    """Warn if a declared-enriched run's reads don't concentrate at primer sites.

    Args:
        stats: A ``count_bam`` stats dict (must have ``n_pass_quality`` and
            ``n_in_amplicon``; both are 0 for a non-enriched run).
        threshold: Minimum acceptable in-amplicon fraction of quality-passing
            reads (default 0.5).

    Returns:
        A warning string when the in-amplicon fraction is below ``threshold``,
        else ``None``. Also ``None`` when there are no quality-passing reads
        (nothing to divide by, nothing to warn about).
    """
    npq = stats.get("n_pass_quality", 0)
    if npq == 0:
        return None
    frac = stats.get("n_in_amplicon", 0) / npq
    if frac < threshold:
        return (f"[enriched] only {frac:.0%} of passing EBV reads fall in "
                f"declared-panel amplicons (< {threshold:.0%}). Wrong --panel, "
                f"or data is not enriched?")
    return None


# --------------------------------------------------------------------------- #
# Fail-loud guards
# --------------------------------------------------------------------------- #


def _zero_reference_matched(stats: Dict[str, object]) -> bool:
    """Whether a zero-read BAM was at least aligned to a matching reference.

    True when an allowlisted EBV contig is in the BAM header and no read sat on
    a known EBV contig outside the allowlist.
    """
    references = set(stats.get("bam_references", ()))
    expected = tuple(stats.get("ebv_contigs", DEFAULT_EBV_CONTIGS))
    in_header = any(c in references for c in expected)
    return in_header and not stats.get("dropped_ebv_by_contig")


def _assert_reads_survived(
    sample_id: str,
    bam_path: Path,
    stats: Dict[str, object],
    gtf_contigs: set,
    panel: Optional["PrimerPanel"] = None,
) -> bool:
    """Raise :class:`NoEbvReadsError` on the two silent-zero reference mismatches.

    Both failure modes previously produced a valid, empty pickle and exit 0,
    which is indistinguishable from a genuine cohort-wide zero:

    1. **Contig mismatch.** None of the allowlisted EBV contigs is in the BAM
       header, so no read could ever have been kept. Feeding `star_RESCUE`
       BAMs (``V01555.2`` / ``EBV_DEL`` / ``V01555_TRJUNC``) to a builder
       pinned to ``NC_007605.1`` drops every read here. Decided from the
       HEADER, never from the count: when an allowlisted contig is present and
       no read landed on it, the reference matched and the sample simply
       carries no EBV reads. That is the expected outcome for most unenriched
       PBMC libraries, so it is returned as ``True`` and logged, not raised.
       Raising on it killed the first real 3' run (GSM8023480, 124.6M read
       pairs, ``NC_007605.1`` in both lists) with a message blaming the
       reference.
    2. **Annotation mismatch.** Reads DID land on an EBV contig, but the GTF
       describes a different reference build entirely, so no interval can ever
       match and every read dies at gene assignment. Checked structurally
       (contig-set disjointness), never inferred from a count, so a genuinely
       EBV-negative sample is never mistaken for a broken one.

    Args:
        sample_id: Sample being counted (for the message).
        bam_path: BAM being counted (for the message).
        stats: The ``count_bam`` stats dict.
        gtf_contigs: Contig names appearing in the loaded GTF intervals.
        panel: Active primer panel. In enriched mode a primer, not the GTF,
            defines gene identity, so check 2 does not apply.

    Returns:
        ``True`` when the sample has zero EBV reads on a reference that does
        carry an allowlisted contig (a real zero), ``False`` otherwise.

    Raises:
        NoEbvReadsError: On either mismatch.
    """
    references = stats.get("bam_references", ())
    expected = stats.get("ebv_contigs", DEFAULT_EBV_CONTIGS)
    if not stats.get("n_primary", 0):
        in_header = [c for c in tuple(expected) if c in set(references)]
        stranded = stats.get("dropped_ebv_by_contig") or {}
        if stranded:
            # Header overlap alone would wave this through: an allowlisted
            # contig is present, yet the reads themselves sit on an EBV contig
            # the allowlist excludes (e.g. `[EBV_DEL]` against a BAM whose
            # reads are all on the main genome).
            raise NoEbvReadsError(
                f"{sample_id}: ZERO primary reads survived the EBV contig filter "
                f"({bam_path}), but reads DID align to EBV contig(s) the "
                f"allowlist excludes: {stranded}.\n"
                f"  Expected EBV contigs: {tuple(expected)}\n"
                "  The allowlist does not match this alignment, so this is a "
                "reference mismatch, not a biological zero. Fix it with "
                "`--ebv-contig` (repeatable) or `pipeline.ebv_contigs` in the "
                "config."
            )
        if in_header:
            if panel is None and gtf_contigs and not (set(in_header) & gtf_contigs):
                # Check 2 below needs a read to trip on. Without this, an
                # all-zero cohort annotated with the wrong build finishes
                # without complaint.
                raise NoEbvReadsError(
                    f"{sample_id}: this BAM carries EBV contig(s) {in_header} but "
                    f"the GTF annotates {sorted(gtf_contigs)} -- no interval can "
                    f"ever match ({bam_path}).\n"
                    "  The GTF and the alignment reference must be the same "
                    "build. Pass the matching GTF with `--gtf`."
                )
            logger.warning(
                "%s: 0 reads on the EBV contig(s) %s, which ARE in this BAM's "
                "header (%s). The reference matched; no read aligned to it. "
                "Recorded as zero EBV reads. Read that as UNDETERMINED at this "
                "depth, never as EBV-negative. To rule out a failed alignment, "
                "check the host mapping rate in STAR's Log.final.out next to "
                "this BAM.",
                sample_id, in_header, bam_path,
            )
            return True
        raise NoEbvReadsError(
            f"{sample_id}: ZERO primary reads survived the EBV contig filter "
            f"({bam_path}).\n"
            f"  BAM contigs (references): {tuple(references)}\n"
            f"  Expected EBV contigs:     {tuple(expected)}\n"
            f"  Reads examined: {stats.get('n_total', 0)}; "
            f"dropped on contig: {stats.get('n_dropped_wrong_contig', 0)}\n"
            "  None of the expected EBV contigs is in this BAM's header, so this "
            "is a reference mismatch, not a biological zero. "
            "Set the allowlist to match your substrate with `--ebv-contig` "
            "(repeatable) or `pipeline.ebv_contigs` in the config."
        )
    present = {c for c in tuple(expected) if stats.get("primary_by_contig", {}).get(c)}
    if panel is None and gtf_contigs and present and not (present & gtf_contigs):
        raise NoEbvReadsError(
            f"{sample_id}: reads aligned to EBV contig(s) {sorted(present)} but the "
            f"GTF annotates {sorted(gtf_contigs)} -- no interval can ever match, so "
            "every read would die at gene assignment and the pickle would be empty "
            f"({bam_path}).\n"
            "  The GTF and the alignment reference must be the same build. Pass the "
            "matching GTF with `--gtf`."
        )
    return False


# --------------------------------------------------------------------------- #
# Manifest-driven cohort build
# --------------------------------------------------------------------------- #


def load_manifest(path: Path) -> List[Tuple[str, Path]]:
    """Load a sample manifest TSV/CSV with ``sample_id`` and ``bam_path`` columns.

    Args:
        path: Path to a tab- or comma-delimited file with a header row
            containing at least ``sample_id`` and ``bam_path``.

    Returns:
        List of ``(sample_id, bam_path)`` tuples in file order.

    Raises:
        FileNotFoundError: If ``path`` does not exist.
        ValueError: If required columns are missing.
    """
    if not path.exists():
        raise FileNotFoundError(f"Manifest not found: {path}")

    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    rows: List[Tuple[str, Path]] = []
    with path.open() as f:
        reader = csv.DictReader(f, delimiter=delimiter)
        if reader.fieldnames is None or not {"sample_id", "bam_path"}.issubset(reader.fieldnames):
            raise ValueError(
                f"Manifest {path} must have columns 'sample_id' and 'bam_path'; "
                f"found {reader.fieldnames}"
            )
        for row in reader:
            sid = row["sample_id"].strip()
            bam = row["bam_path"].strip()
            if sid and bam:
                rows.append((sid, Path(bam)))
    return rows


def build_cohort_pickle(
    samples: List[Tuple[str, Path]],
    intervals: List[Tuple[int, int, str, str]],
    out_path: Path,
    min_M: int = DEFAULT_MIN_M,
    max_splice: int = DEFAULT_MAX_SPLICE,
    panel: Optional["PrimerPanel"] = None,
    guard: bool = True,
    ebv_contigs: Optional[Iterable[str]] = None,
    allow_empty: bool = False,
    strand_mode: str = "auto",
    reference_fasta: Optional[Path] = None,
    mask_bed=RESOLVE,
    duplicate_arms=RESOLVE,
) -> Dict[str, Dict[float, Dict[str, Dict[str, Dict[str, int]]]]]:
    """Build the multi-threshold pickle for a list of samples.

    Args:
        samples: Sequence of ``(sample_id, bam_path)`` tuples.
        intervals: Sorted GTF exon intervals.
        out_path: Where to write the pickle.
        min_M: max_single_M_block filter threshold.
        max_splice: n_splice filter threshold.
        panel: Optional loaded primer panel (enriched/EBVseq mode). ``None``
            (the default) is byte-identical to v1.3 -- no rescue, no
            amplicon-concentration warning.
        strand_mode: forwarded to :func:`count_bam`; measures the library's own
            strand purity and applies a strand filter only if it clears.
        mask_bed: Low-complexity mask, forwarded to :func:`count_bam`. MUST come
            from the same build as the BAM. The default is the NC_007605 mask,
            and until this parameter existed it was the only thing `count_bam`
            ever received: on a star_RESCUE BAM those intervals name a contig
            that is not present, so the mask matched nothing and 8,249 bp of
            V01555.2 (4.79%) plus 2,456 bp of EBV_DEL (20.8%) were counted
            unmasked. Pass ``ReferenceSet.lowcomplexity_bed`` rather than
            relying on the default.
        reference_fasta: forwarded to :func:`count_bam`. Without it the
            splice-motif strand path never runs, which matters because two of
            four samples measured here are effectively unstranded and motif is
            then the ONLY way to separate BART (+) from BALF (-).
        guard: Low-complexity guard toggle forwarded to ``count_bam`` /
            ``passes_quality_filters`` (default True = guard ON).
        ebv_contigs: EBV contig allowlist forwarded to ``count_bam``
            (``None`` = :data:`DEFAULT_EBV_CONTIGS`).
        allow_empty: Escape hatch. When ``True``, the reference-mismatch
            checks are skipped and a sample with zero surviving reads is always
            written as an empty entry. It is not needed for an ordinary zero:
            a sample whose BAM carries an allowlisted EBV contig and simply has
            no reads on it is built without this flag. A zero forced through
            here on an unmatched reference is recorded in the sidecar as
            ``zero_ebv_reference_matched: false``, so it cannot be mistaken
            for a real one.

    Returns:
        The written pickle data structure (v2 format with per-UMI read counts).

    Raises:
        FileNotFoundError: If a BAM in the manifest is missing.
        NoEbvReadsError: On a reference mismatch that would otherwise produce
            a valid, empty, exit-0 pickle: none of the allowlisted EBV contigs
            is in the BAM header, reads sit on an EBV contig the allowlist
            excludes, or the GTF annotates none of the EBV contigs present.
            Zero reads on a matched reference does NOT raise.
    """
    pkl: Dict[str, Dict[float, Dict[str, Dict[str, Dict[str, int]]]]] = {}
    gtf_contigs = {iv[3] for iv in intervals}
    per_library: Dict[str, dict] = {}
    for sample_id, bam_path in samples:
        if not bam_path.exists():
            raise FileNotFoundError(f"BAM not found for {sample_id}: {bam_path}")
        logger.info("Counting %s (%s)", sample_id, bam_path)
        sample_counts, stats = count_bam(
            bam_path, intervals, min_M=min_M, max_splice=max_splice,
            panel=panel, guard=guard, ebv_contigs=ebv_contigs,
            strand_mode=strand_mode, reference_fasta=reference_fasta,
            mask_bed=mask_bed,
            duplicate_arms=duplicate_arms,
        )
        # Per-library resolution facts, for the sidecar. These decide how downstream
        # scoring may read the counts (an unstranded library cannot separate BART
        # from antisense BALF), and today they are logged and then discarded.
        per_library[sample_id] = {
            "bam": str(bam_path),
            "strand_purity": stats.get("strand_purity"),
            "strand_purity_n": stats.get("strand_purity_n"),
            "strand_filter": stats.get("strand_filter"),
            "strand_resolved": stats.get("strand_filter") not in (None, "unstranded"),
            "n_primary": stats.get("n_primary"),
            "n_gene_assigned": stats.get("n_gene_assigned"),
            "n_dropped_no_gene": stats.get("n_dropped_no_gene"),
            "n_dropped_lowcomplexity": stats.get("n_dropped_lowcomplexity"),
            "duplicate_contig_crossing": stats.get("n_trjunc_crossing"),
            "duplicate_contig_projected": stats.get("n_trjunc_projected"),
            "duplicate_contig_unprojectable": stats.get("n_trjunc_unprojectable"),
            # The EBER verdict has to outlive the build. It is decided here,
            # from this library's own reads, but the policy that consumes it is
            # resolved in `_run.load_run_config` BEFORE any BAM is opened -- so
            # without persisting it the caller can only warn, and a genuine-EBER
            # library silently reports zero under the default `exclude`.
            "eber_verdict": stats.get("eber_verdict"),
            "eber_policy_suggested": stats.get("eber_policy_suggested"),
            "eber_is_amplicon": stats.get("eber_is_amplicon"),
            # Molecules whose UMI is reference sequence, not a random tag.
            # A diagnostic: nothing downstream reads it yet.
            TEMPLATED_UMI_KEY: stats.get(TEMPLATED_UMI_KEY),
        }
        if not allow_empty:
            _assert_reads_survived(sample_id, bam_path, stats, gtf_contigs, panel)
        # Recorded for every library, zero or not, so a reader of the sidecar
        # can tell "no EBV reads" from "this key was never written".
        is_zero = not stats.get("n_primary", 0)
        per_library[sample_id]["zero_ebv_reads"] = is_zero
        # None when there are reads. False only reachable with allow_empty: a
        # zero pushed through on a reference that does not match.
        per_library[sample_id]["zero_ebv_reference_matched"] = (
            _zero_reference_matched(stats) if is_zero else None)
        pkl[sample_id] = sample_counts
        # Enriched-mode auto-confirm: only meaningful when a panel is active
        # (n_in_amplicon/n_pass_quality are both 0 for a non-enriched run,
        # which would otherwise divide 0/N and spuriously warn every time).
        if panel is not None:
            warn = check_amplicon_concentration(stats)
            if warn:
                logger.warning("%s: %s", sample_id, warn)
        # Cross-bin totals for a visible sanity check per sample.
        # Inner dicts are {umi: read_count}; UMI count is len(), read count
        # is sum of values -- we log both.
        bc_01 = sample_counts.get(0.1, {})
        bc_05 = sample_counts.get(0.5, {})
        n_bc_01 = len(bc_01)
        n_umi_01 = sum(len(inner) for g in bc_01.values() for inner in g.values())
        n_read_01 = sum(sum(inner.values()) for g in bc_01.values() for inner in g.values())
        n_bc_05 = len(bc_05)
        n_umi_05 = sum(len(inner) for g in bc_05.values() for inner in g.values())
        # Enriched mode: surface the rescue/drop counters so a cluster Gate 0
        # run can tell at a glance whether real reads are dying on the
        # min_M/low-complexity guard instead of being rescued.
        enriched_suffix = (
            " | enriched: in_amplicon=%d rescued=%d dropped_quality=%d" % (
                stats["n_in_amplicon"], stats["n_amplicon_rescued"],
                stats["n_dropped_quality"],
            )
            if panel is not None else ""
        )
        logger.info(
            "  %s: primary=%d pass_quality=%d gene_assigned=%d "
            "| t=0.1: %d bc / %d UMI / %d reads | t=0.5: %d bc / %d UMI%s",
            sample_id,
            stats["n_primary"],
            stats["n_pass_quality"],
            stats["n_gene_assigned"],
            n_bc_01, n_umi_01, n_read_01, n_bc_05, n_umi_05,
            enriched_suffix,
        )
        # Always log the strand decision and whether the splice motif actually
        # fired. `n_strand_from_motif` used to be computed and then discarded,
        # so "is motif strand assignment running?" was unanswerable from a
        # run's output -- and on the real substrate the answer was no.
        purity = stats.get("strand_purity")
        logger.info(
            "  %s: strand_purity=%s (n=%s) strand_filter=%s motif_strand=%d "
            "motif_disagreed=%d motif_no_contig_seq=%d ref_fasta_contigs=%s",
            sample_id,
            "n/a" if purity is None else "%.1f%%" % (100.0 * purity),
            stats.get("strand_purity_n", 0),
            stats.get("strand_filter", "unstranded"),
            stats.get("n_strand_from_motif", 0),
            stats.get("n_strand_motif_disagreed", 0),
            stats.get("n_motif_no_contig_seq", 0),
            list(stats.get("reference_fasta_contigs", ())) or "<none loaded>",
        )
        # Always log WHICH EBV contig(s) the reads came from. A run whose
        # counts silently collapsed because the substrate changed underneath
        # it is otherwise invisible in the log.
        logger.info(
            "  %s: primary reads by EBV contig: %s (allowlist %s; "
            "%d read(s) dropped as non-EBV)",
            sample_id,
            stats.get("primary_by_contig", {}) or "<none>",
            list(stats.get("ebv_contigs", ())),
            stats.get("n_dropped_wrong_contig", 0),
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("wb") as f:
        pickle.dump(pkl, f, protocol=4)

    # The pickle is {sample: {threshold: {bc: {gene: {umi: n}}}}} and carries NO
    # build, GTF path or md5, so `_call_internal` could not know what annotated
    # it -- and reported `ebv_nc007605.gtf` for every run regardless, md5ing a
    # file that may not have been used. That is worse than a missing field: it
    # looks auditable. This sidecar is greppable, moves no historical number, and
    # records every degradation a reader needs in order to trust the counts.
    _write_reference_sidecar(out_path, intervals, gtf_contigs, per_library)
    logger.info("Wrote %s (%d samples)", out_path, len(pkl))
    return pkl


def sidecar_path(pickle_path: Path) -> Path:
    """Where :func:`build_cohort_pickle` records what produced a pickle."""
    return Path(str(pickle_path) + ".reference.json")


def _write_reference_sidecar(out_path, intervals, gtf_contigs, per_library) -> None:
    import hashlib
    import json as _json
    ref: Dict[str, object] = {"contigs": sorted(gtf_contigs), "libraries": per_library,
                              SIDECAR_UNIT_KEY: UNIT_FRAGMENT}
    try:
        from rebveal._reference_set import resolve_reference_set
        rs = resolve_reference_set(gtf_contigs)
        ref["build"] = rs.build
        ref["gtf"] = str(rs.gtf)
        ref["lowcomplexity_bed"] = str(rs.lowcomplexity_bed) if rs.lowcomplexity_bed else None
        ref["catalog"] = str(rs.catalog) if rs.catalog else None
        ref["duplicate_arms"] = rs.duplicate_arms
        if Path(rs.gtf).exists():
            ref["gtf_md5"] = hashlib.md5(Path(rs.gtf).read_bytes()).hexdigest()
    except ValueError as exc:
        ref["build"] = None
        ref["resolution_error"] = str(exc)
    # Panel coverage against the GTF ACTUALLY in use -- both panels, not just one.
    try:
        from rebveal._run import _DEF_LATENCY, _DEF_LYTIC, check_panel_against_gtf
        present = {iv[2] for iv in intervals}
        ref["panel_latency_missing"] = check_panel_against_gtf(_DEF_LATENCY, present)
        ref["panel_lytic_missing"] = check_panel_against_gtf(_DEF_LYTIC, present)
    except ImportError:                                   # pragma: no cover
        pass
    sp = sidecar_path(out_path)
    sp.write_text(_json.dumps(ref, indent=2, default=str) + "\n")
    logger.info("Wrote reference sidecar %s (build=%s)", sp, ref.get("build"))


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #


def _parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build a rebveal multi-threshold pickle from STAR BAMs.",
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--manifest",
        type=Path,
        help="Path to a TSV/CSV with sample_id,bam_path columns.",
    )
    source.add_argument(
        "--bam",
        type=Path,
        help="Single BAM path (requires --sample-id).",
    )
    parser.add_argument(
        "--sample-id",
        type=str,
        help="Sample ID when using --bam.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output pickle path.",
    )
    parser.add_argument(
        "--gtf",
        type=Path,
        default=None,
        help="GTF path. Default: RESOLVED FROM THE BAM's contigs "
             f"(rescue -> ebv_rescue.gtf, NC_007605 -> {DEFAULT_GTF.name}). "
             "An explicit path always wins.",
    )
    parser.add_argument(
        "--min-M",
        type=int,
        default=DEFAULT_MIN_M,
        help=f"max_single_M_block filter (default {DEFAULT_MIN_M}).",
    )
    parser.add_argument(
        "--max-splice",
        type=int,
        default=DEFAULT_MAX_SPLICE,
        help=f"n_splice filter (default {DEFAULT_MAX_SPLICE}).",
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Path to a pipeline config.yaml with a 'pipeline:' section "
             "(reads pipeline.enriched / pipeline.panel; CLI flags win).",
    )
    parser.add_argument(
        "--enriched",
        action="store_true",
        help="EBVseq/primer-enriched mode: rescue short amplicon reads "
             "(see rebveal._enriched). Also settable via pipeline.enriched "
             "in --config.",
    )
    parser.add_argument(
        "--panel",
        default=None,
        help="Primer panel name or YAML path. Default 'v2' when --enriched. "
             "CLI > pipeline.panel (--config) > 'v2'. Only v1 ships with the "
             "public package; other named panels are found through "
             "REBVEAL_PANEL_DIR or `panel_dir:` in --config.",
    )
    parser.add_argument(
        "--no-low-complexity-guard",
        action="store_true",
        help="(legacy) disable the enriched low-complexity guard, so any "
             "short read landing in a validated amplicon is rescued "
             "regardless of sequence complexity. Default: guard ON.",
    )
    parser.add_argument(
        "--reference-fasta",
        action="append",
        default=None,
        metavar="FASTA",
        help="Reference sequence for splice-motif strand assignment. "
             "Repeatable. Default: the packaged sequences covering the "
             "contigs actually in play, or a .fna beside --gtf if present. "
             "The motif is the ONLY way to separate BART (+) from BALF (-) "
             "in an effectively-unstranded library.",
    )
    parser.add_argument(
        "--ebv-contig",
        action="append",
        default=None,
        metavar="NAME",
        help="EBV contig to count reads from. Repeatable; replaces the "
             f"default allowlist {list(DEFAULT_EBV_CONTIGS)}. Reads on any "
             "other contig are dropped before gene assignment (host decoy). "
             "Also settable via pipeline.ebv_contigs in --config; CLI wins.",
    )
    parser.add_argument(
        "--allow-empty",
        action="store_true",
        help="Write an empty entry instead of failing when a sample yields "
             "zero reads on the EBV contig allowlist. Off by default: a "
             "silently-empty pickle is indistinguishable from a real "
             "cohort-wide zero.",
    )
    parser.add_argument(
        "--log-level",
        type=str,
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        help="Logging level (default INFO).",
    )
    args = parser.parse_args(argv)
    if args.bam is not None and not args.sample_id:
        parser.error("--bam requires --sample-id")
    return args


def main(argv: Optional[List[str]] = None) -> int:
    args = _parse_args(argv)
    # Force line-buffered stdout so per-sample progress shows up in SLURM
    # logs while the job is still running, not only at process exit.
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except AttributeError:
        pass  # older Python
    logging.basicConfig(
        level=args.log_level,
        format="%(asctime)s %(levelname)s %(message)s",
        stream=sys.stdout,
    )

    if args.manifest is not None:
        samples = load_manifest(args.manifest)
        if not samples:
            logger.error("Manifest %s is empty", args.manifest)
            return 2
    else:
        samples = [(args.sample_id, args.bam)]

    # Resolve the GTF from the DATA, not from a module default. Counting a
    # star_RESCUE BAM against the NC_007605 GTF assigns V01555.2 reads to
    # NC_007605 exon windows: measured on one hybrid-capture library as 3,209,357
    # gene-assigned reads collapsing to 532 UMIs across 83 barcodes.
    args.gtf = resolve_gtf_for_bam(samples[0][1], explicit=args.gtf)
    logger.info("Loading GTF: %s", args.gtf)
    intervals = load_gtf_intervals(args.gtf)
    logger.info("Loaded %d exon intervals", len(intervals))

    # --- Enriched/EBVseq mode: --config (pipeline.enriched/panel) + CLI flags ---
    # CLI flags always win over --config; --config supplies defaults when the
    # corresponding CLI flag is absent. Mirrors the --config convention in
    # _call_internal.py (top-level 'pipeline:' section).
    cfg: Dict = {}
    if args.config is not None:
        if not args.config.exists():
            raise FileNotFoundError(f"Config not found: {args.config}")
        import yaml
        with args.config.open() as f:
            cfg = yaml.safe_load(f) or {}
    pipeline_cfg = cfg.get("pipeline", {}) or {}

    enriched = args.enriched or pipeline_cfg.get("enriched", False)
    guard = not args.no_low_complexity_guard
    panel = None
    if enriched:
        panel_name = args.panel or pipeline_cfg.get("panel") or "v2"
        # Read the frame off the data before choosing the panel: the builtin
        # names all live in the NC_007605 directory, and handing those windows
        # to a V01555.2 BAM misplaces every latency gene. Peek at the first
        # BAM's header only -- cheap, and it is the same file we are about to
        # count. If it cannot be read, fall through to the historical
        # behaviour and let `build_cohort_pickle`'s guard have the last word.
        bam_frame = None
        if samples:
            try:
                with pysam.AlignmentFile(str(samples[0][1]), "rb") as _h:
                    bam_frame = panel_frame_for_contigs(_h.references)
            except (OSError, ValueError):
                bam_frame = None
        # Top-level `panel_dir:` in --config names an external panel
        # directory, the same key `rebveal run` reads.
        try:
            set_panel_dir(cfg.get("panel_dir"))
        except ValueError as exc:
            logger.error("%s", exc)
            return 2
        try:
            panel = load_panel(panel_name, reference=bam_frame)
        except PanelNotInstalledError as exc:
            # One clear message, no traceback: the panel is distributed
            # separately and this install does not have it.
            logger.error("%s", exc)
            return 2
        if bam_frame is not None:
            logger.info("panel '%s' resolved in %s coordinates (from the BAM)",
                        panel_name, bam_frame)
        logger.info(
            "ENRICHED mode: panel=%s (%d amplicons)%s",
            panel.name, len(panel.amplicons),
            " [low-complexity guard OFF]" if not guard else "",
        )

    ebv_contigs = resolve_ebv_contigs(args.ebv_contig, cfg)
    logger.info("EBV contig allowlist: %s", list(ebv_contigs))

    # Same resolution the `rebveal run` path uses, on purpose: this CLI is what
    # the BAM demo and every cluster job call, and having only one of the two
    # entry points enable splice-motif strand is how it came to be dead code.
    if args.reference_fasta:
        reference_fasta: Optional[List[Path]] = [Path(p) for p in args.reference_fasta]
    else:
        reference_fasta = resolve_reference_fastas(
            {iv[3] for iv in intervals} | set(ebv_contigs), args.gtf
        ) or None
    if reference_fasta:
        logger.info("splice-motif reference: %s",
                    [p.name for p in reference_fasta])
    else:
        logger.warning(
            "no reference FASTA covers %s; splice-motif strand assignment is "
            "OFF. An effectively-unstranded library cannot separate BART (+) "
            "from BALF (-) without it.",
            sorted({iv[3] for iv in intervals} | set(ebv_contigs)),
        )

    try:
        build_cohort_pickle(
            samples=samples,
            intervals=intervals,
            out_path=args.out,
            min_M=args.min_M,
            max_splice=args.max_splice,
            panel=panel,
            guard=guard,
            ebv_contigs=ebv_contigs,
            allow_empty=args.allow_empty,
            reference_fasta=reference_fasta,
        )
    except NoEbvReadsError as exc:
        # One clear message, no traceback: this is a configuration problem,
        # not a crash, and it must not be mistaken for a biological zero.
        logger.error("%s", exc)
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
