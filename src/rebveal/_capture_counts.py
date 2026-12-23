#!/usr/bin/env python3
"""
Counting-based sensitivity tier for hyb-capture (TWIST) EBV data.

This is the lower-confidence complement to the splice-certainty tier
(``rebveal._capture_splice``). Where the splice tier calls a cell only on a
base-for-base catalog junction match (very specific, but blind to cells that
have real EBV signal yet no *captured* splice), this tier catches cells whose
unique-mapping EBV UMI count rises significantly above the ambient floor.

Hyb-capture EBV counting is ambient-artifact-confounded: host reads mismap onto
the EBV genome and produce a non-B-enriched false-positive floor. Two defenses:

  1. Unique-mapping only (MAPQ 255). Real EBV reads map uniquely; most of the
     mismapped-chimera artifact is multimapped. Counting is therefore done on
     MAPQ255 reads only (enforced upstream when building ``cell_umi`` /
     ``empty_umi``; the optional BAM helper below applies the same filter).

  2. Empty-droplet null. The ambient floor is estimated per-sample from empty
     droplets. A real cell is called only if its unique-map EBV UMI count is
     significantly above that floor after BH FDR correction. This is the
     property that has historically failed on TWIST: a naive count threshold
     flags high-depth non-B cells that merely carry more ambient molecules.
     Testing against the empty-droplet null (optionally depth-adjusted) removes
     exactly those false positives.

Statistical machinery reused from ``rebveal._call_internal``
------------------------------------------------------------
The T3/T4 caller in ``_call_internal`` already tests per-cell counts against an
ambient model and BH-corrects. Those helpers (``bh_fdr``,
``compute_enrichment_deviance``, and the ``chi2.sf(deviance, 1)`` one-sided
p-value used by ``calibrate_threshold``) are defined as *nested* functions
inside ``_call_internal.main()`` and so cannot be imported without refactoring
that module (out of scope here). They are ported below verbatim, with the
source function named in each docstring, so this tier uses the identical
formulas rather than a reinvented statistic. ``expected_null`` / deviance /
p-value / BH-FDR are all the same math the main caller applies at T3
calibration, just with empty droplets as the null instead of non-B cells.

The main caller fits its ambient rate with a Poisson GLM on log-depth
(``fit_poisson_glm``). Here the null arrives as a bare list of empty-droplet
counts with no per-droplet depth, so the GLM reduces to its intercept-only
special case, whose MLE is exactly ``mean(empty_umi)``; that mean is used
directly as the ambient rate ``mu0``.

Public API:
  ``call_counts_over_null(cell_umi, empty_umi, ncount=None, fdr=0.01)``
      Core, testable unit. Fit ambient null from empties, test each cell,
      BH-correct, return FDR-passing cells.
  ``count_unique_ebv_umis(bam_path, feature_gtf)``
      Optional helper: count MAPQ255 EBV UMIs per cell per gene from a BAM.
"""
from __future__ import annotations

import logging
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import stats as sp_stats

logger = logging.getLogger(__name__)

# Ambient rate is floored at this rate so an all-zero / near-zero empty-droplet
# pool cannot drive ``expected_null`` to 0 (which would flag every 1-UMI cell).
# Mirrors the pseudocount role of AMBIENT_PSEUDOCOUNT in _call_internal.
AMBIENT_PSEUDOCOUNT = 1.0


# ============================================================================
# PORTED STATISTICS (verbatim from rebveal._call_internal.main() nested defs)
# ============================================================================
def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR correction.

    Verbatim port of ``_call_internal.main().bh_fdr`` (lines ~363-376).
    """
    n = len(pvals)
    if n == 0:
        return np.array([])
    order = np.argsort(pvals)
    ranks = np.empty(n, dtype=int)
    ranks[order] = np.arange(1, n + 1)
    fdr = pvals * n / ranks
    sorted_fdr = fdr[order].copy()
    for i in range(n - 2, -1, -1):
        sorted_fdr[i] = min(sorted_fdr[i], sorted_fdr[i + 1])
    fdr[order] = sorted_fdr
    return np.clip(fdr, 0, 1)


def _compute_enrichment_deviance(obs_lat, pred_lat):
    """D_enrich = 2 * [obs*log(obs/pred) - (obs - pred)].

    Verbatim port of ``_call_internal.main().compute_enrichment_deviance``
    (lines ~473-479). Tests whether an observed count exceeds ambient
    expectation; D/phi ~ chi2(1) one-sided (phi=1 here, conservative).
    """
    if obs_lat <= 0 or pred_lat <= 0:
        return 0.0
    return max(2.0 * (obs_lat * np.log(obs_lat / pred_lat) - (obs_lat - pred_lat)), 0.0)


# ============================================================================
# CORE: call cells over the empty-droplet null
# ============================================================================
def call_counts_over_null(
    cell_umi: Dict[str, int],
    empty_umi: List[int],
    ncount: Optional[Dict[str, int]] = None,
    fdr: float = 0.01,
    n_empty_droplets: Optional[int] = None,
) -> Dict[str, dict]:
    """Call cells whose unique-map EBV UMI count is above the ambient null.

    Fits the ambient null rate from empty droplets (Poisson intercept via the
    ported ``_fit_poisson_glm``), computes each cell's enrichment deviance
    against its expected null, converts to a one-sided ``chi2(1)`` p-value
    (exactly as ``_call_internal.calibrate_threshold`` does), BH-corrects across
    all tested cells, and returns the cells that pass at ``fdr``.

    Args:
        cell_umi: per-cell unique-map (MAPQ255) EBV UMI counts for real cells.
        empty_umi: unique-map EBV UMI counts from empty droplets (the ambient
            null). Bare list of counts, one per empty droplet.
        ncount: optional per-cell sequencing depth (e.g. nCount_RNA). When
            given, the ambient expectation is scaled by
            ``ncount[cell] / median(ncount over cells)`` so a deep cell is held
            to a proportionally higher null and is not called merely for being
            deep. Empty droplets carry no depth in this API, so the null slope
            is not identifiable from them; the canonical ambient assumption
            expected-count is proportional to depth (log-slope 1) is used. When
            ``ncount`` is None the null is a flat Poisson rate for every cell.
        fdr: BH FDR threshold.
        n_empty_droplets: total number of ambient droplets, INCLUDING those with
            zero EBV molecules. ``empty_umi`` only lists the EBV-bearing ones,
            so without this the ambient rate is computed over the wrong
            denominator, comes out >=1, and varies with library EBV load. Supply
            it whenever the droplet count is knowable; a warning is emitted when
            it is not.

    Returns:
        dict cell -> ``{umi, expected_null, pval, fdr}`` for every cell called
        above the null at the FDR threshold. Cells that do not pass are omitted.
    """
    if not cell_umi:
        return {}

    # --- Ambient base rate mu0 from empties ---
    # The main caller fits its ambient rate with a Poisson GLM on log-depth.
    # Empty droplets arrive here as a bare count list (no depth covariate), so
    # that GLM collapses to its intercept-only special case, whose MLE is
    # exactly mean(empty_umi). Use it directly as the ambient rate.
    # `empty_umi` comes from `count_unique_ebv_umis`, which only returns
    # barcodes PRESENT IN THE EBV BAM. So its mean is the rate over ambient
    # droplets that already carry >=1 EBV molecule -- structurally >=1, against
    # a true per-droplet rate orders of magnitude lower. That inflation scales
    # with each library's EBV load, so two libraries get called at different
    # stringencies, which breaks exactly the cross-library comparison this assay
    # exists to make. The denominator has to be the DROPLET count.
    if n_empty_droplets is not None:
        if n_empty_droplets < len(empty_umi):
            raise ValueError(
                f"n_empty_droplets ({n_empty_droplets}) is below the number of "
                f"EBV-bearing ambient droplets ({len(empty_umi)}); the "
                f"denominator must count every ambient droplet, not just the "
                f"ones carrying EBV")
        mu0 = (float(np.asarray(empty_umi, dtype=float).sum())
               / float(max(n_empty_droplets, 1)))
    elif len(empty_umi) > 0:
        mu0 = float(np.asarray(empty_umi, dtype=float).mean())
        logger.warning(
            "ambient rate computed over %d EBV-BEARING droplets, not over all "
            "ambient droplets: mu0=%.4g is an over-estimate of the per-droplet "
            "rate and scales with this library's EBV load. Calls are "
            "conservative within this library and NOT comparable across "
            "libraries. Pass n_empty_droplets= to fix.",
            len(empty_umi), mu0)
    else:
        mu0 = 0.0
    # Floor the rate so a degenerate (all-zero) empty pool cannot make every
    # non-zero cell significant.
    _n_amb = n_empty_droplets if n_empty_droplets is not None else len(empty_umi)
    mu0 = max(mu0, AMBIENT_PSEUDOCOUNT / max(_n_amb, 1))
    mu0 = max(mu0, 1e-6)

    # --- Depth reference (median cell depth) for optional depth scaling ---
    ref_depth = None
    if ncount is not None:
        depths = [float(ncount[c]) for c in cell_umi if c in ncount and ncount[c] > 0]
        if depths:
            ref_depth = float(np.median(depths))

    # --- Per-cell enrichment deviance -> one-sided chi2(1) p-value ---
    cells = list(cell_umi.keys())
    pvals = np.empty(len(cells), dtype=float)
    expected = np.empty(len(cells), dtype=float)
    for i, c in enumerate(cells):
        obs = float(cell_umi[c])
        pred = mu0
        if ref_depth is not None and c in ncount and ncount[c] > 0:
            pred = mu0 * float(ncount[c]) / ref_depth
        pred = max(pred, 1e-6)
        expected[i] = pred
        dev = _compute_enrichment_deviance(obs, pred)
        # one-sided: only enrichment (obs > pred) counts, exactly as
        # _call_internal.calibrate_threshold.
        pvals[i] = float(sp_stats.chi2.sf(dev, 1)) if obs > pred else 1.0

    # --- BH FDR across all tested cells ---
    fdrs = _bh_fdr(pvals)

    out: Dict[str, dict] = {}
    for i, c in enumerate(cells):
        if fdrs[i] < fdr:
            out[c] = {
                'umi': int(cell_umi[c]),
                'expected_null': float(expected[i]),
                'pval': float(pvals[i]),
                'fdr': float(fdrs[i]),
            }
    return out


# ============================================================================
# OPTIONAL: count MAPQ255 EBV UMIs per cell from a BAM
# ============================================================================
def count_unique_ebv_umis(
    bam_path: str,
    feature_gtf: str,
    mask_intervals: Optional[Dict[str, List[Tuple[int, int]]]] = None,
    mask_overlap_frac: float = 0.5,
) -> Tuple[Dict[str, int], Dict[str, Dict[str, int]]]:
    """Count unique-map (MAPQ255) EBV UMIs per cell per gene from a BAM.

    This is a convenience front-end that produces the ``cell_umi`` input to
    ``call_counts_over_null``. It is NOT the tested unit; the caller must still
    split the returned per-barcode counts into real cells vs empty droplets
    using its own cell whitelist (empty droplets are just the barcodes not on
    the whitelist).

    Only MAPQ == 255 (STAR's unique-mapping flag) reads are counted, and each
    (cell, gene, UMI) triple is counted once (UMI dedup). A read is assigned to
    the EBV gene(s) whose GTF interval it overlaps.

    Low-complexity mask
    -------------------
    On hyb-capture (TWIST) data, host low-complexity reads (polyA/polyC/GGC)
    land on EBV's single low-complexity island -- the EBNA2 polyproline domain
    (~NC_007605:36387-36516) -- and STAR calls them MAPQ255 "unique" because no
    competing EBV locus exists. They are a sequence-composition artifact, not
    EBV. When ``mask_intervals`` is supplied (a contig -> [(start0, end0), ...]
    map of low-complexity windows, e.g. from
    ``ebv_nc007605_lowcomplexity.bed``), a read is dropped when at least
    ``mask_overlap_frac`` of its ALIGNED reference span lies inside masked
    windows. Fraction-overlap (not "entirely inside") is used because an
    artifact read's matched block sits on the repeat but often starts a few bp
    before the masked edge; a genuine EBNA2 coding read maps over unique
    sequence with ~0 overlap and is kept. Soft-clipped bases are excluded from
    the span (pysam ``reference_start``/``reference_end``), so the test is on
    the matched footprint only. ``mask_intervals=None`` (default) leaves counts
    byte-identical to the unmasked behavior.

    Args:
        bam_path: path to an NC_007605 (or V01555.2) aligned, indexed BAM.
        feature_gtf: path to a GTF of EBV gene features on the same reference.
        mask_intervals: optional contig -> list of 0-based half-open
            low-complexity windows. Reads mostly inside a window are dropped.
        mask_overlap_frac: minimum fraction of a read's aligned span that must
            fall inside masked windows for the read to be dropped (default 0.5).

    Returns:
        (cell_umi, per_gene) where
          - ``cell_umi``: barcode -> total unique EBV UMIs (summed over genes),
          - ``per_gene``: barcode -> {gene -> unique UMI count}.
        Suitable for building both the ``cell_umi`` and ``empty_umi`` arguments
        (the latter via the caller's whitelist split).
    """
    try:
        import pysam
    except ImportError as e:  # pragma: no cover - optional dependency path
        raise ImportError(
            "count_unique_ebv_umis requires pysam; install it or build "
            "cell_umi/empty_umi upstream and call call_counts_over_null directly."
        ) from e

    from rebveal._splice_scan import get_barcode

    features = _parse_gtf_intervals(feature_gtf)  # contig -> [(start, end, gene)]

    # barcode -> gene -> set of UMIs (for dedup)
    seen: Dict[str, Dict[str, set]] = defaultdict(lambda: defaultdict(set))

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.mapping_quality != 255:
                continue
            bc = get_barcode(read)
            if bc is None:
                continue
            try:
                umi = read.get_tag("UB")
            except KeyError:
                umi = None
            if not umi:
                continue
            contig = read.reference_name
            r_start = read.reference_start  # 0-based
            r_end = read.reference_end      # 0-based exclusive
            if r_end is None:
                continue
            if mask_intervals is not None:
                spans = mask_intervals.get(contig)
                if spans and _masked_fraction(r_start, r_end, spans) >= mask_overlap_frac:
                    continue  # low-complexity artifact read (e.g. EBNA2 polyC)
            for (f_start, f_end, gene) in features.get(contig, ()):  # 0-based half-open
                if r_start < f_end and f_start < r_end:  # overlap
                    seen[bc][gene].add(umi)

    per_gene: Dict[str, Dict[str, int]] = {}
    cell_umi: Dict[str, int] = {}
    for bc, genes in seen.items():
        g_counts = {g: len(umis) for g, umis in genes.items()}
        per_gene[bc] = g_counts
        # total distinct UMIs across all EBV genes for this cell
        all_umis: set = set()
        for umis in genes.values():
            all_umis |= umis
        cell_umi[bc] = len(all_umis)

    return cell_umi, per_gene


def _masked_fraction(start: int, end: int,
                     spans: List[Tuple[int, int]]) -> float:
    """Fraction of the 0-based half-open span [start, end) covered by ``spans``.

    ``spans`` are non-overlapping 0-based half-open intervals (a merged BED),
    so covered lengths simply sum without double counting.
    """
    span_len = end - start
    if span_len <= 0:
        return 0.0
    covered = 0
    for m_start, m_end in spans:
        lo = max(start, m_start)
        hi = min(end, m_end)
        if hi > lo:
            covered += hi - lo
    return covered / span_len


def _parse_bed_intervals(bed_path: str) -> Dict[str, List[Tuple[int, int]]]:
    """Parse a BED into contig -> sorted list of 0-based half-open intervals.

    Matches pysam read coordinates directly (BED is already 0-based half-open).
    """
    intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    with open(bed_path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            contig, start, end = parts[0], parts[1], parts[2]
            try:
                intervals[contig].append((int(start), int(end)))
            except ValueError:
                continue
    for contig in intervals:
        intervals[contig].sort()
    return dict(intervals)


def _parse_gtf_intervals(gtf_path: str) -> Dict[str, list]:
    """Parse a GTF into contig -> list of (start0, end0_exclusive, gene) intervals.

    Minimal parser: reads any feature row, prefers ``gene_name`` then
    ``gene_id`` from the attribute column. Coordinates converted to 0-based
    half-open to match pysam read coordinates.
    """
    intervals: Dict[str, list] = defaultdict(list)
    with open(gtf_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            contig, _src, _feat, start, end, _score, _strand, _frame, attrs = parts[:9]
            try:
                start0 = int(start) - 1
                end0 = int(end)
            except ValueError:
                continue
            gene = _attr(attrs, "gene_name") or _attr(attrs, "gene_id") or "EBV"
            intervals[contig].append((start0, end0, gene))
    return intervals


def _attr(attrs: str, key: str) -> Optional[str]:
    """Extract a GTF attribute value (handles ``key "value";`` and ``key=value``)."""
    for field in attrs.replace(";", " ; ").split(";"):
        field = field.strip()
        if field.startswith(key):
            rest = field[len(key):].strip().lstrip("=").strip()
            return rest.strip('"').strip()
    return None
