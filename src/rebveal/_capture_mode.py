#!/usr/bin/env python3
"""
Hyb-capture (TWIST) mode wiring for ``rebveal run``.

This module is the ``capture_mode: hyb`` counterpart to the standard 10x path.
It bundles three concerns, all config-driven so the standard path stays
byte-identical when ``capture_mode`` is absent or ``standard``:

  1. Reference selection. Hyb capture aligns to NC_007605 (the RefSeq EBV
     genome the splice catalog + counting GTF are built on) instead of
     V01555.2. ``HYB_FASTA`` / ``HYB_GTF`` / ``HYB_CATALOG`` name those files.

  2. Alignment preset. TWIST libraries carry real EBV splices that must
     survive STAR, so hyb relaxes the splice-junction params relative to the
     standard ``cli.align`` values. ``HYB_STAR_OVERRIDES`` encodes exactly the
     params the align stage overrides for hyb (we do not run STAR here).

  3. Two-tier calling. The call stage runs BOTH the splice-certainty tier
     (``_capture_splice.call_splice_certain`` -> ``splice_certain`` cells) and
     the counting-over-null sensitivity tier (``_capture_counts`` ->
     ``count_only`` cells), then merges them into one ``positive_cells.csv``
     with a ``confidence`` column and a ``matched_junctions`` column.
"""
from __future__ import annotations

import csv
import gzip
import re
import logging
import os

import numpy as np
from pathlib import Path
from typing import Iterable, Tuple, Dict, List, Optional

logger = logging.getLogger(__name__)

#: Sentinel: resolve the mask from the BAM's own contigs. Distinct from None,
#: which means 'no mask at all' and must keep meaning that.
from rebveal._build_pickle import RESOLVE

_PKG_DIR = Path(__file__).resolve().parent
_REF_DIR = _PKG_DIR / "reference"

# --- Hyb-capture reference (NC_007605), used instead of V01555.2 in hyb mode ---
HYB_FASTA: Path = _REF_DIR / "NC_007605.fna"
HYB_GTF: Path = _REF_DIR / "ebv_nc007605.gtf"
HYB_CATALOG: Path = _REF_DIR / "ebv_nc007605_splice_catalog.yaml"
# Cross-transcript latency junctions the catalog builder cannot emit (leader ->
# EBNA2/EBNA3, EBNA1). Merged with HYB_CATALOG so the splice tier can confirm a
# real Latency III cell instead of returning a blind 0.
HYB_CATALOG_SUPPLEMENT: Path = _REF_DIR / "ebv_nc007605_splice_catalog_supplement.yaml"
# Low-complexity mask (EBNA2 polyproline island etc.) for the counting tier, so
# host low-complexity reads that pile on EBV's one low-complexity locus are not
# counted as EBV UMIs. See tools/twist/make_lowcomplexity_bed.py.
HYB_LOWCOMPLEXITY_BED: Path = _REF_DIR / "ebv_nc007605_lowcomplexity.bed"

# --- STARsolo param OVERRIDES for hyb capture ---
# These REPLACE the corresponding standard-mode values in ``cli.align``; every
# other STAR param is inherited unchanged. The point is relaxed splice-junction
# detection so documented EBV splices (including the ~166 kb origin-wrapping
# LMP2A intron 1) survive alignment and reach the splice-certainty tier.
HYB_STAR_OVERRIDES: Dict[str, str] = {
    "--alignIntronMin": "20",
    # Must comfortably exceed the largest documented intron so STAR does not
    # reclassify a real splice as a deletion / chimera.
    "--alignIntronMax": "170000",
    "--alignSJoverhangMin": "8",
    "--alignSJDBoverhangMin": "3",
    # Slightly stricter than standard's 0.1 floor: hyb reads are longer and we
    # want the splice anchor to be real exon sequence, not a stub.
    "--outFilterScoreMinOverLread": "0.3",
    "--outFilterMatchNminOverLread": "0.3",
}

# Confidence labels for the combined output.
CONF_SPLICE = "splice_certain"
CONF_COUNT = "count_only"

# positive_cells.csv column order for hyb mode.
POSITIVE_FIELDS = ["cell", "confidence", "matched_junctions", "umi",
                   "expected_null", "pval", "fdr"]


#: CellRanger GEM-well suffix, e.g. the "-1" in "AAACCAAAGATCGGAG-1".
_BC_SUFFIX_RE = re.compile(r"-\d+$")


def strip_bc_suffix(bc: str) -> str:
    """Normalise a cell barcode to the bare sequence STARsolo writes in ``CB``.

    CellRanger writes barcodes with a GEM-well suffix (``AAACCAAAGATCGGAG-1``);
    STARsolo's ``CB`` tag carries the bare 16bp sequence. Comparing the two
    forms directly never matches, so every membership test between a
    CellRanger whitelist and BAM tags must normalise first. The standard path
    has always done this (``_annotate_cells.py``: ``barcodes[j].replace("-1","")``).
    """
    return _BC_SUFFIX_RE.sub("", bc.strip())


def read_cell_barcodes(filtered_dir: str) -> set:
    """Read the cell-barcode whitelist from a CellRanger filtered matrix dir.

    Empty droplets are, by construction, every barcode NOT in this set; the
    counting tier uses that split to build its ambient null.

    Barcodes are returned NORMALISED (GEM-well suffix stripped) so they can be
    compared directly against a BAM's ``CB`` tags.

    ⚠ Returning them raw was a silent, total failure of the hyb path. Both
    tiers test ``bc in cell_barcodes`` against STARsolo ``CB`` tags, so with a
    suffixed whitelist:
      * ``cell_umi`` was ALWAYS empty  -> zero cells could ever be called, and
      * ``empty_umi`` absorbed every real cell -> the ambient null was built
        from the signal it exists to be null for.
    Found on a hybrid-capture library that serves as rebveal's strongest
    positive control: 0 calls where dozens were expected, after a healthy 1.37B-read
    alignment. No error was raised; the pipeline simply reported nothing.

    Args:
        filtered_dir: path to ``filtered_feature_bc_matrix`` (with a
            ``barcodes.tsv[.gz]``).

    Returns:
        Set of normalised cell barcodes.
    """
    for base in ("barcodes.tsv.gz", "barcodes.tsv"):
        p = os.path.join(filtered_dir, base)
        if os.path.exists(p):
            opener = gzip.open if p.endswith(".gz") else open
            with opener(p, "rt") as f:
                return {strip_bc_suffix(line) for line in f if line.strip()}
    raise FileNotFoundError(f"no barcodes.tsv[.gz] in {filtered_dir}")


def read_cell_ncount(filtered_dir: str) -> Dict[str, int]:
    """Per-cell total host UMI from the SAME CellRanger filtered matrix.

    This is the depth covariate `call_counts_over_null` needs to stop calling a
    cell merely for being deep. It was never missing: `_run` already reads
    `cell_barcodes` out of this exact directory, and the matrix beside them
    carries each cell's total count. Nothing read it, so every production hyb
    run called against a flat null.

    Barcodes are normalised exactly as :func:`read_cell_barcodes` normalises
    them. They must be, or the depth simply never joins the BAM's ``CB`` tags
    and the null silently goes flat again -- the same shape of failure that
    returning a raw whitelist caused on that library.

    Args:
        filtered_dir: path to ``filtered_feature_bc_matrix``.

    Returns:
        ``{normalised_barcode: total_umi}``, one entry per cell.

    Raises:
        FileNotFoundError: no matrix or no barcodes file in `filtered_dir`.
    """
    from scipy.io import mmread

    bc_path = None
    for base in ("barcodes.tsv.gz", "barcodes.tsv"):
        cand = os.path.join(filtered_dir, base)
        if os.path.exists(cand):
            bc_path = cand
            break
    if bc_path is None:
        raise FileNotFoundError(f"no barcodes.tsv[.gz] in {filtered_dir}")

    mtx_path = None
    for base in ("matrix.mtx.gz", "matrix.mtx"):
        cand = os.path.join(filtered_dir, base)
        if os.path.exists(cand):
            mtx_path = cand
            break
    if mtx_path is None:
        raise FileNotFoundError(f"no matrix.mtx[.gz] in {filtered_dir}")

    opener = gzip.open if bc_path.endswith(".gz") else open
    with opener(bc_path, "rt") as f:
        barcodes = [strip_bc_suffix(line) for line in f if line.strip()]

    if mtx_path.endswith(".gz"):
        with gzip.open(mtx_path, "rb") as fh:
            mat = mmread(fh).tocsc()
    else:
        mat = mmread(mtx_path).tocsc()

    totals = np.asarray(mat.sum(axis=0)).ravel()
    if len(totals) != len(barcodes):
        raise ValueError(
            f"matrix has {len(totals)} cells but {len(barcodes)} barcodes in "
            f"{filtered_dir}; refusing to guess the pairing")
    return {bc: int(v) for bc, v in zip(barcodes, totals)}


def _fmt_junctions(matches: List[dict]) -> str:
    """Render a splice tier match list as ``name(reads);name(reads)``."""
    return ";".join(f"{m['name']}({m.get('reads', 0)})" for m in matches)


def combine_tiers(
    splice_cells: Dict[str, List[dict]],
    count_cells: Dict[str, dict],
) -> List[dict]:
    """Merge the two tiers into ``positive_cells.csv`` rows.

    A cell present in ``splice_cells`` is labeled ``splice_certain`` and carries
    its ``matched_junctions``; a cell present ONLY in ``count_cells`` is labeled
    ``count_only``. Splice-certain wins when a cell is in both (the catalog
    match is the stronger evidence), but the cell's count-tier stats are still
    attached when available.

    Args:
        splice_cells: output of ``call_splice_certain`` (cell -> match dicts).
        count_cells: output of ``call_counts_over_null`` (cell -> stat dict).

    Returns:
        List of row dicts keyed by ``POSITIVE_FIELDS``, sorted with
        splice-certain cells first, then by cell id.
    """
    rows: List[dict] = []
    for cell in sorted(set(splice_cells) | set(count_cells)):
        stats = count_cells.get(cell, {})
        if cell in splice_cells:
            conf = CONF_SPLICE
            junctions = _fmt_junctions(splice_cells[cell])
        else:
            conf = CONF_COUNT
            junctions = ""
        rows.append({
            "cell": cell,
            "confidence": conf,
            "matched_junctions": junctions,
            "umi": stats.get("umi", ""),
            "expected_null": stats.get("expected_null", ""),
            "pval": stats.get("pval", ""),
            "fdr": stats.get("fdr", ""),
        })
    # splice_certain first, then count_only, each alphabetized by cell.
    rows.sort(key=lambda r: (0 if r["confidence"] == CONF_SPLICE else 1, r["cell"]))
    return rows


def write_positive_cells(rows: List[dict], path: str) -> None:
    """Write combined hyb-mode rows to ``positive_cells.csv``."""
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=POSITIVE_FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def _prefix(sample: str, barcode: str) -> str:
    """Namespace a barcode by its sample, matching ``_call_internal``'s
    ``<sample>_<barcode>`` cell-id convention so hyb output is comparable."""
    return f"{sample}_{barcode}"


def capture_call_sample(
    sample: str,
    bam_path: str,
    cell_barcodes: set,
    fdr: float = 0.01,
    catalog_path: Optional[str] = None,
    feature_gtf: Optional[str] = None,
    mask_bed: Optional[str] = RESOLVE,
    supplement_path: Optional[str] = None,
    ncount: Optional[Dict[str, int]] = None,
):
    """Run both hyb tiers on one sample's NC_007605-aligned BAM.

    Restricts both tiers to the cell whitelist (empty droplets are the ambient
    null for the counting tier). Barcodes are returned sample-prefixed so
    multiple samples merge cleanly.

    Args:
        mask_bed: low-complexity BED. Defaults to ``HYB_LOWCOMPLEXITY_BED`` (mask
            ON): the counting tier drops reads whose aligned span lies mostly
            inside a masked window (the EBNA2 polyproline artifact defense).
            Pass ``None`` explicitly to disable (tests/legacy only).
        supplement_path: optional extra splice-catalog YAML merged with the base
            catalog for the splice tier (leader->EBNA2/EBNA3, EBNA1 junctions).
        ncount: optional per-(bare)-barcode host depth (nCount_RNA). When given,
            the counting-tier null scales with depth so a deep ambient cell is
            not called merely for being deep.

    Returns:
        ``(splice_cells, count_cells)`` with sample-prefixed cell ids, ready to
        feed straight into :func:`combine_tiers`.
    """
    from rebveal._capture_splice import call_splice_certain
    from rebveal._capture_counts import (
        _parse_bed_intervals, call_counts_over_null, count_unique_ebv_umis)

    cat = str(catalog_path) if catalog_path is not None else str(HYB_CATALOG)
    gtf = str(feature_gtf) if feature_gtf is not None else str(HYB_GTF)

    # Tier 1: splice-certain (restricted to real cells).
    splice_raw = call_splice_certain(bam_path, catalog_path=cat,
                                     supplement_path=supplement_path)
    # Normalise both sides: `cell_barcodes` may have been passed in raw by a
    # caller that did not go through `read_cell_barcodes`.
    cell_bcs = {strip_bc_suffix(b) for b in cell_barcodes}
    splice_cells = {
        _prefix(sample, bc): matches
        for bc, matches in splice_raw.items()
        if strip_bc_suffix(bc) in cell_bcs
    }

    # Tier 2: counting over the empty-droplet null.
    # Resolve the mask from THIS BAM's contigs rather than defaulting to the
    # hyb one. A hardcoded default is how a rescue BAM once got the NC_007605
    # mask, which matched none of its contigs and left 4.79% of V01555.2 and
    # 20.8% of EBV_DEL counted unmasked. `None` still means "no mask at all".
    if mask_bed is RESOLVE:
        try:
            import pysam as _pysam
            from rebveal._reference_set import resolve_reference_set
            with _pysam.AlignmentFile(str(bam_path), "rb") as _h:
                _refs = set(_h.references)
            _bed = resolve_reference_set(_refs).lowcomplexity_bed
            mask_bed = str(_bed) if _bed else None
        except (OSError, ValueError) as exc:
            logger.warning("could not resolve a mask for %s (%s); running unmasked",
                           bam_path, exc)
            mask_bed = None
    mask_intervals = _parse_bed_intervals(mask_bed) if mask_bed else None
    all_umi, _per_gene = count_unique_ebv_umis(bam_path, gtf,
                                               mask_intervals=mask_intervals)
    cell_umi = {bc: n for bc, n in all_umi.items() if strip_bc_suffix(bc) in cell_bcs}
    empty_umi = [n for bc, n in all_umi.items() if strip_bc_suffix(bc) not in cell_bcs]
    cell_ncount = None
    if ncount is not None:
        cell_ncount = {bc: ncount[bc] for bc in cell_umi if bc in ncount}
    count_raw = call_counts_over_null(cell_umi, empty_umi,
                                      ncount=cell_ncount, fdr=fdr)
    count_cells = {_prefix(sample, bc): stats for bc, stats in count_raw.items()}

    return splice_cells, count_cells

#: Contigs that a hyb-capture (TWIST) STAR index MUST contain. The hyb caller
#: reads NC_007605 coordinates from `HYB_GTF` and `HYB_CATALOG`, so an index
#: built on V01555.2 yields no features and the run reports a clean zero.
HYB_CONTIGS: Tuple[str, ...] = ("NC_007605.1", "NC_007605")


def assert_hyb_reference(contigs: Iterable[str]) -> None:
    """Refuse to run the hyb path against a non-NC_007605 index.

    The STANDARD path already raises `NoEbvReadsError` when nothing survives the
    EBV contig filter, telling the user it "is almost always a reference
    mismatch, not a biological zero". The hyb path had no such guard, so a
    V01555.2 index produced `n_positive: 0` on an EBV-dense TWIST library --
    a wrong number rather than an error, on the most sensitive assay rebveal
    supports.

    Args:
        contigs: Reference names from the index or BAM header.

    Raises:
        ValueError: If no NC_007605 contig is present.
    """
    names = list(contigs)
    if any(c in HYB_CONTIGS or str(c).startswith("NC_007605") for c in names):
        return None
    ebv_like = [c for c in names if "V01555" in str(c) or "EBV" in str(c).upper()]
    found = (f"the EBV contig(s) {', '.join(map(str, ebv_like))}" if ebv_like
             else "no EBV contig")
    raise ValueError(
        "`library_prep: twist` needs a STAR index whose EBV contig is "
        f"NC_007605, but `star_index` has {found}. The capture caller reads "
        "NC_007605 coordinates, so on this index it would find nothing and "
        "report 0 EBV+ cells. Build an NC_007605 index with `rebveal "
        "build-index` and point `star_index` at it."
    )


# --------------------------------------------------------------------------- #
# Run summary
#
# `write_run_diagnostics` computes a detection floor only when it has BOTH a
# numerator and a B-cell denominator, and `_collect_sample_diagnostics` reads
# them out of summary.json as `per_sample_calls` / `per_sample_b_cells`. The
# hyb path published neither, so every capture run returned
# `detection_floor: null` -- measured on 19 TWIST libraries 2026-10-14, all 19.
# That is the most consequential silence available here: hyb is the most
# sensitive assay rebveal supports, its result is most often zero, and the
# zero-call warning above tells the reader to go check a floor that could not
# exist.
#
# Both keys are emitted together on purpose. `_collect_sample_diagnostics`
# returns as soon as EITHER is present, so publishing only the numerator would
# leave the denominator unread and skip the W5 paired-library borrowing for any
# standard sample sharing the config.
# --------------------------------------------------------------------------- #

def build_hyb_summary(
    rows: Iterable[dict],
    sample_names: Iterable[str],
    b_cells: Optional[Dict[str, Optional[int]]] = None,
) -> Dict:
    """Build the hyb run's ``summary.json`` payload.

    Args:
        rows: Called-cell rows from `combine_tiers`, each with ``cell``
            (``{sample}_{barcode}``) and ``confidence``.
        sample_names: Every configured sample. A sample with no calls is
            reported as an explicit 0, because an omitted sample reads as one
            with nothing to report and a hyb zero is precisely the thing the
            detection floor exists to adjudicate.
        b_cells: ``{sample: count or None}``. A sample whose count is None is
            LEFT OUT rather than written as 0: zero B cells makes any
            per-B-cell rate undefined, which is a different claim from "not
            counted", and `write_run_diagnostics` reports them differently.

    Returns:
        The summary dict, carrying the original hyb fields plus
        ``per_sample_calls`` and (when any count is known) ``per_sample_b_cells``.
    """
    rows = list(rows)
    names = list(sample_names)
    n_splice = sum(1 for r in rows if r.get("confidence") == "splice_certain")

    # Longest name first: `cell` is `{sample}_{barcode}` and sample IDs contain
    # underscores (sampleC2_hyb), so shortest-first would credit that
    # sample's cells to sampleC2. Same rule as
    # `_run._collect_sample_diagnostics`.
    ordered = sorted(names, key=len, reverse=True)
    per_calls: Dict[str, int] = {n: 0 for n in names}
    for r in rows:
        cell = str(r.get("cell") or "")
        for n in ordered:
            if cell.startswith(n + "_"):
                per_calls[n] += 1
                break

    summary: Dict = {
        "capture_mode": "hyb",
        "reference": "NC_007605",
        "n_positive": len(rows),
        "n_splice_certain": n_splice,
        "n_count_only": len(rows) - n_splice,
        "per_sample_calls": per_calls,
    }
    known = {n: int(v) for n, v in (b_cells or {}).items() if v is not None}
    if known:
        summary["per_sample_b_cells"] = known
    return summary


def count_b_cells(sample_name: str, filtered_dir: str,
                  workdir: str) -> Optional[int]:
    """B cells in a CellRanger filtered matrix, via the marker classifier.

    A hyb library cannot supply this from its own matrix: the matrix is
    host-stripped (one capture library: median 89 UMI/cell against its paired GEX's
    5,147), so the classifier assigns Unknown to nearly everything. Point this
    at the PAIRED library's matrix, which is what `paired_cellranger_dir`
    names.

    Args:
        sample_name: Sample the counts are attributed to.
        filtered_dir: A ``filtered_feature_bc_matrix`` directory.
        workdir: Directory for the annotation CSVs this writes.

    Returns:
        The B-lineage cell count, or None when the matrix cannot be read.
        None rather than 0, because an unreadable matrix is not a library
        without B cells and the detection floor treats the two differently.
    """
    from rebveal._annotate_cells import B_LINEAGE, annotate_sample

    nc = os.path.join(workdir, f"{sample_name}_ncount.csv")
    md = os.path.join(workdir, f"{sample_name}_metadata.csv")
    try:
        annotate_sample(sample_name, filtered_dir, nc, md)
    except (OSError, ValueError, KeyError) as exc:
        logger.warning(
            "%s: cannot count B cells from %s (%s). No detection floor will be "
            "computed for this sample; the absence is NOT a zero.",
            sample_name, filtered_dir, exc)
        return None

    n = 0
    try:
        with open(md, newline="") as fh:
            reader = csv.DictReader(fh)
            fields = reader.fieldnames or []
            for row in reader:
                if "is_b_cell" in fields:
                    if (row.get("is_b_cell") or "").strip().upper() == "TRUE":
                        n += 1
                elif (row.get("cell_type") or "").strip() in B_LINEAGE:
                    n += 1
    except (OSError, csv.Error) as exc:
        logger.warning("%s: cannot read %s (%s)", sample_name, md, exc)
        return None
    return n


def hyb_b_cell_counts(cfg: Dict, workdir: str) -> Dict[str, Optional[int]]:
    """B-cell count per configured sample, for the hyb run's summary.

    Prefers ``paired_cellranger_dir``. A hyb library's own matrix is
    host-stripped, so counting B cells in it would return near-zero for a
    reason that has nothing to do with the donor; the pair is the only honest
    source. Falls back to ``cellranger_dir`` when no pair is named, which is
    correct for the shim layout where both keys point at the same real GEX
    matrix.

    Args:
        cfg: Run config.
        workdir: Directory for the annotation CSVs this writes.

    Returns:
        ``{sample: count or None}``; None where the matrix could not be read.
    """
    out: Dict[str, Optional[int]] = {}
    for s in cfg.get("samples", []):
        name = s.get("name")
        if not name:
            continue
        base = s.get("paired_cellranger_dir") or s.get("cellranger_dir") or ""
        out[name] = count_b_cells(
            name, os.path.join(str(base), "filtered_feature_bc_matrix"), workdir)
    return out
