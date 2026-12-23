"""Pull the actual BAM reads behind each EBNA2 call and characterise them.

A polyC chimera has a low-entropy (polyC-dominated) segment and typically soft
clipping where the host portion was trimmed. A genuine EBNA2 transcript read is
high-entropy and cleanly aligned. This distinguishes them directly rather than
by inference.

polyC zone (V01555.2): 48689-48810, per _call_internal.py:329.

Usage:
    python read_provenance.py --frozen frozen_sets.json --out read_provenance.tsv \
        --bam-template '/data/run/{sample}/star/Aligned.sortedByCoord.out.bam'

`--bam-template` (or $REBVEAL_BAM_TEMPLATE) says where each sample's
coordinate-sorted, CB-tagged BAM lives; `{sample}` is replaced by the sample
name from the frozen set. There is no default: the layout is site-specific.
"""
import argparse
import collections
import json
import logging
import math
import os
from typing import Any, Dict, Iterator, List, Tuple

import pysam

logger = logging.getLogger(__name__)

POLYC_START, POLYC_END = 48689, 48810
#: Environment fallback for --bam-template.
BAM_TEMPLATE_ENV = "REBVEAL_BAM_TEMPLATE"

TSV_HEADER = (
    "set\tsample\tbarcode\tread_name\tref_start\tref_end\t"
    "in_polyc_zone\tseq_entropy\tsoft_clip_bp\tmapq\tcigar\n"
)


def shannon_entropy(seq: str) -> float:
    """Compute the Shannon entropy (base 2) of a nucleotide sequence.

    Args:
        seq: The read sequence, e.g. "ACGTACGT".

    Returns:
        Entropy in bits, in [0.0, 2.0] for a 4-letter alphabet. 0.0 for an
        empty or single-character-repeat sequence.
    """
    if not seq:
        return 0.0
    counts = collections.Counter(seq)
    n = len(seq)
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def soft_clipped_bp(read: "pysam.AlignedSegment") -> int:
    """Sum the soft-clipped bases (CIGAR op 4) in an aligned read.

    Args:
        read: A pysam AlignedSegment.

    Returns:
        Total soft-clipped base pairs, 0 if the read has no CIGAR.
    """
    if not read.cigartuples:
        return 0
    return sum(length for op, length in read.cigartuples if op == 4)


def load_targets(frozen_path: str) -> List[Tuple[str, str, str]]:
    """Load the single-gene EBNA2 call targets from the frozen sets file.

    Args:
        frozen_path: Path to frozen_sets.json produced by Task 1, with
            "real_positives" and "nonb_fps" keys.

    Returns:
        A list of (label, sample, barcode) tuples, where label is "real" or
        "fp", restricted to calls with exactly one gene, EBNA2.

    Raises:
        FileNotFoundError: If `frozen_path` does not exist.
        json.JSONDecodeError: If `frozen_path` is not valid JSON.
        KeyError: If the JSON is missing "real_positives" or "nonb_fps".
    """
    try:
        with open(frozen_path) as fh:
            sets: Dict[str, Any] = json.load(fh)
    except FileNotFoundError:
        logger.error("Frozen sets file not found: %s", frozen_path)
        raise
    except json.JSONDecodeError:
        logger.error("Frozen sets file is not valid JSON: %s", frozen_path)
        raise

    targets: List[Tuple[str, str, str]] = []
    for label, key in (("real", "real_positives"), ("fp", "nonb_fps")):
        try:
            cells = sets[key]
        except KeyError:
            logger.error("Frozen sets file missing expected key: %s", key)
            raise
        for c in cells:
            if c["n_genes"] == 1 and c["genes"] == ["EBNA2"]:
                targets.append((label, c["sample"], c["barcode"]))
    return targets


def group_by_sample(
    targets: List[Tuple[str, str, str]]
) -> Dict[str, List[Tuple[str, str]]]:
    """Group (label, sample, barcode) targets by sample for one-pass BAM scans.

    Args:
        targets: List of (label, sample, barcode) tuples.

    Returns:
        Mapping of sample -> list of (label, barcode) tuples for that sample.
    """
    by_sample: Dict[str, List[Tuple[str, str]]] = collections.defaultdict(list)
    for label, sample, bc in targets:
        by_sample[sample].append((label, bc))
    return by_sample


def reads_matching_barcodes(
    bam: "pysam.AlignmentFile", wanted: Dict[str, str]
) -> Iterator[Tuple[str, "pysam.AlignedSegment"]]:
    """Scan a whole BAM once, yielding reads whose barcode is in `wanted`.

    The EBV-only BAMs have a single contig, so `fetch(until_eof=True)` is a
    full linear scan; this yields (label, read) pairs for barcodes of
    interest so the caller can do the scan exactly once per sample.

    Args:
        bam: An open pysam AlignmentFile.
        wanted: Mapping of normalised (suffix-stripped) barcode -> label.

    Yields:
        (label, read) for every mapped read whose CB tag (suffix stripped)
        is a key of `wanted`.
    """
    for read in bam.fetch(until_eof=True):
        if read.is_unmapped:
            continue
        try:
            cb = read.get_tag("CB").split("-")[0]
        except KeyError:
            continue
        if cb not in wanted:
            continue
        yield wanted[cb], read


def format_row(label: str, sample: str, cb: str, read: "pysam.AlignedSegment") -> str:
    """Format one BAM read as a tab-separated read_provenance.tsv row.

    Args:
        label: "real" or "fp".
        sample: Sample name, e.g. "sampleC1".
        cb: Normalised (suffix-stripped) cell barcode.
        read: The aligned pysam read to characterise.

    Returns:
        A single TSV line, including the trailing newline.
    """
    start = read.reference_start
    end = read.reference_end if read.reference_end is not None else start
    in_zone = int(not (end < POLYC_START or start > POLYC_END))
    fields = [
        label,
        sample,
        cb,
        read.query_name,
        start,
        end,
        in_zone,
        f"{shannon_entropy(read.query_sequence or ''):.3f}",
        soft_clipped_bp(read),
        read.mapping_quality,
        read.cigarstring or "",
    ]
    return "\t".join(str(f) for f in fields) + "\n"


def extract_sample_reads(sample: str, wanted: Dict[str, str], bam_template: str) -> List[str]:
    """Extract and format all wanted-barcode reads from one sample's BAM.

    Args:
        sample: Sample name, substituted for `{sample}` in `bam_template`.
        wanted: Mapping of normalised barcode -> label ("real"/"fp") for
            barcodes of interest in this sample.
        bam_template: Path template containing `{sample}`.

    Returns:
        List of formatted TSV lines (may be empty if the BAM has no
        matching reads).

    Raises:
        OSError: If the BAM file cannot be opened (missing, unreadable, or
            corrupt index/header). Callers should catch this to allow
            partial coverage across samples.
    """
    bam_path = bam_template.format(sample=sample)
    rows: List[str] = []
    try:
        with pysam.AlignmentFile(bam_path, "rb") as bam:
            for label, read in reads_matching_barcodes(bam, wanted):
                rows.append(format_row(label, sample, read.get_tag("CB").split("-")[0], read))
    except (OSError, ValueError) as exc:
        logger.error("Could not read BAM for sample %s (%s): %s", sample, bam_path, exc)
        raise
    return rows


def main() -> None:
    """Parse CLI args, scan each sample's BAM once, and write read_provenance.tsv.

    Samples whose BAM is missing or unreadable are logged and skipped so
    that partial coverage across the remaining samples is still written.
    """
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    ap = argparse.ArgumentParser()
    ap.add_argument("--frozen", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument(
        "--bam-template",
        default=os.environ.get(BAM_TEMPLATE_ENV),
        help="Path to each sample's sorted, CB-tagged BAM, with {sample} where "
             "the sample name goes, e.g. "
             "'/data/run/{sample}/star/Aligned.sortedByCoord.out.bam'. "
             f"Falls back to ${BAM_TEMPLATE_ENV}. Required.",
    )
    ap.add_argument("--only-single-gene-ebna2", action="store_true", default=True)
    args = ap.parse_args()
    if not args.bam_template:
        ap.error(f"--bam-template (or ${BAM_TEMPLATE_ENV}) is required: there is "
                 "no default BAM location.")
    if "{sample}" not in args.bam_template:
        ap.error("--bam-template must contain the literal placeholder {sample}.")

    targets = load_targets(args.frozen)
    by_sample = group_by_sample(targets)

    skipped: List[str] = []
    try:
        with open(args.out, "w") as out_fh:
            out_fh.write(TSV_HEADER)
            for sample, items in sorted(by_sample.items()):
                wanted = {bc: label for label, bc in items}
                try:
                    rows = extract_sample_reads(sample, wanted, args.bam_template)
                except (OSError, ValueError):
                    logger.warning("Skipping sample %s due to BAM read error.", sample)
                    skipped.append(sample)
                    continue
                out_fh.writelines(rows)
                logger.info("Sample %s: wrote %d reads for %d barcodes.", sample, len(rows), len(wanted))
    except OSError:
        logger.error("Could not open output file for writing: %s", args.out)
        raise

    if skipped:
        logger.warning("Skipped %d sample(s) with unreadable BAMs: %s", len(skipped), skipped)
    logger.info("wrote %s", args.out)


if __name__ == "__main__":
    main()
