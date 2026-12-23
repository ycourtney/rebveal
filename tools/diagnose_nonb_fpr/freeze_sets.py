"""Pin the exact cell sets Phase 1 reasons about, with their evidence.

Everything downstream reads frozen_sets.json. Re-deriving the sets in each
diagnostic invites drift; several 2026-07-21 errors came from re-deriving with
subtly different barcode normalisation.
"""
import argparse
import csv
import json
import logging
from typing import Any, Dict, List

logger = logging.getLogger(__name__)


def norm(bc: str) -> str:
    """Normalise a barcode to a bare, suffix-free form.

    Args:
        bc: Raw barcode string, possibly carrying a "_"-delimited sample
            suffix or a "-"-delimited 10x lane suffix.

    Returns:
        The barcode with any trailing "_..." or "-..." suffix stripped, and
        leading/trailing whitespace removed.
    """
    return bc.split("_")[0].split("-")[0].strip()


def load(path: str) -> List[Dict[str, Any]]:
    """Load a positive-cells CSV into a list of per-cell evidence records.

    Args:
        path: Path to a CSV with "sample" and "barcode" columns, plus one or
            more "umi_<GENE>" columns giving per-gene UMI counts.

    Returns:
        One dict per row with keys "sample", "barcode", "n_genes", "genes",
        "canonical_spliced", "fold_over_expected", and "fdr_combined".

    Raises:
        FileNotFoundError: If `path` does not exist.
        KeyError: If a row is missing the required "sample" or "barcode"
            column.
    """
    out: List[Dict[str, Any]] = []
    try:
        with open(path) as fh:
            for r in csv.DictReader(fh):
                try:
                    genes = sorted(
                        g[4:] for g in r
                        if g.startswith("umi_") and r[g] not in ("", "0", None) and float(r[g]) > 0
                    )
                    out.append(dict(
                        sample=r["sample"], barcode=norm(r["barcode"]),
                        n_genes=len(genes), genes=genes,
                        canonical_spliced=int(float(r.get("canonical_spliced") or 0)),
                        fold_over_expected=float(r.get("fold_over_expected") or 0),
                        fdr_combined=float(r.get("fdr_combined") or 1.0),
                    ))
                except KeyError as exc:
                    logger.error("Row in %s is missing expected column: %s", path, exc)
                    raise
    except FileNotFoundError:
        logger.error("Input CSV not found: %s", path)
        raise
    return out


def main() -> None:
    """Parse CLI args, load the real/FP cell sets, and freeze them to JSON.

    Raises:
        FileNotFoundError: If `--real`, `--fps`, or the parent directory of
            `--out` does not exist.
        KeyError: If either input CSV is missing an expected column.
    """
    p = argparse.ArgumentParser()
    p.add_argument("--real", required=True)
    p.add_argument("--fps", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    data = {"real_positives": load(a.real), "nonb_fps": load(a.fps)}
    try:
        with open(a.out, "w") as fh:
            json.dump(data, fh, indent=2, sort_keys=True)
            fh.write("\n")
    except FileNotFoundError:
        logger.error("Cannot write output; path not found: %s", a.out)
        raise
    logger.info("wrote %s", a.out)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
