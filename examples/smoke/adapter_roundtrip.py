#!/usr/bin/env python3
"""Adapter round trip: molecule table -> v2 pickle -> rebveal's own loader.

Feeds four hand-written molecules through ``examples/slurm/rescue_to_rebveal.py`` and checks
the properties that have each been wrong before:

* a ``+`` transcript whose read aligned to the minus strand is BART, not the lytic BALF3 it
  overlaps on the opposite strand, and a read on the other strand is BALF3, not BART
* read support per molecule survives into the pickle
* a single-read molecule is dropped by the >=2-read floor
* a molecule on V01555_TRJUNC becomes ``LMP2_TRfusion``
* threshold keys are floats, and ``rebveal._pickle_compat`` loads the result as format 2

Also the check that the adapter finds the GTF it defaults to: it resolves that path relative
to its own location, and it once pointed one directory too high.
"""
from __future__ import annotations

import argparse
import importlib.util
import pickle
import sys
import tempfile
from pathlib import Path
from typing import List, Optional

REPO_ROOT = Path(__file__).resolve().parents[2]
ADAPTER = REPO_ROOT / "examples" / "slurm" / "rescue_to_rebveal.py"

SAMPLE = "SMOKE"
BARCODE = "ACGTACGTACGTACGT"
HEADER = "sample\tbarcode\tumi\tcontig\tpos\tstrand\tn_reads\tn_uniq_reads\tn_distinct_pos"
#: (umi, contig, pos, alignment strand, n_reads). Alignment '-' is a '+' transcript under
#: `--soloStrand Reverse`.
MOLECULES = (
    ("ACGTACGTACGT", "V01555.2", 160_000, "-", 4),       # BART
    ("AGCTAGCTAGCT", "V01555.2", 160_000, "+", 4),       # BALF3, same locus, other strand
    ("ATGCATGCATGC", "V01555.2", 108_500, "-", 1),       # EBNA1, one read: under the floor
    ("CAGTCAGTCAGT", "V01555_TRJUNC", 5_881, "-", 9),    # the terminal-repeat fusion
)


def load_adapter():
    """Import the adapter script as a module."""
    spec = importlib.util.spec_from_file_location("rescue_to_rebveal", ADAPTER)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {ADAPTER}")
    module = importlib.util.module_from_spec(spec)
    sys.modules["rescue_to_rebveal"] = module   # dataclasses needs the module registered
    spec.loader.exec_module(module)
    return module


def run(work: Path) -> None:
    """Run the round trip in ``work``.

    Raises:
        AssertionError: Naming the property that failed.
    """
    adapter = load_adapter()
    assert adapter.DEFAULT_GTF.is_file(), (
        f"the adapter's default GTF does not exist: {adapter.DEFAULT_GTF}")

    mol_dir = work / "molecules"
    mol_dir.mkdir(parents=True, exist_ok=True)
    rows = ["\t".join(str(x) for x in (SAMPLE, BARCODE, umi, contig, pos, strand, n, n, 1))
            for umi, contig, pos, strand, n in MOLECULES]
    (mol_dir / f"{SAMPLE}_molecules.tsv").write_text(HEADER + "\n" + "\n".join(rows) + "\n")

    out = work / "adapted.pkl"
    pkl = adapter.load_molecules(adapter.AdapterConfig(molecule_dir=mol_dir, out_pickle=out))
    assert all(isinstance(k, float) for k in pkl[SAMPLE]), f"threshold keys {list(pkl[SAMPLE])}"
    genes = pkl[SAMPLE][0.1][BARCODE]
    assert set(genes) == {"BART", "BALF3", "LMP2_TRfusion"}, f"genes {sorted(genes)}"
    assert genes["BART"] == {"ACGTACGTACGT": 4}, f"read support must survive: {genes['BART']}"
    assert "EBNA1" not in genes, "the 1-read molecule must be dropped by the >=2 floor"

    with out.open("wb") as fh:
        pickle.dump(pkl, fh, protocol=4)
    from rebveal._pickle_compat import detect_format_version, load_pickle
    assert detect_format_version(out) == 2, "the adapted pickle must be format 2"
    assert load_pickle(out)[SAMPLE][0.1][BARCODE]["BART"] == 1, "one BART molecule after load"


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--work-dir", type=Path, default=None)
    args = ap.parse_args(argv)
    try:
        if args.work_dir is not None:
            run(args.work_dir)
        else:
            with tempfile.TemporaryDirectory() as tmp:
                run(Path(tmp))
    except (AssertionError, ImportError, OSError, KeyError) as exc:
        print(f"  adapter round trip FAILED: {exc!r}", file=sys.stderr)
        return 1
    print("  BART not BALF, read support preserved, singleton dropped, float keys, v2 round trip")
    return 0


if __name__ == "__main__":
    sys.exit(main())
