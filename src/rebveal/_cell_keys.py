"""Turn the cell IDs of a user-supplied per-cell table into rebveal's keys.

rebveal keys every cell as ``(sample, bare_barcode)``, where the bare barcode
is the sequence STARsolo writes in the ``CB`` tag. Tables that come from
somewhere else rarely spell it that way: every Seurat or scanpy export carries
Cell Ranger's GEM-well suffix (``AAAC...-1``), and the sample prefix may or may
not be there.

A join on mismatched spellings does not raise. The table simply matches
nothing, every real cell falls out of the cell set, and the run finishes with a
plausible B-cell count and zero calls. So this module does two things:

1. :class:`CellKeyReader` accepts the spellings that are unambiguous and maps
   them all onto the same key.
2. :func:`check_table_join` stops the run when a table still matches (nearly)
   none of the barcodes it should, and shows IDs from both sides.
"""
from __future__ import annotations

import csv
import logging
import re
from dataclasses import dataclass
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

from rebveal._capture_mode import strip_bc_suffix

logger = logging.getLogger(__name__)

__all__ = ["ACCEPTED_FORMS", "ALLOW_UNMATCHED_KEY", "CSV_ENCODING",
           "CellJoinError", "CellKey", "CellKeyReader", "IdColumns",
           "check_conflicting_labels", "check_depth_join", "check_table_join",
           "clean_barcode", "find_id_columns", "read_table_keys"]

CellKey = Tuple[str, str]

#: Below this fraction of a sample's table rows found in the reference, the
#: run stops. A real annotation is a subset of the cells Cell Ranger called, so
#: the true figure is close to 1. Rows that are not in the reference are still
#: counted as cells of the sample, so a table that is mostly foreign inflates
#: the B-cell denominator. `ALLOW_UNMATCHED_KEY` turns the stop into a caveat.
STOP_JOIN_FRACTION: float = 0.50
#: Below this fraction the join passes, with a warning and a caveat in the
#: answer file.
WARN_JOIN_FRACTION: float = 0.90
#: How many example IDs each side of a failed join shows.
N_EXAMPLES: int = 3
#: Config key that lets a run continue past `STOP_JOIN_FRACTION`.
ALLOW_UNMATCHED_KEY: str = "pipeline.metadata_allow_unmatched"
#: Every user-supplied CSV is opened with this. Excel's "CSV UTF-8" starts the
#: file with a byte-order mark, which would otherwise become part of the first
#: column name; plain UTF-8 and ASCII read identically.
CSV_ENCODING: str = "utf-8-sig"

ACCEPTED_FORMS: str = (
    "Accepted cell ID forms: SAMPLE_BARCODE, SAMPLE_BARCODE-1, or (only when "
    "the config lists exactly one sample) BARCODE / BARCODE-1 on their own; "
    "or separate `sample` and `barcode` columns. The ID is read from a `cell` "
    "column, or from an unnamed first column (R and pandas row names). SAMPLE "
    "must be a sample `name` from the config.")

_BARE_BARCODE_RE = re.compile(r"^[ACGTN]{8,}$")


class CellJoinError(ValueError):
    """A per-cell table does not line up with the barcodes it should match."""


def clean_barcode(raw: str) -> str:
    """Strip quotes, whitespace and a trailing GEM-well suffix from a barcode."""
    return strip_bc_suffix(raw.strip().strip("\"'"))


class CellKeyReader:
    """Parse the cell IDs of one table, remembering how each was written.

    Args:
        samples: Sample names this invocation processes.
        table: Short name of the table, used in messages.
        cohort: Every sample name the study config lists. It differs from
            `samples` when one sample of a larger config is run on its own
            (`rebveal run --sample`). Whether a bare barcode may be assigned
            to "the" sample is decided from this list, never from `samples`:
            a cohort-wide table read by a one-sample task would otherwise
            have every row attributed to that one sample.
    """

    def __init__(self, samples: Sequence[str], table: str,
                 cohort: Optional[Sequence[str]] = None) -> None:
        self.samples: List[str] = list(samples)
        self.cohort: List[str] = list(dict.fromkeys(
            [*(cohort or ()), *self.samples]))
        self.table = table
        self.n_rows = 0
        self.n_unplaced = 0
        self.n_bare = 0
        self._longest_first = sorted(self.cohort, key=len, reverse=True)
        self._known = set(self.cohort)
        self._sole = self.samples[0] if len(self.cohort) == 1 else None
        self._raw: Dict[CellKey, str] = {}
        self._collisions: List[Tuple[str, str]] = []

    def from_cell(self, cell: str) -> CellKey:
        """Key for a single-column ID such as ``SAMPLE_BARCODE-1``.

        The longest matching sample name wins, so ``C_1_PRE_BARCODE`` is not
        read as sample ``C_1``; a doubled prefix (``S_S_BARCODE``) is accepted.
        An ID with no sample prefix is placed only when the config lists
        exactly one sample. Anything else keeps the historical ``rsplit('_')`` reading, and
        is counted as unplaced so the join check can report it.
        """
        raw = cell.strip().strip("\"'")
        for sample in self._longest_first:
            for prefix in (f"{sample}_{sample}_", f"{sample}_"):
                if raw.startswith(prefix):
                    return self._note((sample, clean_barcode(raw[len(prefix):])), raw)
        bare = clean_barcode(raw)
        if _BARE_BARCODE_RE.match(bare):
            if self._sole is not None:
                return self._note((self._sole, bare), raw)
            self.n_bare += 1
        head, sep, tail = raw.rpartition("_")
        key = (head, clean_barcode(tail)) if sep else (raw, bare)
        return self._note(key, raw)

    def from_columns(self, sample: str, barcode: str) -> CellKey:
        """Key for a row carrying the sample and the barcode separately."""
        sample = sample.strip().strip("\"'")
        raw_bc = barcode.strip().strip("\"'")
        return self._note((sample, clean_barcode(raw_bc)), f"{sample}_{raw_bc}")

    def _note(self, key: CellKey, raw: str) -> CellKey:
        self.n_rows += 1
        if key[0] not in self._known:
            self.n_unplaced += 1
        first = self._raw.setdefault(key, raw)
        if first != raw and len(self._collisions) < N_EXAMPLES:
            self._collisions.append((first, raw))
        return key

    def examples(self, sample: Optional[str] = None) -> List[str]:
        """Up to three IDs exactly as the table wrote them.

        Args:
            sample: Restrict to IDs placed in this sample; None takes any,
                preferring IDs that could not be placed in a run sample.
        """
        if sample is not None:
            picked = [raw for key, raw in self._raw.items() if key[0] == sample]
        else:
            picked = ([raw for key, raw in self._raw.items()
                       if key[0] not in self._known] or list(self._raw.values()))
        return picked[:N_EXAMPLES]

    def raise_if_ambiguous(self) -> None:
        """Stop when two differently written IDs collapsed onto one cell.

        Raises:
            CellJoinError: e.g. ``S1_AAAC-1`` and ``S1_AAAC-2`` under one
                sample. Those are two cells from two GEM wells; stripping the
                suffix would silently merge them.
        """
        if not self._collisions:
            return
        shown = "; ".join(f"{a!r} and {b!r}" for a, b in self._collisions)
        raise CellJoinError(
            f"{self.table}: ambiguous cell IDs. Different IDs name the same "
            f"(sample, barcode) once the GEM-well suffix is removed: {shown}. "
            "This is what an aggregated (multi-library) export looks like. "
            "Give each library its own sample `name` and prefix its cells with "
            "it, so every barcode is unique within a sample.")


#: First-column headers that hold row names and not a named field: R's
#: `write.csv` leaves it empty, pandas reads that back as `Unnamed: 0`, and R's
#: `read.csv` renames it `X`.
_ROWNAME_HEADERS = ("", "X")


def _is_rowname_header(name: str) -> bool:
    name = name.strip().strip("\"'")
    return name in _ROWNAME_HEADERS or name.startswith("Unnamed")


@dataclass(frozen=True)
class IdColumns:
    """Where a table keeps its cell ID.

    Attributes:
        cell: Column holding the whole ID, or None.
        sample: Column holding the sample name, when the ID is split in two.
        barcode: Column holding the barcode, when the ID is split in two.
        note: A line to show the user when the choice was not an obvious one.
    """

    cell: Optional[str] = None
    sample: Optional[str] = None
    barcode: Optional[str] = None
    note: Optional[str] = None

    def key(self, row: Mapping[str, str], reader: CellKeyReader) -> CellKey:
        """Key of one CSV row."""
        if self.cell is not None:
            return reader.from_cell(row[self.cell] or "")
        return reader.from_columns(row[self.sample] or "", row[self.barcode] or "")


def find_id_columns(fields: Optional[Sequence[str]], table: str) -> IdColumns:
    """Pick the cell ID column(s) of a per-cell table.

    In order: ``cell``; ``sample`` + ``barcode``; ``sample_id`` or
    ``orig.ident`` + ``barcode_only``; ``barcode`` alone; and last, a first
    column with no name (or ``X`` / ``Unnamed: 0``), which is how R's
    ``write.csv`` and pandas' ``to_csv`` write row names.

    Args:
        fields: The header row.
        table: Short name of the table, used in messages.

    Returns:
        The columns to read the ID from.

    Raises:
        CellJoinError: No column can be read as a cell ID. Without this the
            table matches nothing and every cell silently loses its label.
    """
    fields = list(fields or [])
    if "cell" in fields:
        return IdColumns(cell="cell")
    if "sample" in fields and "barcode" in fields:
        return IdColumns(sample="sample", barcode="barcode")
    sample_alt = next((c for c in ("sample_id", "orig.ident") if c in fields), None)
    if sample_alt and "barcode_only" in fields:
        return IdColumns(sample=sample_alt, barcode="barcode_only")
    if "barcode" in fields:
        return IdColumns(cell="barcode")
    if fields and _is_rowname_header(fields[0]):
        return IdColumns(cell=fields[0], note=(
            f"{table}: no `cell` column; reading cell IDs from the unnamed "
            "first column (row names)."))
    raise CellJoinError(
        f"{table}: no cell ID column (header: {', '.join(map(repr, fields))}). "
        "Name the column that holds the cell IDs `cell`, or give separate "
        f"`sample` and `barcode` columns.\n{ACCEPTED_FORMS}")


def read_table_keys(path: str, reader: CellKeyReader) -> Set[CellKey]:
    """Read every cell key from a per-cell CSV, using the caller's column rules.

    Args:
        path: CSV with a header row.
        reader: Reader to parse (and remember) the IDs with.

    Returns:
        The set of keys.

    Raises:
        CellJoinError: The table has no usable cell ID column.
    """
    keys: Set[CellKey] = set()
    with open(path, newline="", encoding=CSV_ENCODING) as handle:
        rows = csv.DictReader(handle)
        ids = find_id_columns(rows.fieldnames, reader.table)
        if ids.note:
            logger.info("%s", ids.note)
        for row in rows:
            keys.add(ids.key(row, reader))
    return keys


def _by_sample(keys: Iterable[CellKey]) -> Dict[str, Set[str]]:
    out: Dict[str, Set[str]] = {}
    for sample, barcode in keys:
        out.setdefault(sample, set()).add(barcode)
    return out


def _expected(sample: str, barcodes: Set[str]) -> str:
    return ", ".join(f"{sample}_{bc}" for bc in sorted(barcodes)[:N_EXAMPLES])


def _missing_sample_head(reader: CellKeyReader, sample: str,
                         table: Dict[str, Set[str]]) -> str:
    """First sentence of the error for a sample the table has no rows for."""
    named = sorted(s for s in table if s in set(reader.cohort))
    rows_name = (f"rows name: {', '.join(named)}" if named
                 else "no row names a sample of this config")
    head = f"{reader.table}: no rows for sample {sample!r} ({rows_name})."
    if reader.n_bare and len(reader.cohort) > 1:
        head += (f" {reader.n_bare} of its {reader.n_rows} cell IDs carry no "
                 f"sample prefix, and the config lists {len(reader.cohort)} "
                 "samples, so a bare barcode cannot be assigned to one of "
                 "them. That holds when a single sample is run with "
                 "`--sample` or `--sample-index` too.")
    return head


def check_table_join(reader: CellKeyReader, keys: Iterable[CellKey],
                     reference: Iterable[CellKey], reference_name: str,
                     allow_unmatched: bool = False) -> List[str]:
    """Stop if a table's cells do not match the reference barcodes.

    For every sample of this invocation that the reference knows, the table
    must place cells in that sample, and those cells must be reference
    barcodes:

    * none of them is: the IDs are spelled differently. Always a stop.
    * fewer than :data:`STOP_JOIN_FRACTION`: a stop, unless `allow_unmatched`.
      Rows outside the reference are still counted as cells of the sample, so
      this is how a cohort-wide table inflates one sample's denominator.
    * fewer than :data:`WARN_JOIN_FRACTION`: the run continues with a warning
      and a caveat line.

    An empty table is left to the caller, which has its own fallback for it.

    Args:
        reader: The reader the table was parsed with.
        keys: Every key the table produced.
        reference: Keys the table is expected to line up with.
        reference_name: What the reference is, for the message.
        allow_unmatched: The user set `pipeline.metadata_allow_unmatched`.

    Returns:
        Caveat lines, one per sample whose table rows are partly outside the
        reference. They belong in the answer file.

    Raises:
        CellJoinError: A sample matches nothing or too little. The message
            shows up to three IDs from each side.
    """
    reader.raise_if_ambiguous()
    table, ref = _by_sample(keys), _by_sample(reference)
    caveats: List[str] = []
    if not table:
        return caveats
    placed = any(sample in table for sample in reader.samples)
    if not placed and not any(ref.get(sample) for sample in reader.samples):
        raise CellJoinError(
            f"{reader.table}: none of its {reader.n_rows} cell IDs names a "
            f"sample of this run ({', '.join(reader.samples)}), so no cell "
            "would be labelled and every sample would read as 0 EBV+ cells.\n"
            f"  {reader.table} IDs, as written: {', '.join(reader.examples())}\n"
            f"{ACCEPTED_FORMS}")
    for sample in reader.samples:
        want = ref.get(sample)
        if not want:
            continue
        have = table.get(sample, set())
        matched = len(have & want)
        unmatched = len(have) - matched
        if not have:
            head = (_missing_sample_head(reader, sample, table) + " Stopping "
                    "here: the sample would be reported as 0 EBV+ cells, and "
                    "that zero would mean nothing.")
            seen = reader.examples()
        elif matched == 0:
            head = (f"{reader.table}: 0 of {len(have)} cell IDs for sample "
                    f"{sample!r} match {reference_name}. Stopping here: a "
                    "table that does not join would report this sample as 0 "
                    "EBV+ cells, and that zero would mean nothing.")
            seen = reader.examples(sample)
        elif matched < STOP_JOIN_FRACTION * len(have) and not allow_unmatched:
            head = (f"{reader.table}: {matched} of {len(have)} cell IDs for "
                    f"sample {sample!r} match {reference_name}. The other "
                    f"{unmatched} would still be counted as cells of this "
                    "sample and inflate its B-cell denominator, so the run "
                    "stops here. If the table covers several libraries, give "
                    "every ID its own sample prefix. If this is an enriched "
                    "library whose cells come from a paired GEX run, set "
                    "`paired_cellranger_dir` on the sample. To run anyway, set "
                    f"`{ALLOW_UNMATCHED_KEY}: true`.")
            seen = reader.examples(sample)
        else:
            if matched < WARN_JOIN_FRACTION * len(have):
                line = (f"{sample}: {matched} of {len(have)} cells in the "
                        f"{reader.table} are in "
                        f"{reference_name}; the other {unmatched} are still "
                        "counted as cells of this sample, so its B-cell "
                        "denominator may be too large")
                logger.warning("%s", line)
                caveats.append(line)
            continue
        raise CellJoinError(
            f"{head}\n"
            f"  {reader.table} IDs, as written: {', '.join(seen)}\n"
            f"  IDs that would match:   {_expected(sample, want)}\n"
            f"{ACCEPTED_FORMS}")
    return caveats


def check_conflicting_labels(reader: CellKeyReader, b_cells: Set[CellKey],
                             non_b_cells: Set[CellKey]) -> None:
    """Stop when one cell is labelled both B and non-B.

    Args:
        reader: The reader the table was parsed with.
        b_cells: Keys labelled as B lineage.
        non_b_cells: Keys labelled as anything else.

    Raises:
        CellJoinError: The table has duplicate rows for a cell and they
            disagree. Which label wins would otherwise depend on row order.
    """
    reader.raise_if_ambiguous()
    wanted = set(reader.samples)
    both = sorted(k for k in b_cells & non_b_cells if k[0] in wanted)
    if not both:
        return
    shown = ", ".join(f"{s}_{bc}" for s, bc in both[:N_EXAMPLES])
    raise CellJoinError(
        f"{reader.table}: {len(both)} cell(s) appear on more than one row "
        f"with different labels (B on one, non-B on another): {shown}. Keep "
        "one row per cell.")


def _shape(barcode: str) -> Tuple[int, bool]:
    return len(barcode), bool(_BARE_BARCODE_RE.match(barcode))


def check_depth_join(reader: CellKeyReader, keys: Iterable[CellKey],
                     counted: Iterable[CellKey], counted_name: str,
                     annotated: Iterable[CellKey] = ()) -> List[str]:
    """Check a depth table against the barcodes that carry viral molecules.

    Zero overlap is not proof of a broken join here (a library can have all of
    its few viral molecules in empty droplets), so same-shaped barcodes with no
    overlap only produce a warning. Barcodes of a different shape cannot be the
    same kind of ID, and that is a hard stop. So is a sample that has counts
    but no row in either per-cell table: it has no cells to call, and would be
    reported as 0 EBV+ cells.

    Args:
        reader: The reader the depth table was parsed with.
        keys: Every key the depth table produced.
        counted: Keys of the barcodes in the count data.
        counted_name: What the count data is, for the message.
        annotated: Every key the metadata table produced.

    Returns:
        Warning lines for samples with same-shaped barcodes and no overlap.

    Raises:
        CellJoinError: The two sides spell barcodes differently, or a counted
            sample is in neither table.
    """
    reader.raise_if_ambiguous()
    table, ref = _by_sample(keys), _by_sample(counted)
    labelled = _by_sample(annotated)
    warnings: List[str] = []
    for sample in reader.samples:
        have, want = table.get(sample, set()), ref.get(sample, set())
        if want and not have and not labelled.get(sample):
            raise CellJoinError(
                f"sample {sample!r} has {len(want)} barcodes in {counted_name} "
                "but no row in the depth table and none in the metadata "
                "table, so it has no cells to call. Stopping here: it would "
                "be reported as 0 EBV+ cells. Add its cells to both tables, "
                "or remove it from `samples:`.\n"
                f"  IDs that would match:   {_expected(sample, want)}")
        if not have or not want or have & want:
            continue
        if {_shape(b) for b in have} & {_shape(b) for b in want}:
            warnings.append(
                f"{reader.table}: none of the {len(want)} barcodes in "
                f"{counted_name} for sample {sample!r} has a depth. If that "
                "is unexpected, the two were not made from the same library.")
            continue
        raise CellJoinError(
            f"{reader.table}: 0 of {len(have)} barcodes for sample {sample!r} "
            f"match {counted_name}, and the two sides are not spelled the "
            "same way. Stopping here: every viral molecule would be left "
            "without a cell.\n"
            f"  {reader.table} IDs, as written: "
            f"{', '.join(reader.examples(sample))}\n"
            f"  IDs that would match:   {_expected(sample, want)}\n"
            f"{ACCEPTED_FORMS}")
    return warnings
