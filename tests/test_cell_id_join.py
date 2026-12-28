"""A per-cell table whose IDs are spelled differently must join, or stop.

Every Seurat or scanpy export writes Cell Ranger's GEM-well suffix on its
barcodes (``AAAC...-1``). rebveal keys cells on the bare sequence. With a
suffixed ``metadata:`` table the join matched nothing, and nothing said so: the
run exited 0, printed the right number of B cells, and called none of them.

Two requirements, tested through the real caller:

1. the spellings that are unambiguous join exactly as the canonical one does;
2. a table that still matches (nearly) none of the barcodes it should is a hard
   stop that shows IDs from both sides. A failed join must never read as a
   biological zero.
"""
from __future__ import annotations

import csv
import json
import pickle
import random
import subprocess
import sys
from pathlib import Path
from typing import Callable, Dict, List, Sequence, Tuple

import pytest

import rebveal
from rebveal._cell_keys import CellKeyReader, check_table_join
from tests._read_support_fixture import mark_fragment_counted

_CALL_PY = Path(rebveal.__file__).parent / "_call_internal.py"
N_B, N_NONB, N_EMPTY, N_POS = 60, 120, 150, 6


def _barcodes(n: int, seed: int) -> List[str]:
    rng = random.Random(seed)
    out: List[str] = []
    while len(out) < n:
        bc = "".join(rng.choice("ACGT") for _ in range(16))
        if bc not in out:
            out.append(bc)
    return out


def _umis(n: int, tag: str) -> Dict[str, int]:
    return {f"U{tag}{i:05d}": 2 for i in range(n)}


IdWriter = Callable[[str, str], Sequence[str]]


def _fixture(out: Path, meta_header: Sequence[str], meta_id: IdWriter,
             ncount_suffix: str = "", samples: Sequence[str] = ("S1",)) -> Path:
    """One or more samples with 6 loaded B cells each; IDs written as asked."""
    out.mkdir(parents=True, exist_ok=True)
    pkl, nc_rows, md_rows = {}, [], []
    for k, sample in enumerate(samples):
        bcs = _barcodes(N_B + N_NONB + N_EMPTY, seed=k)
        b, nb, em = bcs[:N_B], bcs[N_B:N_B + N_NONB], bcs[N_B + N_NONB:]
        inner: Dict[str, dict] = {}
        for i, bc in enumerate(b):
            inner[bc] = {"LMP2A": _umis(14, f"b{k}{i}")} if i < N_POS else {}
        for i, bc in enumerate(nb):
            inner[bc] = {"EBNA1": _umis(2 if i < 10 else 1, f"n{k}{i}")} if i < 40 else {}
        for i, bc in enumerate(em):
            inner[bc] = {"EBNA1": _umis(1, f"e{k}{i}")}
        pkl[sample] = {t: inner for t in (0.1, 0.2, 0.3, 0.4)}
        nc_rows += [(sample, bc + ncount_suffix, 5000) for bc in b + nb]
        nc_rows += [(sample, bc + ncount_suffix, 120) for bc in em]
        md_rows += [(*meta_id(sample, bc), "TRUE") for bc in b]
        md_rows += [(*meta_id(sample, bc), "FALSE") for bc in nb]

    with open(out / "rebveal_cell_genes.pkl", "wb") as f:
        pickle.dump(pkl, f)
    mark_fragment_counted(out / "rebveal_cell_genes.pkl")
    with open(out / "rebveal_ncount.csv", "w", newline="") as f:
        csv.writer(f).writerows([("sample", "barcode", "nCount_RNA"), *nc_rows])
    with open(out / "rebveal_metadata.csv", "w", newline="") as f:
        csv.writer(f).writerows([(*meta_header, "is_b_cell"), *md_rows])
    names = "".join(f'  - name: "{s}"\n' for s in samples)
    (out / "config.yaml").write_text(
        f'samples:\n{names}output_dir: "{out}"\n'
        "eber_policy: include\n"
        "pipeline: {fdr_t3: 0.01, fdr_t4: 0.01, paired: false}\n"
        "latency_genes: [EBNA1, LMP1, LMP2A]\nlytic_genes: [BZLF1]\n")
    return out / "config.yaml"


def _call(cfg: Path) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(_CALL_PY), "--config", str(cfg)],
                          capture_output=True, text=True)


def _result(cfg: Path) -> Tuple[List[str], dict]:
    r = _call(cfg)
    assert r.returncode == 0, (r.stdout[-2000:], r.stderr[-3000:])
    with open(cfg.parent / "positive_cells.csv", newline="") as f:
        called = sorted(row["barcode"] for row in csv.DictReader(f))
    return called, json.loads((cfg.parent / "summary.json").read_text())


CELL = ("cell",)
FORMS = {
    "prefixed_bare": (CELL, lambda s, bc: (f"{s}_{bc}",)),
    "prefixed_suffixed": (CELL, lambda s, bc: (f"{s}_{bc}-1",)),
    "unprefixed_suffixed": (CELL, lambda s, bc: (f"{bc}-1",)),
    "unprefixed_bare": (CELL, lambda s, bc: (bc,)),
    "quoted": (CELL, lambda s, bc: (f'"{s}_{bc}-1"',)),
    "two_columns_suffixed": (("sample", "barcode"), lambda s, bc: (s, f"{bc}-1")),
}


@pytest.fixture(scope="module")
def baseline(tmp_path_factory: pytest.TempPathFactory) -> Tuple[List[str], dict]:
    header, writer = FORMS["prefixed_bare"]
    return _result(_fixture(tmp_path_factory.mktemp("base"), header, writer))


def test_the_baseline_fixture_calls_cells(baseline: Tuple[List[str], dict]) -> None:
    called, summary = baseline
    assert len(called) == N_POS
    assert summary["n_b_cells"] == N_B


@pytest.mark.parametrize("form", [f for f in FORMS if f != "prefixed_bare"])
def test_every_unambiguous_spelling_gives_the_same_calls(
        tmp_path: Path, form: str, baseline: Tuple[List[str], dict]) -> None:
    header, writer = FORMS[form]
    called, summary = _result(_fixture(tmp_path, header, writer))
    assert called == baseline[0]
    assert summary["n_b_cells"] == N_B
    assert summary["n_nonb_cells"] == N_NONB


def test_a_suffixed_ncount_table_joins_too(
        tmp_path: Path, baseline: Tuple[List[str], dict]) -> None:
    header, writer = FORMS["prefixed_bare"]
    called, summary = _result(_fixture(tmp_path, header, writer, ncount_suffix="-1"))
    assert called == baseline[0]
    assert summary["n_empty_droplets"] == baseline[1]["n_empty_droplets"]


def _assert_stops_with_examples(r: subprocess.CompletedProcess, out: Path) -> str:
    assert r.returncode != 0
    assert not (out / "positive_cells.csv").exists()
    text = r.stdout + r.stderr
    assert "Traceback" not in text
    assert "match" in text
    return text


def test_a_foreign_sample_prefix_stops_with_ids_from_both_sides(tmp_path: Path) -> None:
    cfg = _fixture(tmp_path, CELL, lambda s, bc: (f"pbmc_run7_{bc}-1",))
    text = _assert_stops_with_examples(_call(cfg), tmp_path)
    b = _barcodes(3, seed=0)
    for bc in b:
        assert f"pbmc_run7_{bc}-1" in text
    assert text.count("S1_") >= 3
    assert "metadata" in text


def test_unprefixed_ids_with_several_samples_stop(tmp_path: Path) -> None:
    """A bare barcode cannot be placed when the run has more than one sample."""
    cfg = _fixture(tmp_path, CELL, lambda s, bc: (f"{bc}-1",), samples=("S1", "S2"))
    text = _assert_stops_with_examples(_call(cfg), tmp_path)
    assert "S1" in text and "S2" in text


def test_a_sample_the_table_does_not_cover_stops(tmp_path: Path) -> None:
    """Labels for S1 only: S2 would otherwise be reported as 0 EBV+ cells."""
    cfg = _fixture(tmp_path, CELL,
                   lambda s, bc: (f"S1_{bc}" if s == "S1" else f"elsewhere_{bc}",),
                   samples=("S1", "S2"))
    text = _assert_stops_with_examples(_call(cfg), tmp_path)
    assert "S2" in text


def test_two_gem_wells_under_one_sample_are_ambiguous(tmp_path: Path) -> None:
    """`-1` and `-2` on the same barcode are two cells; stripping would merge them."""
    seen: Dict[str, int] = {}

    def writer(sample: str, bc: str) -> Sequence[str]:
        seen[bc] = len(seen)
        return (f"{sample}_{bc}-{1 + seen[bc] % 2}",)

    cfg = _fixture(tmp_path, CELL, writer)
    md = tmp_path / "rebveal_metadata.csv"
    first = md.read_text().splitlines()[1]
    bc = first.split(",")[0].split("_")[1].split("-")[0]
    with open(md, "a") as f:
        f.write(f"S1_{bc}-2,FALSE\n")
    r = _call(cfg)
    assert r.returncode != 0
    assert "ambiguous" in (r.stdout + r.stderr)


class TestReader:
    def test_longest_sample_name_wins(self) -> None:
        reader = CellKeyReader(["C_1", "C_1_PRE"], "metadata")
        assert reader.from_cell("C_1_PRE_ACGTACGTACGTACGT-1") == \
            ("C_1_PRE", "ACGTACGTACGTACGT")

    def test_doubled_prefix(self) -> None:
        reader = CellKeyReader(["183"], "metadata")
        assert reader.from_cell("183_183_ACGTACGTACGTACGT-1") == \
            ("183", "ACGTACGTACGTACGT")

    def test_only_a_trailing_gem_suffix_is_removed(self) -> None:
        reader = CellKeyReader(["S-1"], "metadata")
        assert reader.from_cell("S-1_ACGTACGTACGTACGT-12") == \
            ("S-1", "ACGTACGTACGTACGT")

    def test_bare_barcode_is_placed_only_when_there_is_one_sample(self) -> None:
        one = CellKeyReader(["S1"], "metadata")
        assert one.from_cell("ACGTACGTACGTACGT-1") == ("S1", "ACGTACGTACGTACGT")
        two = CellKeyReader(["S1", "S2"], "metadata")
        assert two.from_cell("ACGTACGTACGTACGT-1")[0] not in ("S1", "S2")
        assert two.n_unplaced == 1

    def test_partial_overlap_passes_and_near_zero_does_not(self) -> None:
        reader = CellKeyReader(["S1"], "metadata")
        keys = {reader.from_cell(f"S1_{bc}") for bc in _barcodes(100, 1)}
        mostly = {("S1", bc) for bc in _barcodes(100, 1)[:60]}
        check_table_join(reader, keys, mostly, "depth table")
        barely = {("S1", bc) for bc in _barcodes(100, 1)[:3] + _barcodes(90, 2)}
        with pytest.raises(ValueError, match="3 of 100"):
            check_table_join(reader, keys, barely, "depth table")


class TestRunPreflight:
    """`rebveal run` checks the `metadata:` IDs before any alignment starts."""

    @staticmethod
    def _sample(tmp_path: Path, name: str, seed: int) -> Tuple[dict, List[str]]:
        import gzip
        filt = tmp_path / name / "filtered_feature_bc_matrix"
        filt.mkdir(parents=True)
        bcs = _barcodes(40, seed)
        with gzip.open(filt / "barcodes.tsv.gz", "wt") as f:
            f.writelines(f"{bc}-1\n" for bc in bcs)
        return {"name": name, "cellranger_dir": str(filt.parent)}, bcs

    @staticmethod
    def _meta(tmp_path: Path, ids: Sequence[str]) -> str:
        path = tmp_path / "meta.csv"
        path.write_text("cell,is_b_cell\n" + "".join(f"{i},TRUE\n" for i in ids))
        return str(path)

    def test_a_suffixed_export_is_accepted(self, tmp_path: Path) -> None:
        from rebveal._run import _metadata_id_problems
        sample, bcs = self._sample(tmp_path, "S1", 0)
        meta = self._meta(tmp_path, [f"S1_{bc}-1" for bc in bcs])
        assert _metadata_id_problems(meta, [sample]) == []

    def test_a_table_that_cannot_join_is_a_preflight_problem(self, tmp_path: Path) -> None:
        from rebveal._run import _metadata_id_problems
        sample, bcs = self._sample(tmp_path, "S1", 0)
        meta = self._meta(tmp_path, [f"lane3_{bc}-1" for bc in bcs])
        problems = _metadata_id_problems(meta, [sample])
        assert len(problems) == 1
        assert f"lane3_{bcs[0]}-1" in problems[0]
        assert f"S1_{sorted(bcs)[0]}" in problems[0]

    def test_ids_from_another_library_are_a_problem(self, tmp_path: Path) -> None:
        from rebveal._run import _metadata_id_problems
        sample, _ = self._sample(tmp_path, "S1", 0)
        meta = self._meta(tmp_path, [f"S1_{bc}-1" for bc in _barcodes(40, 9)])
        assert "0 of 40" in _metadata_id_problems(meta, [sample])[0]

    def test_no_cellranger_dir_still_checks_the_sample_names(self, tmp_path: Path) -> None:
        from rebveal._run import _metadata_id_problems
        meta = self._meta(tmp_path, [f"lane3_{bc}-1" for bc in _barcodes(5, 0)])
        problems = _metadata_id_problems(meta, [{"name": "S1"}, {"name": "S2"}])
        assert problems and "S1" in problems[0]


# --------------------------------------------------------------------------- #
# A table that joins only partly, or only by accident
# --------------------------------------------------------------------------- #

def _edit_config(cfg: Path, extra: str = "", pipeline_extra: str = "") -> Path:
    text = cfg.read_text() + extra
    if pipeline_extra:
        text = text.replace("paired: false}", f"paired: false, {pipeline_extra}}}")
    cfg.write_text(text)
    return cfg


def _append_foreign_rows(out: Path, n: int, label: str = "TRUE",
                         prefix: str = "S1_") -> None:
    with open(out / "rebveal_metadata.csv", "a", newline="") as f:
        csv.writer(f).writerows((f"{prefix}{bc}", label) for bc in _barcodes(n, seed=77))


def _answer_header(out: Path) -> str:
    lines = (out / "ebv_positive_cells.csv").read_text().splitlines()
    return "\n".join(line for line in lines if line.startswith("#"))


class TestOneSampleOfACohort:
    """`rebveal run --sample` narrows the task, not the config."""

    def test_bare_barcodes_stop_when_the_config_has_more_samples(
            self, tmp_path: Path) -> None:
        header, writer = FORMS["unprefixed_suffixed"]
        cfg = _edit_config(_fixture(tmp_path, header, writer),
                           "cohort_samples: [S1, S2]\n")
        _append_foreign_rows(tmp_path, 600, prefix="")
        text = _assert_stops_with_examples(_call(cfg), tmp_path)
        assert "no sample prefix" in text
        assert "--sample" in text

    def test_a_prefixed_cohort_table_is_read_for_the_one_sample(
            self, tmp_path: Path, baseline: Tuple[List[str], dict]) -> None:
        header, writer = FORMS["prefixed_suffixed"]
        cfg = _edit_config(_fixture(tmp_path, header, writer),
                           "cohort_samples: [S1, S2, S1_B]\n")
        with open(tmp_path / "rebveal_metadata.csv", "a", newline="") as f:
            csv.writer(f).writerows(
                (f"{s}_{bc}-1", "TRUE") for s in ("S2", "S1_B")
                for bc in _barcodes(300, seed=5))
        called, summary = _result(cfg)
        assert called == baseline[0]
        assert summary["n_b_cells"] == N_B

    def test_the_longest_cohort_name_wins_over_the_task_sample(self) -> None:
        reader = CellKeyReader(["C_1"], "metadata", cohort=["C_1", "C_1_PRE"])
        assert reader.from_cell("C_1_PRE_ACGTACGTACGTACGT-1")[0] == "C_1_PRE"

    def test_bare_barcodes_are_not_placed_under_a_cohort(self) -> None:
        reader = CellKeyReader(["S1"], "metadata", cohort=["S1", "S2"])
        assert reader.from_cell("ACGTACGTACGTACGT-1")[0] != "S1"
        assert reader.n_bare == 1


class TestRowsOutsideTheReference:
    """Rows the reference does not know still count as cells; bound them."""

    def test_mostly_foreign_rows_stop(self, tmp_path: Path) -> None:
        header, writer = FORMS["prefixed_bare"]
        cfg = _fixture(tmp_path, header, writer)
        _append_foreign_rows(tmp_path, 400)
        text = _assert_stops_with_examples(_call(cfg), tmp_path)
        assert f"{N_B + N_NONB} of {N_B + N_NONB + 400}" in text
        assert "pipeline.metadata_allow_unmatched: true" in text
        assert "paired_cellranger_dir" in text

    def test_the_opt_out_runs_and_leaves_a_caveat(self, tmp_path: Path) -> None:
        header, writer = FORMS["prefixed_bare"]
        cfg = _edit_config(_fixture(tmp_path, header, writer),
                           pipeline_extra="metadata_allow_unmatched: true")
        _append_foreign_rows(tmp_path, 400, label="FALSE")
        r = _call(cfg)
        assert r.returncode == 0, r.stderr[-2000:]
        assert "not a key rebveal reads" not in r.stderr
        caveat = [line for line in _answer_header(tmp_path).splitlines()
                  if line.startswith("# CAVEAT:") and "S1" in line
                  and f"{N_B + N_NONB} of {N_B + N_NONB + 400}" in line]
        assert caveat, _answer_header(tmp_path)

    def test_a_partial_match_warns_and_leaves_a_caveat(self, tmp_path: Path) -> None:
        header, writer = FORMS["prefixed_bare"]
        cfg = _fixture(tmp_path, header, writer)
        _append_foreign_rows(tmp_path, 40, label="FALSE")
        r = _call(cfg)
        assert r.returncode == 0, r.stderr[-2000:]
        assert "WARNING" in r.stdout and "180 of 220" in r.stdout
        assert "# CAVEAT: S1: 180 of 220" in _answer_header(tmp_path)

    def test_a_full_match_leaves_no_caveat(self, tmp_path: Path) -> None:
        header, writer = FORMS["prefixed_bare"]
        _result(_fixture(tmp_path, header, writer))
        assert "cells in the metadata table" not in _answer_header(tmp_path)

    def test_a_paired_gex_reference_is_the_authority(self, tmp_path: Path) -> None:
        """Labels from the paired GEX object cover more cells than the
        enriched library called itself; that is not a failed join."""
        import gzip
        header, writer = FORMS["prefixed_bare"]
        cfg = _fixture(tmp_path, header, writer)
        _append_foreign_rows(tmp_path, 400, label="FALSE")
        paired = tmp_path / "paired" / "filtered_feature_bc_matrix"
        paired.mkdir(parents=True)
        everything = _barcodes(N_B + N_NONB, seed=0) + _barcodes(400, seed=77)
        with gzip.open(paired / "barcodes.tsv.gz", "wt") as f:
            f.writelines(f"{bc}-1\n" for bc in everything)
        _edit_config(cfg, f'metadata_reference_dirs: {{S1: "{paired}"}}\n')
        r = _call(cfg)
        assert r.returncode == 0, r.stderr[-2000:]
        assert "cells in the metadata table" not in _answer_header(tmp_path)

    def test_a_small_table_in_a_large_reference_passes(self) -> None:
        reader = CellKeyReader(["S1"], "metadata")
        keys = {reader.from_cell(f"S1_{bc}") for bc in _barcodes(20, 1)}
        reference = {("S1", bc) for bc in _barcodes(20, 1) + _barcodes(3000, 2)}
        assert check_table_join(reader, keys, reference, "reference") == []

    def test_zero_matches_stop_even_with_the_opt_out(self) -> None:
        reader = CellKeyReader(["S1"], "metadata")
        keys = {reader.from_cell(f"S1_{bc}") for bc in _barcodes(20, 1)}
        reference = {("S1", bc) for bc in _barcodes(50, 2)}
        with pytest.raises(ValueError, match="0 of 20"):
            check_table_join(reader, keys, reference, "reference",
                             allow_unmatched=True)


class TestSpreadsheetExports:
    """What Excel, R and pandas actually write."""

    def test_a_byte_order_mark_is_not_part_of_the_header(
            self, tmp_path: Path, baseline: Tuple[List[str], dict]) -> None:
        header, writer = FORMS["prefixed_suffixed"]
        cfg = _fixture(tmp_path, header, writer)
        for name in ("rebveal_metadata.csv", "rebveal_ncount.csv"):
            path = tmp_path / name
            path.write_bytes(b"\xef\xbb\xbf" + path.read_bytes())
        called, summary = _result(cfg)
        assert called == baseline[0]
        assert summary["n_b_cells"] == N_B

    @pytest.mark.parametrize("first_header", ['""', "", "X", "Unnamed: 0"])
    def test_row_names_in_an_unnamed_first_column_are_the_cell_id(
            self, tmp_path: Path, first_header: str,
            baseline: Tuple[List[str], dict]) -> None:
        cfg = _fixture(tmp_path, ("cell",), lambda s, bc: (f"{s}_{bc}-1",))
        md = tmp_path / "rebveal_metadata.csv"
        lines = md.read_text().splitlines()
        md.write_text("\n".join([f"{first_header},is_b_cell", *lines[1:]]) + "\n")
        r = _call(cfg)
        assert r.returncode == 0, r.stderr[-2000:]
        assert "unnamed first column" in r.stdout
        with open(tmp_path / "positive_cells.csv", newline="") as f:
            assert sorted(row["barcode"] for row in csv.DictReader(f)) == baseline[0]

    def test_no_id_column_is_named_as_the_problem(self, tmp_path: Path) -> None:
        cfg = _fixture(tmp_path, ("cell_name",), lambda s, bc: (f"{s}_{bc}-1",))
        r = _call(cfg)
        text = r.stdout + r.stderr
        assert r.returncode != 0
        assert "Traceback" not in text
        assert "no cell ID column" in text and "cell_name" in text

    def test_zero_b_cells_is_an_error_with_a_next_step(self, tmp_path: Path) -> None:
        cfg = _fixture(tmp_path, ("cell",), lambda s, bc: (f"{s}_{bc}",))
        md = tmp_path / "rebveal_metadata.csv"
        md.write_text(md.read_text().replace(",TRUE", ",FALSE"))
        r = _call(cfg)
        text = r.stdout + r.stderr
        assert r.returncode != 0
        assert "Traceback" not in text and "IndexError" not in text
        assert "0 B cells" in text and "is_b_cell" in text

    def test_one_cell_labelled_b_and_non_b_stops(self, tmp_path: Path) -> None:
        cfg = _fixture(tmp_path, ("cell",), lambda s, bc: (f"{s}_{bc}",))
        b0 = _barcodes(1, seed=0)[0]
        with open(tmp_path / "rebveal_metadata.csv", "a") as f:
            f.write(f"S1_{b0},FALSE\n")
        r = _call(cfg)
        text = r.stdout + r.stderr
        assert r.returncode != 0 and "Traceback" not in text
        assert "more than one row" in text and f"S1_{b0}" in text


def test_a_counted_sample_in_neither_table_stops(tmp_path: Path) -> None:
    """S2 has molecules in the pickle and no row anywhere else."""
    cfg = _fixture(tmp_path, ("cell",), lambda s, bc: (f"{s}_{bc}",),
                   samples=("S1", "S2"))
    for name, sep in (("rebveal_metadata.csv", "S2_"), ("rebveal_ncount.csv", "S2,")):
        path = tmp_path / name
        path.write_text("".join(line for line in path.read_text().splitlines(True)
                                if not line.startswith(sep)))
    r = _call(cfg)
    text = r.stdout + r.stderr
    assert r.returncode != 0 and "Traceback" not in text
    assert "'S2'" in text and "depth table" in text and "metadata" in text


def test_the_missing_sample_message_is_plain(tmp_path: Path) -> None:
    cfg = _fixture(tmp_path, CELL,
                   lambda s, bc: (f"S1_{bc}" if s == "S1" else f"elsewhere_{bc}",),
                   samples=("S1", "S2"))
    text = _assert_stops_with_examples(_call(cfg), tmp_path)
    assert "no rows for sample 'S2' (rows name: S1)" in text
    assert "name no sample" not in text


def test_build_pickle_strips_any_gem_well_suffix() -> None:
    """The count build and the per-cell tables must strip the same suffixes."""
    import inspect
    from rebveal import _build_pickle
    from rebveal._capture_mode import strip_bc_suffix
    source = inspect.getsource(_build_pickle.count_bam)
    assert "strip_bc_suffix(cb)" in source
    assert 'endswith("-1")' not in source
    assert strip_bc_suffix("ACGTACGTACGTACGT-2") == "ACGTACGTACGTACGT"


class TestRunCommand:
    """The same rules through `rebveal run`, as a SLURM array task runs it."""

    @staticmethod
    def _study(tmp_path: Path, meta_ids: Callable[[str, str], str],
               n_samples: int = 2, paired_cells: int = 0,
               pipeline: str = "") -> Tuple[Path, List[List[str]]]:
        import gzip
        for name in ("index", "fastq"):
            (tmp_path / name).mkdir()
        for part in ("SA", "Genome"):
            (tmp_path / "index" / part).write_text("x")
        (tmp_path / "index" / "chrName.txt").write_text("chr1\nV01555.2\n")
        (tmp_path / "wl.txt").write_text("ACGT\n")
        samples, rows, per_sample = [], [], []
        for k in range(n_samples):
            name = f"S{k + 1}"
            bcs = _barcodes(40, seed=k)
            per_sample.append(bcs)
            filt = tmp_path / name / "filtered_feature_bc_matrix"
            filt.mkdir(parents=True)
            with gzip.open(filt / "barcodes.tsv.gz", "wt") as f:
                f.writelines(f"{bc}-1\n" for bc in bcs)
            entry = (f"  - name: {name}\n    cellranger_dir: {filt.parent}\n"
                     f"    r1: {tmp_path}/fastq/{name}_R1.fastq.gz\n"
                     f"    r2: {tmp_path}/fastq/{name}_R2.fastq.gz\n")
            labelled = bcs
            if paired_cells:
                labelled = bcs + _barcodes(paired_cells, seed=100 + k)
                pfilt = tmp_path / f"{name}_gex" / "filtered_feature_bc_matrix"
                pfilt.mkdir(parents=True)
                with gzip.open(pfilt / "barcodes.tsv.gz", "wt") as f:
                    f.writelines(f"{bc}-1\n" for bc in labelled)
                entry += f"    paired_cellranger_dir: {pfilt.parent}\n"
            samples.append(entry)
            for fq in ("R1", "R2"):
                with gzip.open(tmp_path / "fastq" / f"{name}_{fq}.fastq.gz", "wt") as f:
                    f.write("@r\nACGT\n+\nIIII\n")
            rows += [f"{meta_ids(name, bc)},TRUE" for bc in labelled]
        meta = tmp_path / "meta.csv"
        meta.write_text("cell,is_b_cell\n" + "\n".join(rows) + "\n")
        cfg = tmp_path / "study.yaml"
        cfg.write_text(
            f"output_dir: {tmp_path}/out\nstar_index: {tmp_path}/index\n"
            f"whitelist: {tmp_path}/wl.txt\nlibrary_prep: none\n"
            f"metadata: {meta}\n{pipeline}samples:\n" + "".join(samples))
        return cfg, per_sample

    @staticmethod
    def _run(monkeypatch: pytest.MonkeyPatch, cfg: Path, *args: str):
        from click.testing import CliRunner
        from rebveal import _run, cli
        started: List[dict] = []
        monkeypatch.setattr(_run, "check_tool", lambda *a, **k: None)
        monkeypatch.setattr(_run, "run_pipeline",
                            lambda c, force=False: started.append(c))
        result = CliRunner().invoke(cli.main, ["run", "--config", str(cfg), *args])
        return result, started

    def test_bare_ids_are_refused_under_sample_too(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f"{bc}-1")
        for args in ((), ("--sample", "S1"), ("--sample-index", "0")):
            result, started = self._run(monkeypatch, cfg, *args)
            assert result.exit_code != 0, args
            assert not started, args
            assert "no sample prefix" in result.output, (args, result.output)

    def test_a_prefixed_cohort_table_runs_one_sample(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f"{s}_{bc}-1")
        result, started = self._run(monkeypatch, cfg, "--sample", "S2")
        assert result.exit_code == 0, result.output
        assert started[0]["cohort_samples"] == ["S1", "S2"]
        assert [s["name"] for s in started[0]["samples"]] == ["S2"]

    def test_bare_ids_are_fine_when_the_config_has_one_sample(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f"{bc}-1", n_samples=1)
        result, started = self._run(monkeypatch, cfg, "--sample", "S1")
        assert result.exit_code == 0, result.output
        assert started

    def test_a_typed_cohort_samples_key_is_not_believed(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f"{bc}-1")
        cfg.write_text(cfg.read_text() + "cohort_samples: [S1]\n")
        result, started = self._run(monkeypatch, cfg, "--sample", "S1")
        assert result.exit_code != 0 and not started

    def test_labels_from_the_paired_gex_pass_preflight(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f"{s}_{bc}-1",
                             paired_cells=600)
        result, started = self._run(monkeypatch, cfg)
        assert result.exit_code == 0, result.output
        assert started

    def test_without_the_pair_the_same_table_stops_and_says_how(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f"{s}_{bc}-1",
                             paired_cells=600)
        cfg.write_text("".join(
            line for line in cfg.read_text().splitlines(True)
            if "paired_cellranger_dir" not in line))
        result, started = self._run(monkeypatch, cfg)
        assert result.exit_code != 0 and not started
        assert "40 of 640" in result.output
        assert "paired_cellranger_dir" in result.output
        assert "pipeline.metadata_allow_unmatched: true" in result.output

    def test_the_opt_out_passes_preflight(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f"{s}_{bc}-1",
                             paired_cells=600,
                             pipeline="pipeline: {metadata_allow_unmatched: true}\n")
        cfg.write_text("".join(
            line for line in cfg.read_text().splitlines(True)
            if "paired_cellranger_dir" not in line))
        result, started = self._run(monkeypatch, cfg)
        assert result.exit_code == 0, result.output

    def test_an_excel_utf8_export_passes_preflight(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f"{s}_{bc}-1")
        meta = tmp_path / "meta.csv"
        meta.write_bytes(b"\xef\xbb\xbf" + meta.read_bytes())
        result, started = self._run(monkeypatch, cfg)
        assert result.exit_code == 0, result.output

    def test_r_row_names_pass_preflight(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        cfg, _ = self._study(tmp_path, lambda s, bc: f'"{s}_{bc}-1"')
        meta = tmp_path / "meta.csv"
        meta.write_text(meta.read_text().replace("cell,is_b_cell", '"","is_b_cell"'))
        result, started = self._run(monkeypatch, cfg)
        assert result.exit_code == 0, result.output

    def test_the_caller_config_carries_cohort_and_pair(
            self, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
        import yaml
        from rebveal import _run
        cfg_path, _ = self._study(tmp_path, lambda s, bc: f"{s}_{bc}-1",
                                  paired_cells=600)
        cfg = _run.select_one_sample(_run.load_run_config(str(cfg_path)), name="S1")
        for stage in ("_extract", "_align", "_splice_scan", "_build", "_annotate",
                      "_call", "_normalize_metadata"):
            monkeypatch.setattr(_run, stage, lambda *a, **k: None)
        monkeypatch.setattr(_run, "_assert_eber_policy_matches_data",
                            lambda *a, **k: "verified")
        monkeypatch.setattr(_run, "write_run_diagnostics", lambda *a, **k: "")
        _run.run_pipeline(cfg)
        written = yaml.safe_load(
            (Path(cfg["output_dir"]) / "call_config.yaml").read_text())
        assert written["cohort_samples"] == ["S1", "S2"]
        assert list(written["metadata_reference_dirs"]) == ["S1"]
        assert written["metadata_reference_dirs"]["S1"].endswith(
            "S1_gex/filtered_feature_bc_matrix")
