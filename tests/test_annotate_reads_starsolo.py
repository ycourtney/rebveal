"""`annotate-cells` must read STARsolo output, not only CellRanger's.

rebveal's OWN aligner writes `Solo.out/.../filtered_ED/` with UNCOMPRESSED
`barcodes.tsv` / `features.tsv` / `matrix.mtx`. CellRanger writes the same three
files gzipped. `_annotate_cells` hardcoded the `.gz` names, so:

    rebveal align   -> Solo.out (uncompressed)
    rebveal annotate-cells -> FileNotFoundError: features.tsv.gz

i.e. the tool could not consume its own output. `_capture_mode` and `_run`
already accept both spellings; only the annotator was missed.

This matters for the 82-library re-call: every library's cell definition lives
in a STARsolo `filtered_ED` directory (EmptyDrops), and for GEX libraries that
is not optional -- one GEX library is 12,591 cells under STARsolo's default
filter versus 32,527 under EmptyDrops, a 2.6x undercount.
"""

from __future__ import annotations

import gzip

import pytest


def _write_matrix(d, gz: bool):
    """Minimal 2-gene x 2-cell matrix in CellRanger/STARsolo layout."""
    d.mkdir(parents=True, exist_ok=True)
    feats = "ENSG1\tMS4A1\tGene Expression\nENSG2\tCD3E\tGene Expression\n"
    bcs = "AAACCCAAGAAACACT-1\nAAACCCAAGAAACCCA-1\n"
    mtx = ("%%MatrixMarket matrix coordinate integer general\n"
           "%\n2 2 2\n1 1 5\n2 2 7\n")
    opener = (lambda p, t: gzip.open(p, "wt")) if gz else (lambda p, t: open(p, "w"))
    suffix = ".gz" if gz else ""
    for name, text in (("features.tsv", feats), ("barcodes.tsv", bcs),
                       ("matrix.mtx", mtx)):
        with opener(d / f"{name}{suffix}", "wt") as fh:
            fh.write(text)
    return d


class TestBothMatrixSpellings:
    def _run(self, d, tmp_path, tag):
        from rebveal._annotate_cells import annotate_sample

        nc = tmp_path / f"{tag}_ncount.csv"
        md = tmp_path / f"{tag}_metadata.csv"
        annotate_sample("s1", str(d), str(nc), str(md))
        return md.read_text()

    def test_reads_gzipped_cellranger_matrix(self, tmp_path):
        out = self._run(_write_matrix(tmp_path / "cr", gz=True), tmp_path, "cr")
        assert out.count("\n") == 3          # header + 2 cells

    def test_reads_uncompressed_starsolo_matrix(self, tmp_path):
        """The case that failed: rebveal align's own output."""
        out = self._run(_write_matrix(tmp_path / "solo", gz=False), tmp_path, "solo")
        assert out.count("\n") == 3, (
            "annotate-cells cannot read an uncompressed STARsolo matrix, so it "
            "cannot consume rebveal align's own output")

    def test_both_spellings_give_identical_results(self, tmp_path):
        a = self._run(_write_matrix(tmp_path / "a", gz=False), tmp_path, "a")
        b = self._run(_write_matrix(tmp_path / "b", gz=True), tmp_path, "b")
        assert a == b

    def test_missing_matrix_names_what_it_looked_for(self, tmp_path):
        from rebveal._annotate_cells import annotate_sample

        empty = tmp_path / "nothing"
        empty.mkdir()
        with pytest.raises(FileNotFoundError, match="features.tsv"):
            annotate_sample("s1", str(empty), str(tmp_path / "n.csv"),
                            str(tmp_path / "m.csv"))
