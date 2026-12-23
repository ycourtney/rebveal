"""The hyb (TWIST) path matched a CellRanger barcode whitelist against STARsolo
`CB` tags without normalising the GEM-well suffix, so the membership test could
never succeed.

Found 2026-08-04 on a hybrid-capture library that was the strongest positive
control in hand: 0 calls where dozens were expected, after a completely healthy 1.37B-read
alignment (97.6% mapped, 84% valid barcodes). Nothing errored.

Two failures, not one:
  * `cell_umi` empty      -> no cell could ever be called
  * `empty_umi` got EVERY real cell -> the ambient null was built from the very
    signal it exists to be null for, which also suppresses any call that might
    otherwise have survived.
"""
import gzip

from rebveal._capture_mode import read_cell_barcodes, strip_bc_suffix


def test_strip_bc_suffix_normalises_gem_well():
    assert strip_bc_suffix("AAACCAAAGATCGGAG-1") == "AAACCAAAGATCGGAG"
    assert strip_bc_suffix("AAACCAAAGATCGGAG-2") == "AAACCAAAGATCGGAG"
    assert strip_bc_suffix("AAACCAAAGATCGGAG") == "AAACCAAAGATCGGAG"
    assert strip_bc_suffix(" AAACCAAAGATCGGAG-1\n") == "AAACCAAAGATCGGAG"


def test_read_cell_barcodes_returns_bam_comparable_barcodes(tmp_path):
    """CellRanger writes 'AAAC...-1'; STARsolo's CB tag is the bare sequence.
    read_cell_barcodes must return the form the BAM actually carries."""
    d = tmp_path / "filtered_feature_bc_matrix"
    d.mkdir()
    with gzip.open(d / "barcodes.tsv.gz", "wt") as f:
        f.write("AAACCAAAGATCGGAG-1\nAAACCAAAGATGACGG-1\nAAACCAGCAAAACGAT-1\n")

    bcs = read_cell_barcodes(str(d))

    assert bcs == {"AAACCAAAGATCGGAG", "AAACCAAAGATGACGG", "AAACCAGCAAAACGAT"}
    assert not any("-" in b for b in bcs), "a suffixed whitelist never matches CB tags"

    # the exact test both hyb tiers perform, against a STARsolo-style CB
    assert "AAACCAAAGATCGGAG" in bcs, "STARsolo CB tag must match the whitelist"


def test_uncompressed_barcodes_also_normalised(tmp_path):
    d = tmp_path / "filtered_feature_bc_matrix"
    d.mkdir()
    (d / "barcodes.tsv").write_text("AAACCAAAGATCGGAG-1\n")
    assert read_cell_barcodes(str(d)) == {"AAACCAAAGATCGGAG"}
