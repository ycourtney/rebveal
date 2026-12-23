"""Cell-type labels: standard vocabularies must not silently miss.

`_call_internal.py:911` (owned elsewhere, read-only here) accepts exactly
three literals -- `'B_cell'`, `'Plasma_cell'`, `'Plasma'` -- and when NO
column matches at all it sets `all_are_bcells = True`, putting every T cell,
monocyte and platelet in the B-cell denominator.

Standard Azimuth PBMC labels ("B naive", "B intermediate", "B memory",
"Plasmablast") match none of the three. So a colleague handing over a
perfectly normal annotation gets either every cell called a B cell, or -- one
column rename away -- zero B cells.

And `_annotate_cells.py`'s marker panel had no MZB1/XBP1/SDC1/JCHAIN, so
plasma cells were classified non-B. For a study whose finding is EBV
enrichment in the ASC compartment, that puts the signal cells in the null.
"""
from __future__ import annotations

import csv
import gzip

import pytest

from rebveal._annotate_cells import B_LINEAGE, B_MARKERS, PLASMA_MARKERS, annotate_sample
from rebveal._run import _normalize_metadata, _validate_user_metadata, classify_celltype_label

# The Azimuth PBMC level-1 and level-2 B-lineage vocabulary.
AZIMUTH_B_LABELS = [
    "B", "B naive", "B intermediate", "B memory", "Plasmablast",
    "B_cell", "Plasma_cell", "Plasma", "b cell", "B-cell", "Memory B",
    "Naive B cell", "Atypical B", "Germinal center B", "plasma cell",
]
AZIMUTH_NON_B_LABELS = [
    "CD4 T", "CD8 TEM", "Treg", "MAIT", "gdT", "NK", "NK_CD56bright",
    "CD14 Mono", "CD16 Mono", "cDC2", "pDC", "Platelet", "Eryth", "HSPC",
    "ILC", "dnT", "Doublet", "T_cell", "Monocyte",
]


@pytest.mark.parametrize("label", AZIMUTH_B_LABELS)
def test_azimuth_b_lineage_labels_classify_as_b(label):
    assert classify_celltype_label(label) == "B", (
        f"{label!r} is B lineage but was classified "
        f"{classify_celltype_label(label)!r}"
    )


@pytest.mark.parametrize("label", AZIMUTH_NON_B_LABELS)
def test_azimuth_non_b_labels_do_not_classify_as_b(label):
    assert classify_celltype_label(label) != "B"


@pytest.mark.parametrize("label", AZIMUTH_NON_B_LABELS)
def test_every_standard_label_is_recognised(label):
    """'unknown' is the hard-failure trigger; a standard label must never hit
    it, or the whole vocabulary check becomes a false alarm."""
    assert classify_celltype_label(label) != "unknown"


def test_matching_is_case_insensitive():
    for variant in ("b naive", "B NAIVE", "B Naive", "  B naive  ", '"B naive"'):
        assert classify_celltype_label(variant) == "B"


def test_plasmacytoid_dendritic_cell_is_not_b_lineage():
    """'plasmacytoid dendritic cell' contains 'plasma' -- the one substring
    trap in the whole vocabulary."""
    for label in ("pDC", "Plasmacytoid dendritic cell", "plasmacytoid DC"):
        assert classify_celltype_label(label) == "other"


def test_t_lineage_is_identified():
    for label in ("CD4 T", "CD8 Naive", "T_cell", "Treg", "MAIT"):
        assert classify_celltype_label(label) == "T"


def test_unrecognised_vocabulary_is_unknown():
    for label in ("cluster_0", "7", "seurat_clusters_12", "foo"):
        assert classify_celltype_label(label) == "unknown"


# --------------------------------------------------------------------------- #
# Hard failure on an unrecognised vocabulary
# --------------------------------------------------------------------------- #


def _write_meta(path, rows, header="cell,celltype"):
    path.write_text(header + "\n" + "".join(rows))
    return str(path)


def test_metadata_with_cluster_ids_fails_hard(tmp_path):
    path = _write_meta(tmp_path / "md.csv",
                       ["S1_AAAA,cluster_0\n", "S1_CCCC,cluster_1\n"])
    with pytest.raises(ValueError, match="does not recognise"):
        _validate_user_metadata(path)


def test_metadata_error_names_the_offending_labels(tmp_path):
    path = _write_meta(tmp_path / "md.csv",
                       ["S1_AAAA,wibble\n", "S1_CCCC,B naive\n"])
    with pytest.raises(ValueError) as exc:
        _validate_user_metadata(path)
    assert "wibble" in str(exc.value)


def test_metadata_with_no_b_lineage_at_all_fails_hard(tmp_path):
    path = _write_meta(tmp_path / "md.csv",
                       ["S1_AAAA,CD4 T\n", "S1_CCCC,CD14 Mono\n"])
    with pytest.raises(ValueError, match="no B or plasma cell label"):
        _validate_user_metadata(path)


def test_azimuth_metadata_passes_validation(tmp_path):
    path = _write_meta(tmp_path / "md.csv",
                       ["S1_AAAA,B naive\n", "S1_CCCC,CD4 T\n",
                        "S1_GGGG,Plasmablast\n", "S1_TTTT,pDC\n"])
    _validate_user_metadata(path)  # must not raise


def test_explicit_is_b_cell_column_skips_label_validation(tmp_path):
    """An author who wrote booleans was explicit; don't second-guess them."""
    path = tmp_path / "md.csv"
    path.write_text("cell,is_b_cell,celltype\nS1_AAAA,TRUE,cluster_0\n")
    _validate_user_metadata(str(path))  # must not raise


# --------------------------------------------------------------------------- #
# Normalisation: labels -> booleans `_call_internal.py` actually reads
# --------------------------------------------------------------------------- #


def test_normalize_adds_is_b_cell_from_azimuth_labels(tmp_path):
    src = _write_meta(tmp_path / "src.csv",
                      ["S1_AAAA,B naive\n", "S1_CCCC,CD4 T\n",
                       "S1_GGGG,Plasmablast\n", "S1_TTTT,CD14 Mono\n"])
    dst = tmp_path / "dst.csv"
    _normalize_metadata(src, str(dst))

    rows = {r["cell"]: r for r in csv.DictReader(open(dst))}
    assert rows["S1_AAAA"]["is_b_cell"] == "TRUE"
    assert rows["S1_GGGG"]["is_b_cell"] == "TRUE", "plasmablasts are B lineage"
    assert rows["S1_CCCC"]["is_b_cell"] == "FALSE"
    assert rows["S1_CCCC"]["is_t_cell"] == "TRUE"
    assert rows["S1_TTTT"]["is_b_cell"] == "FALSE"
    assert rows["S1_TTTT"]["is_t_cell"] == "FALSE"
    # Original columns survive untouched.
    assert rows["S1_AAAA"]["celltype"] == "B naive"


def test_normalize_copies_byte_for_byte_when_is_b_cell_already_present(tmp_path):
    src = tmp_path / "src.csv"
    src.write_text("cell,is_b_cell,custom\nS1_AAAA,TRUE,mine\n")
    dst = tmp_path / "dst.csv"
    _normalize_metadata(str(src), str(dst))
    assert dst.read_text() == src.read_text()


def test_normalized_columns_are_the_ones_call_internal_prefers():
    """`_call_internal.py` resolves is_b_cell/is_bcell BEFORE
    broad_celltype/celltype, so emitting booleans wins without editing a file
    this work does not own."""
    import pathlib

    import rebveal
    source = (pathlib.Path(rebveal.__file__).parent / "_call_internal.py").read_text()
    assert "for col in ['is_b_cell', 'is_bcell']" in source
    assert "'B_cell', 'Plasma_cell', 'Plasma'" in source


# --------------------------------------------------------------------------- #
# Marker panel: plasma cells are B lineage
# --------------------------------------------------------------------------- #


def test_plasma_markers_are_present():
    for marker in ("MZB1", "XBP1", "SDC1", "JCHAIN"):
        assert marker in PLASMA_MARKERS
    assert "Plasma" in B_LINEAGE


def test_b_markers_are_unchanged_for_ordinary_b_cells():
    for marker in ("MS4A1", "CD19", "CD79A"):
        assert marker in B_MARKERS


def _write_cr(dir, genes, barcodes, dense):
    import numpy as np
    from scipy.io import mmwrite
    from scipy.sparse import csc_matrix
    dir.mkdir(parents=True, exist_ok=True)
    with gzip.open(dir / "features.tsv.gz", "wt") as f:
        for g in genes:
            f.write(f"ENSG_{g}\t{g}\tGene Expression\n")
    with gzip.open(dir / "barcodes.tsv.gz", "wt") as f:
        for b in barcodes:
            f.write(b + "\n")
    import io
    buf = io.BytesIO()
    mmwrite(buf, csc_matrix(np.array(dense)))
    with gzip.open(dir / "matrix.mtx.gz", "wb") as f:
        f.write(buf.getvalue())


def test_plasma_cell_with_no_ms4a1_is_still_called_b(tmp_path):
    """The regression that matters: an ASC has shed MS4A1/CD19/CD22/HLA-DRA.
    Scored on the old B_MARKERS panel alone it loses to whatever background
    marker happens to win -- and drops out of the B-cell denominator."""
    cr = tmp_path / "filtered_feature_bc_matrix"
    genes = ["MS4A1", "CD19", "MZB1", "JCHAIN", "XBP1", "CD3D", "LYZ"]
    #            plasma cell            naive B cell
    dense = [
        [0,   12],  # MS4A1
        [0,    8],  # CD19
        [220,  0],  # MZB1
        [180,  0],  # JCHAIN
        [90,   0],  # XBP1
        [2,    1],  # CD3D  (ambient)
        [3,    1],  # LYZ   (ambient)
    ]
    _write_cr(cr, genes, ["AAAC-1", "CCCG-1"], dense)

    nc, md = tmp_path / "nc.csv", tmp_path / "md.csv"
    annotate_sample("S1", str(cr), str(nc), str(md))

    by_cell = {r["cell"]: r["is_b_cell"] for r in csv.DictReader(open(md))}
    assert by_cell["S1_AAAC"] == "TRUE", "plasma cell classified out of the B lineage"
    assert by_cell["S1_CCCG"] == "TRUE", "ordinary B cell must still be B"


def test_t_cell_is_still_not_b_after_adding_the_plasma_panel(tmp_path):
    cr = tmp_path / "filtered_feature_bc_matrix"
    _write_cr(cr, ["MS4A1", "MZB1", "CD3D", "CD3E", "TRAC"], ["TTTT-1"],
              [[0], [0], [30], [25], [40]])
    nc, md = tmp_path / "nc.csv", tmp_path / "md.csv"
    annotate_sample("S1", str(cr), str(nc), str(md))
    rows = list(csv.DictReader(open(md)))
    assert rows[0]["is_b_cell"] == "FALSE"
