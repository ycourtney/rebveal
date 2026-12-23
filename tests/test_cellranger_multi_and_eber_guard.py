"""`cellranger multi` layout support, and the EBER policy-vs-data guard.

Two defects found auditing 1.14.0 (2026-08-26):

1. Every consumer assumed `cellranger count`'s
   `outs/filtered_feature_bc_matrix/`. `cellranger multi` writes
   `outs/per_sample_outs/<sample>/count/sample_filtered_feature_bc_matrix/` --
   different parent, different basename -- so a clean multi run was rejected at
   preflight.

2. `detect_eber_amplicon` correctly identifies a library where EBER is genuine
   per-cell signal, but only logged a warning. Under the default
   `eber_policy: exclude` that library silently reports zero. On Younis the same
   mistake moved 23.19 -> 0.43 EBV+ B cells per 10K.
"""
import json
import pytest

from rebveal._run import matrix_dir, _barcodes_file, _assert_eber_policy_matches_data


def _count_layout(root, name="outs"):
    d = root / name / "filtered_feature_bc_matrix"
    d.mkdir(parents=True)
    (d / "barcodes.tsv.gz").write_bytes(b"")
    return root / name


def _multi_layout(root, samples=("S1",), name="outs"):
    for s in samples:
        d = root / name / "per_sample_outs" / s / "count" / \
            "sample_filtered_feature_bc_matrix"
        d.mkdir(parents=True)
        (d / "barcodes.tsv.gz").write_bytes(b"")
    return root / name


class TestMatrixDir:
    def test_count_layout_resolves(self, tmp_path):
        outs = _count_layout(tmp_path)
        assert matrix_dir(outs).name == "filtered_feature_bc_matrix"

    def test_multi_single_sample_resolves_without_a_name(self, tmp_path):
        outs = _multi_layout(tmp_path, ("S1",))
        got = matrix_dir(outs)
        assert got is not None
        assert got.name == "sample_filtered_feature_bc_matrix"
        assert got.parent.parent.name == "S1"

    def test_multi_many_samples_resolves_by_name(self, tmp_path):
        outs = _multi_layout(tmp_path, ("sampleG6", "sampleG7"))
        got = matrix_dir(outs, "sampleG7")
        assert got.parent.parent.name == "sampleG7"

    def test_multi_many_samples_refuses_to_guess(self, tmp_path):
        """Picking one would silently change every rate."""
        outs = _multi_layout(tmp_path, ("sampleG6", "sampleG7"))
        with pytest.raises(FileNotFoundError, match="none matches"):
            matrix_dir(outs, "NOT_A_SAMPLE")

    def test_pointing_directly_at_a_multi_sample_count_dir(self, tmp_path):
        outs = _multi_layout(tmp_path, ("S1",))
        assert matrix_dir(outs / "per_sample_outs" / "S1" / "count") is not None

    def test_unknown_layout_is_none_not_an_exception(self, tmp_path):
        (tmp_path / "empty").mkdir()
        assert matrix_dir(tmp_path / "empty") is None

    def test_barcodes_file_found_in_both_layouts(self, tmp_path):
        a = _count_layout(tmp_path / "a")
        b = _multi_layout(tmp_path / "b", ("S1",))
        assert _barcodes_file(a).name == "barcodes.tsv.gz"
        assert _barcodes_file(b, "S1").name == "barcodes.tsv.gz"


def _sidecar(tmp_path, suggested, verdict="barcoded 0.98, 3.1 reads/molecule"):
    pkl = tmp_path / "rebveal_cell_genes.pkl"
    pkl.write_bytes(b"")
    side = tmp_path / "rebveal_cell_genes.pkl.reference.json"
    side.write_text(json.dumps({
        "libraries": {"sampleG6": {"eber_policy_suggested": suggested,
                               "eber_verdict": verdict}}}))
    return pkl


class TestEberPolicyGuard:
    def test_raises_when_data_says_genuine_but_policy_excludes(self, tmp_path):
        pkl = _sidecar(tmp_path, "include")
        with pytest.raises(ValueError, match="GENUINE"):
            _assert_eber_policy_matches_data(pkl, "exclude", {})

    def test_names_the_offending_library_and_the_reason(self, tmp_path):
        pkl = _sidecar(tmp_path, "include")
        with pytest.raises(ValueError) as ei:
            _assert_eber_policy_matches_data(pkl, "exclude", {})
        assert "sampleG6" in str(ei.value)
        assert "reads/molecule" in str(ei.value)

    def test_ack_lets_a_deliberate_exclude_through(self, tmp_path):
        pkl = _sidecar(tmp_path, "include")
        _assert_eber_policy_matches_data(pkl, "exclude", {"eber_policy_ack": True})

    def test_amplicon_library_excludes_without_complaint(self, tmp_path):
        pkl = _sidecar(tmp_path, "exclude", "CB==EBER1 first 16bp in 0.97")
        _assert_eber_policy_matches_data(pkl, "exclude", {})

    def test_include_policy_is_never_blocked(self, tmp_path):
        pkl = _sidecar(tmp_path, "include")
        _assert_eber_policy_matches_data(pkl, "include", {})

    def test_missing_sidecar_does_not_break_a_run(self, tmp_path):
        pkl = tmp_path / "rebveal_cell_genes.pkl"
        pkl.write_bytes(b"")
        _assert_eber_policy_matches_data(pkl, "exclude", {})

    def test_unjudged_run_warns_rather_than_passing_quietly(self, tmp_path, caplog):
        """The enriched / Solo.out path produces no verdict, because it has no
        per-UMI read support to compute one from. An unchecked `exclude` must
        say so -- passing silently is the failure this guard exists to stop."""
        pkl = tmp_path / "rebveal_cell_genes.pkl"
        pkl.write_bytes(b"")
        (tmp_path / "rebveal_cell_genes.pkl.reference.json").write_text(
            json.dumps({"libraries": {"sampleG6": {"strand_purity": 0.99}}}))
        with caplog.at_level("WARNING"):
            _assert_eber_policy_matches_data(pkl, "exclude", {})
        assert "could not be checked" in caplog.text

    def test_no_warning_when_the_policy_is_include(self, tmp_path, caplog):
        pkl = tmp_path / "rebveal_cell_genes.pkl"
        pkl.write_bytes(b"")
        with caplog.at_level("WARNING"):
            _assert_eber_policy_matches_data(pkl, "include", {})
        assert "could not be checked" not in caplog.text
