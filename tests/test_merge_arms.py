"""The merge must count a molecule once and write every threshold bin."""
import pickle

import pytest

from rebveal._merge_arms import merge, merge_sample


def _arm(*t):
    return {(bc, umi): {g: r} for bc, umi, g, r in t}


def test_a_molecule_in_both_arms_is_written_once():
    obj, st = merge({"gex": _arm(("bc1", "AAA", "EBER1", 3)),
                     "eber": _arm(("bc1", "AAA", "EBER1", 9))}, [0.1], "S")
    assert st["molecules_pooled"] == 1
    assert st["molecules_corroborated"] == 1
    assert obj["S"][0.1]["bc1"]["EBER1"] == {"AAA": 9}      # max read support kept


def test_complementary_arms_union():
    obj, st = merge({"gex": _arm(("bc1", "AAA", "BART", 2)),
                     "eber": _arm(("bc1", "BBB", "EBER1", 2))}, [0.1], "S")
    assert st["molecules_pooled"] == 2
    assert st["overlap_fraction"] == 0.0
    assert set(obj["S"][0.1]["bc1"]) == {"BART", "EBER1"}


def test_pooled_never_exceeds_the_sum_of_arms():
    obj, st = merge({"gex": _arm(("b","1","G",2), ("b","2","G",2)),
                     "eber": _arm(("b","2","E",2), ("b","3","E",2))}, [0.1], "S")
    assert st["molecules_pooled"] == 3 <= sum(st["molecules_by_arm"].values())
    assert st["molecules_pooled"] == 4 - st["molecules_corroborated"]


def test_every_threshold_bin_is_written():
    """A pickle with only the top bin makes the caller return zero everywhere."""
    obj, _ = merge({"gex": _arm(("bc1","AAA","EBER1",2))}, [0.1,0.2,0.3,0.4,0.5], "S")
    assert sorted(obj["S"]) == [0.1, 0.2, 0.3, 0.4, 0.5]
    for t in obj["S"]:
        assert obj["S"][t]["bc1"]["EBER1"] == {"AAA": 2}


def test_no_thresholds_raises_rather_than_writing_an_unusable_pickle():
    with pytest.raises(ValueError, match="most permissive"):
        merge({"gex": _arm(("b","1","G",2))}, [], "S")


def test_barcode_suffixes_are_normalised_before_dedup(tmp_path):
    d = tmp_path / "arm1" / "S"; d.mkdir(parents=True)
    pickle.dump({"S": {0.1: {"bc1-1": {"EBER1": {"AAA": 4}}}}},
                open(d / "rebveal_cell_genes.pkl", "wb"))
    d2 = tmp_path / "arm2" / "S"; d2.mkdir(parents=True)
    pickle.dump({"S": {0.1: {"bc1": {"EBER1": {"AAA": 6}}}}},
                open(d2 / "rebveal_cell_genes.pkl", "wb"))
    st = merge_sample({"eber": tmp_path/"arm1", "gex": tmp_path/"arm2"}, "S", tmp_path/"out")
    assert st["molecules_pooled"] == 1 and st["molecules_corroborated"] == 1


def test_missing_sample_raises():
    with pytest.raises(FileNotFoundError):
        merge_sample({"gex": "/nonexistent"}, "S", "/tmp/x")


def test_load_arm_reads_the_widest_bin_not_the_strictest(tmp_path):
    """Bins are cumulative; the lowest threshold is the superset and is what the
    caller selects. Reading max() returned an empty table for two libraries whose
    calibration failed and left the strict bins bare -- reported as 'eber=0'."""
    from rebveal._merge_arms import load_arm

    d = tmp_path / "arm" / "S"; d.mkdir(parents=True)
    pickle.dump({"S": {0.1: {"bc1": {"EBER1": {"AAA": 4, "BBB": 3}}},
                       0.5: {}}},
                open(d / "rebveal_cell_genes.pkl", "wb"))
    table, th = load_arm(tmp_path / "arm", "S")
    assert th == {0.1, 0.5}
    assert len(table) == 2, "read the strict (empty) bin instead of the widest"


def _write(d, sample, obj):
    (d / sample).mkdir(parents=True, exist_ok=True)
    pickle.dump(obj, open(d / sample / "rebveal_cell_genes.pkl", "wb"))


def test_an_arm_split_across_two_run_dirs_is_resolved(tmp_path):
    """The EBER arm's 13 samples live in two run directories; a merge that
    reads only one silently reports 'eber=0' for the substantive positives."""
    from rebveal._merge_arms import resolve_arm_dir

    a, b = tmp_path / "a", tmp_path / "b"
    _write(a, "sampleG11", {"sampleG11": {0.1: {"bc": {"EBER1": {"U": 3}}}}})
    _write(b, "sampleG6", {"sampleG6": {0.1: {"bc": {"EBER1": {"U": 3}}}}})
    assert resolve_arm_dir([a, b], "sampleG6", "eber") == b
    assert resolve_arm_dir([a, b], "sampleG11", "eber") == a
    assert resolve_arm_dir([a, b], "LCN9", "eber") is None


def test_a_sample_in_two_dirs_of_one_arm_raises_rather_than_picking(tmp_path):
    from rebveal._merge_arms import resolve_arm_dir

    a, b = tmp_path / "a", tmp_path / "b"
    for d in (a, b):
        _write(d, "sampleG6", {"sampleG6": {0.1: {"bc": {"EBER1": {"U": 3}}}}})
    with pytest.raises(ValueError, match="name the one you mean"):
        resolve_arm_dir([a, b], "sampleG6", "eber")


def test_stats_record_which_directory_each_arm_came_from(tmp_path):
    a, b = tmp_path / "eber1", tmp_path / "gex"
    _write(a, "S", {"S": {0.1: {"bc": {"EBER1": {"U": 3}}}}})
    _write(b, "S", {"S": {0.1: {"bc": {"BART": {"V": 3}}}}})
    st = merge_sample({"eber": [a], "gex": [b]}, "S", tmp_path / "out")
    assert st["sources"] == {"eber": str(a), "gex": str(b)}
