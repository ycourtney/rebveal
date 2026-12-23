"""One cohort config + a SLURM array, instead of one config per sample.

`run_pipeline` iterates samples sequentially, so a 12-sample config is one job
that runs them back to back. Splitting is statistically free -- BH FDR is
already applied per-sample in `_call_internal` -- but only SAFE if each task
gets its own output directory, because `rebveal_ncount.csv` and
`rebveal_metadata.csv` are shared files every sample appends to.
"""

import os

import pytest

from rebveal._run import select_one_sample

COHORT = {
    "output_dir": "/results/cohort",
    "star_index": "/refs/idx",
    "whitelist": "/refs/wl.txt",
    "library_prep": "v2",
    "samples": [{"name": "S1", "r1": "a", "r2": "b", "cellranger_dir": "c"},
                {"name": "S2", "r1": "d", "r2": "e", "cellranger_dir": "f"},
                {"name": "S3", "r1": "g", "r2": "h", "cellranger_dir": "i"}],
}


def test_selecting_by_name_keeps_exactly_that_sample():
    got = select_one_sample(COHORT, name="S2")
    assert [s["name"] for s in got["samples"]] == ["S2"]


def test_selecting_by_index_maps_to_the_array_task():
    for i, expected in enumerate(("S1", "S2", "S3")):
        assert select_one_sample(COHORT, index=i)["samples"][0]["name"] == expected


def test_output_dir_is_isolated_per_sample():
    """The shared appended CSVs are why concurrent tasks need separate dirs."""
    dirs = {select_one_sample(COHORT, index=i)["output_dir"] for i in range(3)}
    assert len(dirs) == 3
    assert dirs == {os.path.join("/results/cohort", n) for n in ("S1", "S2", "S3")}


def test_the_original_config_is_not_mutated():
    select_one_sample(COHORT, name="S1")
    assert len(COHORT["samples"]) == 3
    assert COHORT["output_dir"] == "/results/cohort"


def test_everything_else_is_carried_through():
    got = select_one_sample(COHORT, index=0)
    for key in ("star_index", "whitelist", "library_prep"):
        assert got[key] == COHORT[key]


def test_out_of_range_index_is_an_error_not_a_silent_noop():
    """An --array wider than the config must fail loudly, not skip samples."""
    with pytest.raises(ValueError, match="out of range"):
        select_one_sample(COHORT, index=3)


def test_unknown_name_lists_what_is_available():
    with pytest.raises(ValueError) as excinfo:
        select_one_sample(COHORT, name="nope")
    assert "S1" in str(excinfo.value)


def test_exactly_one_selector_is_required():
    with pytest.raises(ValueError):
        select_one_sample(COHORT)
    with pytest.raises(ValueError):
        select_one_sample(COHORT, name="S1", index=0)


def test_empty_sample_list_is_refused():
    with pytest.raises(ValueError, match="no samples"):
        select_one_sample({"output_dir": "/o", "samples": []}, index=0)
