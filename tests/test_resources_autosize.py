"""The two defaults that used to be fixed numbers, and the run they cost.

`--limitBAMsortRAM` at a hardcoded 24 GB and `--runThreadN` at a hardcoded 8
are both knowable at runtime from the job's own allocation. These tests pin
the two properties that make auto-sizing safe to ship: it never returns LESS
than the historical default, and an explicit value always wins.
"""

import importlib

import pytest

from rebveal import _resources


@pytest.fixture(autouse=True)
def _clear_slurm(monkeypatch):
    for var in ("SLURM_MEM_PER_NODE", "SLURM_MEM_PER_CPU", "SLURM_CPUS_PER_TASK"):
        monkeypatch.delenv(var, raising=False)


def test_slurm_mem_per_node_is_read_as_megabytes(monkeypatch):
    monkeypatch.setenv("SLURM_MEM_PER_NODE", "196608")        # 192 GB in MB
    assert _resources.available_memory_bytes() == 196608 * 1024 * 1024


def test_slurm_mem_per_cpu_is_multiplied_by_the_task_cpus(monkeypatch):
    monkeypatch.setenv("SLURM_MEM_PER_CPU", "8192")           # 8 GB/core
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "16")
    assert _resources.available_memory_bytes() == 8192 * 16 * 1024 * 1024


def test_sort_ram_never_drops_below_the_historical_default(monkeypatch):
    """A tiny allocation must not make a previously-working run fail."""
    monkeypatch.setenv("SLURM_MEM_PER_NODE", "8192")          # 8 GB
    assert _resources.auto_bam_sort_ram() == _resources._LEGACY_SORT_RAM


def test_sort_ram_scales_up_on_a_large_allocation(monkeypatch):
    monkeypatch.setenv("SLURM_MEM_PER_NODE", "196608")        # 192 GB
    got = _resources.auto_bam_sort_ram()
    assert got > _resources._LEGACY_SORT_RAM
    # 45% of 192 GB, leaving room for the ~30 GB resident genome.
    assert got == int(196608 * 1024 * 1024 * _resources._SORT_RAM_FRACTION)


def test_sort_ram_covers_the_depth_that_actually_failed(monkeypatch):
    """A 968M read-pair library needed 35.7 GB at 100 bins and died on 24 GB.

    On any node big enough to hold the GRCh38+EBV genome plus that sort, the
    auto value must clear it without the user knowing the number in advance.
    """
    monkeypatch.setenv("SLURM_MEM_PER_NODE", str(128 * 1024))  # 128 GB
    assert _resources.auto_bam_sort_ram() >= 35_732_611_755


def test_threads_follow_the_slurm_allocation(monkeypatch):
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "16")
    assert _resources.auto_threads() == 16


def test_threads_fall_back_when_nothing_is_exposed(monkeypatch):
    monkeypatch.setattr(_resources, "available_cpus", lambda: None)
    assert _resources.auto_threads(fallback=8) == 8


def test_unlimited_cgroup_sentinel_is_not_treated_as_a_real_limit(monkeypatch, tmp_path):
    """cgroup v1 writes a value near 2**63 to mean 'no limit'."""
    monkeypatch.setattr(_resources, "_read_int", lambda p: (1 << 63) - 1)
    # Falls through to /proc/meminfo or None; either way, never the sentinel.
    got = _resources.available_memory_bytes()
    assert got is None or got < (1 << 62)
