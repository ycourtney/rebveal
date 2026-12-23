"""How much memory and how many cores this process may actually use.

Why this exists
---------------
Two rebveal defaults were fixed numbers that do not survive contact with a real
cluster, and both fail in ways that cost a whole run:

- ``--limitBAMsortRAM`` defaulted to 24 GB. STAR needs roughly (BAM size /
  ``--outBAMsortingBinsN``) for the coordinate sort, so a deep library exceeds
  24 GB and STAR exits with fatal error 102 -- *after* extract, mapping and
  Solo counting have all succeeded. Measured: a 968M read-pair 5' library
  needed 35.7 GB at 100 bins (23.7 GB at 200), and died ~8 h in. The user is
  then told to re-run with a number they could not have known in advance.
- ``--runThreadN`` defaulted to 8. A job that asks SLURM for 16 cores leaves
  half the allocation idle, silently, for the entire mapping stage.

Neither default is knowable up front by the person running the tool, but both
are knowable by the tool at runtime. This module reads them from the
environment the job is actually running in.

Everything here degrades to ``None`` rather than guessing, and every caller
keeps its previous fixed default for the ``None`` case, so a machine that
exposes nothing behaves exactly as before.
"""

from __future__ import annotations

import importlib
import logging
import os
import platform
import re
from typing import Callable, Dict, List, Optional, Tuple

# Every third-party module a `rebveal run` imports lazily, i.e. only on reaching
# the stage that needs it. Submodules are named on purpose: the step that
# crashed on a real cluster was `from scipy.io import mmread`, and a compiled submodule can
# fail to load while its parent package imports cleanly.
RUNTIME_MODULES: Tuple[str, ...] = (
    "numpy",
    "scipy.io",
    "scipy.stats",
    "scipy.optimize",
    "pysam",
    "matplotlib.pyplot",
    "yaml",
)

logger = logging.getLogger(__name__)

__all__ = ["available_memory_bytes", "available_cpus",
           "auto_bam_sort_ram", "auto_threads", "check_tool",
           "check_python_imports", "RUNTIME_MODULES", "MIN_TOOL_VERSIONS",
           "minimum_version_text", "tool_version", "tool_version_warning"]

#: Previous hardcoded default, and the floor for the auto-sized value. Never
#: return LESS than what the tool used to use.
_LEGACY_SORT_RAM: int = 24_000_000_000

#: Fraction of the job's memory the coordinate sort may claim. STAR also holds
#: the genome resident (~30 GB for GRCh38+EBV) plus per-thread buffers, so the
#: sort cannot have the whole allocation. 0.45 leaves room for both on the
#: 64 GB - 256 GB range typical of a scRNA-seq node.
_SORT_RAM_FRACTION: float = 0.45


def _read_int(path: str) -> Optional[int]:
    try:
        with open(path) as fh:
            value = fh.read().strip()
    except OSError:
        return None
    if not value or not value.lstrip("-").isdigit():
        return None          # cgroup v2 writes "max" when unlimited
    n = int(value)
    return n if n > 0 else None


def available_memory_bytes() -> Optional[int]:
    """Memory this process may use, or None if nothing reliable is exposed.

    Checks, in order: the SLURM allocation, the cgroup limit (v2 then v1), and
    finally total system memory. The SLURM value is preferred because it is the
    number the scheduler will actually kill the job over.
    """
    per_node = os.environ.get("SLURM_MEM_PER_NODE")
    if per_node and per_node.isdigit() and int(per_node) > 0:
        return int(per_node) * 1024 * 1024          # SLURM reports MB

    per_cpu = os.environ.get("SLURM_MEM_PER_CPU")
    cpus = os.environ.get("SLURM_CPUS_PER_TASK")
    if (per_cpu and per_cpu.isdigit() and int(per_cpu) > 0
            and cpus and cpus.isdigit() and int(cpus) > 0):
        return int(per_cpu) * int(cpus) * 1024 * 1024

    for path in ("/sys/fs/cgroup/memory.max",                    # cgroup v2
                 "/sys/fs/cgroup/memory/memory.limit_in_bytes"):  # cgroup v1
        n = _read_int(path)
        # cgroup v1 writes a sentinel near 2**63 to mean "unlimited"; treat
        # anything absurd as absent rather than handing STAR a nonsense number.
        if n is not None and n < (1 << 62):
            return n

    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) * 1024           # kB
    except (OSError, ValueError, IndexError):
        pass
    return None


def available_cpus() -> Optional[int]:
    """Cores this process may use, or None.

    ``SLURM_CPUS_PER_TASK`` first, then the process's CPU affinity mask, which
    is what a cgroup-confined container actually gets. ``os.cpu_count()`` is
    deliberately last: it reports the machine, not the allocation.
    """
    cpus = os.environ.get("SLURM_CPUS_PER_TASK")
    if cpus and cpus.isdigit() and int(cpus) > 0:
        return int(cpus)
    try:
        return len(os.sched_getaffinity(0)) or None
    except (AttributeError, OSError):
        return os.cpu_count()


def auto_bam_sort_ram(fallback: int = _LEGACY_SORT_RAM) -> int:
    """Bytes for STAR ``--limitBAMsortRAM``, sized to this job's memory.

    Returns at least `fallback`, so this can only ever raise the ceiling STAR
    is allowed to use -- it cannot make a previously-working run fail. A higher
    ceiling costs nothing when unused: STAR allocates what the sort needs and
    compares it against the limit, it does not reserve the limit.
    """
    total = available_memory_bytes()
    if total is None:
        return fallback
    sized = int(total * _SORT_RAM_FRACTION)
    if sized <= fallback:
        return fallback
    logger.info("BAM sort RAM ceiling auto-sized to %.1f GB (%.0f%% of the "
                "%.1f GB available to this job)",
                sized / 1e9, _SORT_RAM_FRACTION * 100, total / 1e9)
    return sized


def auto_threads(fallback: int = 8) -> int:
    """Thread count for STAR ``--runThreadN``, from this job's allocation."""
    cpus = available_cpus()
    if cpus is None or cpus <= 0:
        return fallback
    if cpus != fallback:
        logger.info("STAR threads auto-set to %d (this job's allocation)", cpus)
    return cpus


#: (major, minor, patch, letter). STAR releases carry a letter (2.7.11b);
#: samtools releases do not, and usually have no patch number either.
ToolVersion = Tuple[int, int, int, str]

#: Oldest versions rebveal is tested against. Older ones are warned about,
#: never refused: many work, and the user may have nothing newer to load.
MIN_TOOL_VERSIONS: Dict[str, ToolVersion] = {
    "STAR": (2, 7, 11, "b"),
    "samtools": (1, 17, 0, ""),
}

#: Where the version number sits in each tool's `--version` text. STAR prints
#: it bare (`2.7.11b`, older builds `STAR_2.7.4a`); samtools prints
#: `samtools 1.17` followed by lines about htslib that must not be read.
_VERSION_PATTERNS = {
    "STAR": re.compile(r"(?<![\d.])(\d{1,4})\.(\d{1,4})\.(\d{1,4})([a-z]?)"),
    "samtools": re.compile(
        r"(?:samtools|version:?)\s+v?(\d{1,4})\.(\d{1,4})(?:\.(\d{1,4}))?()",
        re.IGNORECASE),
}


def _format_version(version: ToolVersion, tool: str) -> str:
    major, minor, patch, letter = version
    if tool == "samtools" and patch == 0:
        return f"{major}.{minor}"
    return f"{major}.{minor}.{patch}{letter}"


def minimum_version_text(tool: str) -> str:
    """The minimum tested version of `tool`, as the tool itself would print it."""
    return _format_version(MIN_TOOL_VERSIONS[tool], tool)


def tool_version(tool: str, text: object) -> Optional[ToolVersion]:
    """Read a version out of a tool's `--version` output.

    Args:
        tool: ``"STAR"`` or ``"samtools"``.
        text: Whatever the tool printed. Anything that is not text is treated
            as unreadable.

    Returns:
        ``(major, minor, patch, letter)``, or None when `tool` is not one this
        module knows or no version can be found. Never raises.
    """
    pattern = _VERSION_PATTERNS.get(tool)
    if pattern is None or not isinstance(text, str):
        return None
    # A banner is a few lines; cap what is scanned so odd output stays cheap.
    found = pattern.search(text[:4096])
    if found is None:
        return None
    major, minor, patch, letter = found.groups()
    return int(major), int(minor), int(patch or 0), letter or ""


def tool_version_warning(tool: str, text: object) -> Optional[str]:
    """A warning when `tool` is older than tested, or its version is unreadable.

    Returns:
        None when the version meets the minimum, when the tool has no minimum,
        or when it printed nothing at all (a stubbed runner).
    """
    if tool not in MIN_TOOL_VERSIONS:
        return None
    if not isinstance(text, str) or not text.strip():
        return None
    version = tool_version(tool, text)
    wanted = minimum_version_text(tool)
    if version is None:
        return (f"could not read a version from `{tool} --version`; rebveal is "
                f"tested with {tool} {wanted} or newer.")
    if version >= MIN_TOOL_VERSIONS[tool]:
        return None
    return (f"{tool} {_format_version(version, tool)} is older than the "
            f"{wanted} rebveal is tested with. It may work, but results on "
            f"older versions are not checked; upgrade with `conda install -c "
            f"conda-forge -c bioconda {_CONDA_SPEC[tool]}` if you can.")


#: conda spec to suggest when an external tool is missing or old.
_CONDA_SPEC = {"STAR": f"'star>={minimum_version_text('STAR')}'",
               "samtools": f"'samtools>={minimum_version_text('samtools')}'"}


def check_tool(tool: str, why: str, runner=None) -> Optional[str]:
    """None if `tool` runs, else a human-readable problem.

    Being on PATH is not the same as being runnable: a cluster module can put a
    binary on PATH while its shared libraries are missing on that node. This is
    the check that has to happen BEFORE a multi-hour stage, not after it --
    `rebveal align` shells out to samtools only at the very end, so a missing
    samtools surfaced 14.5 hours into a real run, after STAR and the coordinate
    sort had both finished.
    """
    import shutil
    import subprocess

    # `runner` lets a caller pass its OWN subprocess.run. cli.align's is patched
    # in tests, and a probe that ignored that patch would really try to execute
    # STAR and abort every parameter-construction test.
    run = runner if runner is not None else subprocess.run
    # When a caller injects its own runner, THAT is the authority on whether the
    # tool works -- not PATH. Skipping the PATH probe in that case keeps the
    # check consistent with callers whose subprocess layer is substituted, and
    # avoids reporting "not on PATH" for a tool the caller can reach anyway.
    injected = run is not subprocess.run
    path = shutil.which(tool)
    if path is None and not injected:
        return (f"{tool} is not on PATH (needed for {why}). Activate the conda "
                f"env from environment.yml, load your cluster's module, or run "
                f"`conda install -c conda-forge -c bioconda {_CONDA_SPEC.get(tool, tool.lower())}`")
    try:
        # `errors="replace"`: only the exit code decides, and the text is read
        # for a hint when the tool fails. Ubuntu's packaged samtools prints a
        # non-UTF-8 byte in its compiler flags, and strict decoding turned a
        # working samtools into an uncaught UnicodeDecodeError.
        proc = run([tool, "--version"], capture_output=True,
                   text=True, errors="replace", timeout=60)
    except (OSError, subprocess.SubprocessError) as exc:
        return f"{tool} could not be run (needed for {why}): {exc}"
    if getattr(proc, "returncode", 0) != 0:
        said = getattr(proc, "stderr", None) or getattr(proc, "stdout", None) or ""
        detail = (said if isinstance(said, str) else repr(said)).strip().splitlines()
        hint = detail[0] if detail else f"exit {proc.returncode}"
        return (f"{tool} is present ({path or tool}) but fails to run (needed for {why}): "
                f"{hint}. On a cluster this usually means the module is loaded but "
                f"broken on this node -- pin a working version.")
    # The tool runs. Its version is worth a warning, never a failure.
    note = tool_version_warning(tool, getattr(proc, "stdout", None))
    if note:
        logger.warning("%s", note)
    return None


def check_python_imports(
    importer: Optional[Callable[[str], object]] = None,
) -> List[str]:
    """Import every module a run needs later; return one problem per failure.

    Installed is not the same as importable. A venv on a cluster can hold numpy
    while a shared library it links against is absent on one node, and rebveal
    imports its heavy modules lazily, so the failure waits for the stage that
    first needs them. On one cluster that was the cell-annotation step: 7 of 17 array
    tasks ran extract, STAR and the pickle build, then died on
    `ImportError: libgfortran.so.3`. This is `check_tool` for Python modules.

    Args:
        importer: Substitute for `importlib.import_module`, for tests.

    Returns:
        Human-readable problems, empty when every module loads.
    """
    load = importer if importer is not None else importlib.import_module
    problems: List[str] = []
    for name in RUNTIME_MODULES:
        try:
            load(name)
        except Exception as exc:  # noqa: BLE001 -- an import can raise anything
            detail = str(exc).strip().splitlines()
            hint = detail[-1] if detail else type(exc).__name__
            problems.append(
                f"Python module {name!r} is installed but cannot be imported on "
                f"this node ({platform.node()}): {hint}. A later stage needs it, "
                f"so the run would die there after the alignment had finished. "
                f"Reinstall it from a binary wheel, or load the module that "
                f"provides the missing library.")
    return problems
