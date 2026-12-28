"""Which keys a study config may carry, and which ones do nothing.

YAML accepts any key. A misspelt one (`star_idx:`) and one that is accepted but
read by no code (`pipeline.min_latency_umi`) both leave the user believing a
setting took effect. :func:`config_key_warnings` names them.

These are warnings only. The lists below are the single place that says what a
config key means to `rebveal run` and to `rebveal call`; a test checks them
against the keys the code actually reads.
"""
from __future__ import annotations

import contextlib
import difflib
import os
from typing import Any, Dict, FrozenSet, Iterator, List, Mapping, Optional, Tuple

__all__ = ["IGNORED_PIPELINE", "PER_SAMPLE", "PIPELINE", "REPORTED_ENV",
           "TOP_LEVEL", "config_key_warnings", "keys_reported"]

#: Set to "1" by `rebveal run`, for the duration of the pipeline, once it has
#: reported the ignored keys of the config it loaded. The call stage it then
#: spawns is handed the same `pipeline:` block and inherits the environment,
#: so it stays quiet instead of reporting the same keys a second time.
#: `rebveal call` run on its own never sees this set and reports as usual.
REPORTED_ENV: str = "REBVEAL_CONFIG_KEYS_REPORTED"

#: Top-level keys read by `rebveal run`.
_RUN_TOP_LEVEL: FrozenSet[str] = frozenset({
    "output_dir", "samples", "star_index", "whitelist", "library_prep",
    "count_substrate", "enriched", "capture_mode", "metadata", "pipeline",
    "latency_genes", "lytic_genes", "eber_policy", "eber_policy_ack",
    "gex_absent_ack", "umi_len", "solo_strand", "threads", "star_threads",
    "limit_bam_sort_ram", "bam_sorting_bins", "gtf", "reference_fasta",
    "panel_dir",
})

#: Top-level keys only `rebveal call --config` reads. `rebveal run` hands the
#: caller its own config, into which only the `pipeline:` block is copied, so
#: at the top level of a run config these do nothing.
_CALL_ONLY_TOP_LEVEL: FrozenSet[str] = frozenset({
    "min_reads_per_umi", "precision_filter", "precision_min_latency_umi",
    "precision_lytic_programme_umi", "ebv_contigs", "eber_policy_check",
    "cohort_samples", "metadata_reference_dirs", "eber_policy_source",
    "eber_policy_check_libraries", "read_support_attested",
})

#: Of those, the ones `rebveal run` does honour when written under `pipeline:`.
_MOVE_UNDER_PIPELINE: FrozenSet[str] = frozenset({
    "min_reads_per_umi", "precision_filter", "precision_min_latency_umi",
    "precision_lytic_programme_umi", "read_support_attested",
})

TOP_LEVEL: FrozenSet[str] = _RUN_TOP_LEVEL | _CALL_ONLY_TOP_LEVEL

#: Keys read under `pipeline:` by the caller, plus the three that
#: `rebveal build-pickle --config` reads there (`enriched`, `panel`,
#: `ebv_contigs`).
PIPELINE: FrozenSet[str] = frozenset({
    "fdr_t3", "fdr_t4", "paired", "patient_groups", "eber_policy",
    "eber_policy_check", "min_reads_per_umi", "precision_filter",
    "precision_min_latency_umi", "precision_lytic_programme_umi",
    "enriched", "panel", "ebv_contigs", "metadata_allow_unmatched",
    "eber_candidates", "read_support_attested",
})

#: Keys read on each `samples:` entry.
PER_SAMPLE: FrozenSet[str] = frozenset({
    "name", "r1", "r2", "cellranger_dir", "paired_cellranger_dir",
    "paired_sample", "solo_strand", "umi_len", "enriched", "capture_mode",
    "donor", "library",
})

#: `pipeline:` keys that are accepted and read by nothing, with the value that
#: describes what the caller does anyway and why the key has no effect. A key
#: set to that value is left alone: it restates the behaviour, so nobody is
#: misled by it.
IGNORED_PIPELINE: Dict[str, Tuple[Any, str]] = {
    "min_latency_umi": (2, "the latency molecule floor is fixed at 2 in this "
                           "version and cannot be set from the config"),
    "restrict_to_bcells": (True, "calls are always made on B-lineage cells "
                                 "only"),
    "seed": (42, "the random seed is fixed at 42"),
}

_RUN_PIPELINE_ONLY_BUILD = {
    "enriched": "`rebveal run` takes the counting substrate from `library_prep` "
                "and `count_substrate`",
    "panel": "`rebveal run` takes the primer panel from `library_prep`",
}


def _suggest(key: str, known: FrozenSet[str]) -> str:
    close = difflib.get_close_matches(key, sorted(known), n=1, cutoff=0.6)
    return f" Did you mean `{close[0]}`?" if close else ""


def _elsewhere(key: str, here: str) -> Optional[str]:
    """Where `key` is read, when it is a real key written at the wrong level."""
    for level, known in (("the top level", TOP_LEVEL),
                         ("`pipeline:`", PIPELINE),
                         ("each `samples:` entry", PER_SAMPLE)):
        if level != here and key in known:
            return level
    return None


def _unknown(key: str, shown: str, here: str, known: FrozenSet[str]) -> str:
    where = _elsewhere(key, here)
    if where is not None:
        return (f"config key {shown} is ignored: `{key}` is read at {where}, "
                f"not at {here}.")
    return (f"config key {shown} is not a key rebveal reads at {here}, so it "
            f"is ignored.{_suggest(key, known)}")


@contextlib.contextmanager
def keys_reported() -> Iterator[None]:
    """Mark, for the enclosed block, that ignored keys were already reported.

    Child processes started inside the block inherit the marker; see
    :data:`REPORTED_ENV`. The previous state is restored on exit.
    """
    before = os.environ.get(REPORTED_ENV)
    os.environ[REPORTED_ENV] = "1"
    try:
        yield
    finally:
        if before is None:
            os.environ.pop(REPORTED_ENV, None)
        else:
            os.environ[REPORTED_ENV] = before


def config_key_warnings(raw: Mapping[str, Any], context: str = "run") -> List[str]:
    """Warnings for keys in a study config that will have no effect.

    Args:
        raw: The config as parsed from YAML, before any default is applied.
        context: ``"run"`` for `rebveal run`, ``"call"`` for
            `rebveal call --config`. They differ only in the top-level keys
            that `rebveal run` does not forward to the caller.

    Returns:
        One line per problem, empty when every key is read. Never raises on a
        malformed config; reporting that is the loader's job. Also empty for
        ``context="call"`` inside a `rebveal run` that has already reported
        (see :data:`REPORTED_ENV`), so each warning prints once per invocation.
    """
    out: List[str] = []
    if not isinstance(raw, Mapping):
        return out
    if context == "call" and os.environ.get(REPORTED_ENV) == "1":
        return out

    for key in raw:
        key_s = str(key)
        if key_s == "panel":
            out.append("config key 'panel' is ignored: the primer panel is "
                       "derived from `library_prep`.")
        elif key_s not in TOP_LEVEL:
            out.append(_unknown(key_s, repr(key_s), "the top level", TOP_LEVEL))
        elif context == "run" and key_s in _MOVE_UNDER_PIPELINE:
            out.append(f"config key {key_s!r} is ignored at the top level by "
                       f"`rebveal run`. Write it under `pipeline:` "
                       f"(pipeline.{key_s}) for it to take effect.")
        elif context == "run" and key_s in _CALL_ONLY_TOP_LEVEL:
            out.append(f"config key {key_s!r} is ignored by `rebveal run`, "
                       "which works this out from the data.")

    pipeline = raw.get("pipeline")
    for key in (pipeline if isinstance(pipeline, Mapping) else {}):
        key_s, shown = str(key), f"'pipeline.{key}'"
        if key_s in IGNORED_PIPELINE:
            effective, why = IGNORED_PIPELINE[key_s]
            if pipeline[key] != effective:
                out.append(f"config key {shown} is ignored: {why}. The value "
                           f"{pipeline[key]!r} has no effect.")
        elif key_s not in PIPELINE:
            out.append(_unknown(key_s, shown, "`pipeline:`", PIPELINE))
        elif context == "run" and key_s in _RUN_PIPELINE_ONLY_BUILD:
            out.append(f"config key {shown} is ignored: "
                       f"{_RUN_PIPELINE_ONLY_BUILD[key_s]}.")

    samples = raw.get("samples")
    for i, sample in enumerate(samples if isinstance(samples, list) else []):
        if not isinstance(sample, Mapping):
            continue
        name = sample.get("name", f"samples[{i}]")
        for key in sample:
            key_s = str(key)
            if key_s not in PER_SAMPLE:
                out.append(_unknown(key_s, f"{key_s!r} on sample {name!r}",
                                    "each `samples:` entry", PER_SAMPLE))
    return out
