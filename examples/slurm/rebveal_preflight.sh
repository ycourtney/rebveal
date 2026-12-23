#!/bin/bash
# ---------------------------------------------------------------------------
# rebveal version preflight -- source this at the top of any job script.
#
#   source "$(dirname "$0")/rebveal_preflight.sh"
#   rebveal_require_version 1.14.0
#
# Why: a cluster install drifts behind the repository silently, and jobs then
# keep producing calls from a version nobody can name afterwards.
#
# Fails the job immediately rather than emitting results attributable to
# nothing. Set REBVEAL_SKIP_VERSION_CHECK=1 to bypass deliberately.
# ---------------------------------------------------------------------------

rebveal_require_version() {
    local required="$1"
    if [ -z "$required" ]; then
        echo "FATAL: rebveal_require_version needs a version, e.g. 1.14.0" >&2
        return 1
    fi

    if [ "${REBVEAL_SKIP_VERSION_CHECK:-0}" = "1" ]; then
        echo "WARNING: rebveal version check skipped by REBVEAL_SKIP_VERSION_CHECK" >&2
        return 0
    fi

    # Prefer the interpreter the caller's env put first; fall back to python3.
    # A bare `python` does not exist on many modern systems.
    local py=""
    for candidate in "${REBVEAL_PYTHON:-}" python python3; do
        [ -n "$candidate" ] || continue
        if command -v "$candidate" >/dev/null 2>&1; then
            py="$candidate"
            break
        fi
    done
    if [ -z "$py" ]; then
        echo "FATAL: no python interpreter on PATH." >&2
        return 1
    fi

    local have
    have=$("$py" -c 'import rebveal; print(rebveal.__version__)' 2>/dev/null)
    if [ -z "$have" ]; then
        echo "FATAL: rebveal is not importable by $py in this environment." >&2
        echo "       Activate the right conda env before submitting." >&2
        return 1
    fi

    if [ "$have" != "$required" ]; then
        echo "FATAL: rebveal version mismatch." >&2
        echo "       installed: $have" >&2
        echo "       required:  $required" >&2
        echo "       Results from a version you did not intend are worse than no" >&2
        echo "       results. Upgrade, or change the required version knowingly." >&2
        return 1
    fi

    echo "[rebveal preflight] version $have OK"
    return 0
}
