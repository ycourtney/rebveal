"""No module-level statistical helper may be re-defined inside `main()`.

WHY THIS EXISTS

`_call_internal.py` once carried two copies of all 16 statistical helpers: a
module-level set, and a nested set defined inside `main()`. A nested definition
shadows the module-level one for every call made inside `main()`, so the two
copies can silently disagree about the statistics while the entire test suite
stays green -- every stats test imports the MODULE-LEVEL symbol, and no test
executes `main()`.

That is not hypothetical. Resolving the 2026-08-05 merge by naively taking the
`consolidate/v1.7.0` side would have reinstated the pre-repair nested copies:
`simulate_null_batch` with `mask = Y.sum(axis=1) >= 1` (defect C2 verbatim),
`nb_sf` on the NB2 parameterisation, and `calibrate_phi_nb` binary-searching in
the wrong direction for NB1. Measured at the time: that resolution passed
80/80 stats tests, INCLUDING `test_stats_null_conditioning.py`, the dedicated
C2 regression test.

So the suite structurally could not detect a silent revert of the entire
statistical core. This test closes that hole. It is static, costs
milliseconds, and would have made the conflict self-diagnosing.
"""
import ast
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src" / "rebveal" / "_call_internal.py"


def test_main_does_not_shadow_module_level_helpers():
    tree = ast.parse(SRC.read_text())
    module_fns = {n.name for n in tree.body if isinstance(n, ast.FunctionDef)}
    main = next(n for n in tree.body
                if isinstance(n, ast.FunctionDef) and n.name == "main")
    nested = {n.name for n in ast.walk(main)
              if isinstance(n, ast.FunctionDef) and n is not main}
    shadowed = sorted(nested & module_fns)
    assert not shadowed, (
        f"main() re-defines module-level function(s) {shadowed}; the nested "
        "copy wins for every call inside main(), so the module-level version "
        "(and any repair applied to it) is silently bypassed"
    )
