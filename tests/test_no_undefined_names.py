"""No module may reference a name it never defines.

`_call_internal.py` shipped this for months:

    "latency_program": (latency_program_by_key.get(key, "")
                        if 'latency_program_by_key' in dir() else ""),

`latency_program_by_key` is defined NOWHERE. Bare `dir()` lists the LOCAL scope,
so the guard was always False, the NameError it would otherwise have raised
never surfaced, and every high-confidence call in the primary answer file
shipped a BLANK latency programme -- including LCL1 cells carrying 1,140 latency
UMI, which are unambiguously latency III.

Nothing failed. No test broke. The field was simply always empty, which reads
exactly like "this cell has no programme" rather than "this code is broken".

A static check catches the whole class in milliseconds, where a behavioural test
would have to reach the inside of a 2,800-line function to see it.
"""
from __future__ import annotations

import ast
import builtins
import pathlib

import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src" / "rebveal"

#: Injected by the interpreter rather than assigned in source.
IMPLICIT = {"__file__", "__name__", "__doc__", "__package__", "__spec__",
            "__loader__", "__builtins__", "__path__", "__annotations__"}


def defined_names(tree: ast.AST) -> set[str]:
    """Every name this module binds, by any means."""
    out: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and isinstance(node.ctx, (ast.Store, ast.Del)):
            out.add(node.id)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.add(node.name)
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            for alias in node.names:
                out.add((alias.asname or alias.name).split(".")[0])
        elif isinstance(node, ast.arg):
            out.add(node.arg)
        elif isinstance(node, ast.ExceptHandler) and node.name:
            out.add(node.name)
        elif isinstance(node, ast.Global):
            out.update(node.names)
        elif isinstance(node, ast.Nonlocal):
            out.update(node.names)
        elif isinstance(node, (ast.comprehension,)):
            for sub in ast.walk(node.target):
                if isinstance(sub, ast.Name):
                    out.add(sub.id)
    return out


def loaded_names(tree: ast.AST) -> dict[str, int]:
    out: dict[str, int] = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load):
            out.setdefault(node.id, node.lineno)
    return out


MODULES = sorted(SRC.rglob("*.py"))


@pytest.mark.parametrize("path", MODULES, ids=lambda p: p.name)
def test_module_defines_every_name_it_uses(path: pathlib.Path) -> None:
    tree = ast.parse(path.read_text())
    unknown = {
        name: line for name, line in loaded_names(tree).items()
        if name not in defined_names(tree)
        and not hasattr(builtins, name)
        and name not in IMPLICIT
    }
    assert not unknown, (
        f"{path.name} references names it never defines: "
        + ", ".join(f"{n} (line {l})" for n, l in sorted(unknown.items(),
                                                         key=lambda kv: kv[1]))
    )


def test_no_dir_based_existence_guards() -> None:
    """`x if 'x' in dir() else default` hides the NameError it pretends to guard.

    Bare `dir()` reflects the LOCAL scope only, so the guard silently returns
    the default for anything defined elsewhere -- and returns the default
    forever for anything defined nowhere. Either way the failure is invisible.
    """
    offenders = []
    for path in MODULES:
        for i, line in enumerate(path.read_text().splitlines(), start=1):
            stripped = line.strip()
            if stripped.startswith("#"):
                continue
            if "in dir()" in stripped or "in locals()" in stripped:
                offenders.append(f"{path.name}:{i}: {stripped[:90]}")
    assert not offenders, (
        "existence checks via dir()/locals() found:\n  " + "\n  ".join(offenders))
