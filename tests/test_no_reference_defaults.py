"""STRUCTURAL GUARD: no function may default to a packaged reference.

WHY THIS FILE EXISTS
--------------------
The same defect has now been found SEVEN times, each in a different module,
each fixed individually, each time followed by a claim that the sweep was
complete:

  1. `_build_pickle.DEFAULT_GTF`            -> ebv_nc007605.gtf
  2. `_splice_scan._PACKAGED_GTF/_FASTA`    -> NC_007605
  3. `_lowcomplexity_mask.DEFAULT_LOW...`   -> ebv_nc007605_lowcomplexity.bed
  4. `_capture_splice.DEFAULT_CATALOG_PATH` -> ebv_nc007605_splice_catalog.yaml
  5. `splice.classifier.from_reference()`   -> "NC_007605.1"
  6. `_enriched._PRIMER_DIR`                -> primers/nc007605
  7. `_build_pickle` argparse `--gtf`       -> DEFAULT_GTF

Every one produced PLAUSIBLE WRONG NUMBERS rather than an error, because
NC_007605 and V01555.2 coordinates both resolve -- they simply name different
loci. The measured cost of #7 alone, on one real library: 3,209,357
gene-assigned reads collapsing to 532 UMIs across 83 barcodes.

Patching site N+1 after each discovery is not a fix; it is a queue. This test
walks the package's AST and FAILS if any function signature defaults to a
packaged-reference constant or a hardcoded genome name. A new consumer written
next year cannot reintroduce the class without turning this red.

THE RULE
--------
A reference is chosen from the DATA -- `resolve_reference_set(bam.references)`
or `resolve_gtf_for_bam(bam)` -- or it is passed in explicitly. It is never
defaulted. Where a default is genuinely correct (the hyb/capture path is
deliberately NC_007605 and `assert_hyb_reference` enforces it), it goes in
ALLOWED below with a reason, so the exception is a decision on the record
rather than an oversight.
"""

from __future__ import annotations

import ast
import pathlib

import pytest

SRC = pathlib.Path(__file__).resolve().parents[1] / "src" / "rebveal"

#: Module-level names that point at a packaged reference file or directory.
REFERENCE_CONSTANTS = {
    "DEFAULT_GTF", "RESCUE_GTF", "DEFAULT_CATALOG_PATH",
    "DEFAULT_LOWCOMPLEXITY_BED", "_PACKAGED_GTF", "_PACKAGED_FASTA",
    "_PRIMER_DIR", "EBV_FASTA", "GTF_PATH", "CONTIG_NAME",
    "HYB_FASTA", "HYB_GTF", "HYB_CATALOG", "HYB_CATALOG_SUPPLEMENT",
    "HYB_LOWCOMPLEXITY_BED", "EBV_CONTIG",
}

#: String literals naming a genome build. A default of "NC_007605.1" is the
#: same defect as a default of DEFAULT_GTF, just spelled out.
GENOME_LITERALS = ("NC_007605", "V01555", "ebv_nc007605", "ebv_rescue")

#: (module, function, parameter) -> why this default is deliberately correct.
ALLOWED = {
    ("_capture_mode.py", "call_hyb", "catalog_path"):
        "hyb/TWIST path is deliberately NC_007605; assert_hyb_reference "
        "enforces the index matches before anything is counted.",
    ("_capture_mode.py", "call_hyb", "feature_gtf"):
        "same: the hyb path's reference is fixed by design, not by accident.",
}


def _module_files():
    return sorted(p for p in SRC.rglob("*.py") if "__pycache__" not in str(p))


def _offending_default(node: ast.AST) -> str | None:
    """Return a description if this default value names a packaged reference.

    Walks the WHOLE default expression rather than type-matching its root. The
    root-only version was defeated by any wrapper at all -- `str(SOME_BED)` is
    an ast.Call, `_REF / "x.gtf"` an ast.BinOp, an f-string an ast.JoinedStr,
    `BUILDS["nc007605"]["gtf"]` an ast.Subscript -- so a default could name a
    packaged reference and pass, which is the exact defect this guard exists to
    prevent.
    """
    for sub in ast.walk(node):
        if isinstance(sub, ast.Name) and sub.id in REFERENCE_CONSTANTS:
            return sub.id
        if isinstance(sub, ast.Attribute) and sub.attr in REFERENCE_CONSTANTS:
            return sub.attr
        if isinstance(sub, ast.Constant) and isinstance(sub.value, str):
            for lit in GENOME_LITERALS:
                if lit in sub.value:
                    return repr(sub.value)
    return None


def _defaults_with_names(fn: ast.FunctionDef):
    """Yield (param_name, default_node) for every defaulted parameter."""
    a = fn.args
    positional = a.posonlyargs + a.args
    for arg, default in zip(positional[len(positional) - len(a.defaults):],
                            a.defaults):
        yield arg.arg, default
    for arg, default in zip(a.kwonlyargs, a.kw_defaults):
        if default is not None:
            yield arg.arg, default


def _violations():
    out = []
    for path in _module_files():
        try:
            tree = ast.parse(path.read_text())
        except SyntaxError:                      # pragma: no cover
            continue
        for fn in ast.walk(tree):
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            for param, default in _defaults_with_names(fn):
                what = _offending_default(default)
                if what is None:
                    continue
                if (path.name, fn.name, param) in ALLOWED:
                    continue
                out.append((path.name, fn.name, param, what, fn.lineno))
    return out


class TestNoFunctionDefaultsToAReference:
    def test_no_packaged_reference_is_used_as_a_default(self):
        bad = _violations()
        if bad:
            lines = "\n".join(
                f"    {m}:{ln}  {fn}({p}={what})" for m, fn, p, what, ln in bad)
            pytest.fail(
                "function(s) default to a packaged reference instead of "
                "resolving it from the data:\n" + lines +
                "\n\n  Resolve from the BAM (resolve_reference_set / "
                "resolve_gtf_for_bam) or require the caller to pass it. If a "
                "default is genuinely correct, add it to ALLOWED in this file "
                "with the reason.")

    def test_the_guard_can_actually_detect_a_violation(self):
        """A guard that cannot fail protects nothing."""
        tree = ast.parse("def f(gtf=DEFAULT_GTF): pass")
        fn = tree.body[0]
        found = [(p, _offending_default(d)) for p, d in _defaults_with_names(fn)]
        assert found == [("gtf", "DEFAULT_GTF")]

    def test_the_guard_detects_a_spelled_out_genome_literal(self):
        tree = ast.parse('def f(reference="NC_007605.1"): pass')
        fn = tree.body[0]
        found = [(p, _offending_default(d)) for p, d in _defaults_with_names(fn)]
        assert found == [("reference", "'NC_007605.1'")]

    def test_the_guard_allows_an_honest_none_default(self):
        tree = ast.parse("def f(gtf=None): pass")
        fn = tree.body[0]
        assert all(_offending_default(d) is None
                   for _, d in _defaults_with_names(fn))
