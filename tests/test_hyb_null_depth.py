"""The hyb counting tier must hold a deep cell to a deeper null.

THE FAILURE THIS PREVENTS
-------------------------
`call_counts_over_null` takes an optional `ncount` and its own docstring says
what happens without it: "When ``ncount`` is None the null is a flat Poisson
rate for every cell." `_capture_counts`' module docstring names that exact
configuration as the historical TWIST failure mode -- "a naive count threshold
flags high-depth non-B cells that merely carry more ambient molecules."

`_run._capture_call(sample, bam_path, cell_barcodes, fdr)` had no `ncount`
parameter and passed none, so every production hyb run called cells against a
flat null. `capture_call_sample` had accepted and documented `ncount` the whole
time; only the orchestrator failed to supply it.

The depth was never missing. `_run` reads `cell_barcodes` from
`<cellranger_dir>/filtered_feature_bc_matrix`, and that same matrix carries each
cell's total UMI. It was one directory away and nothing read it.

This is the same bug, one argument over, as the one `_capture_call`'s own
docstring was written to commemorate: the low-complexity mask "previously
existed but was never actually applied on this path -- `mask_bed` defaulted to
`None`/unmasked because nothing here passed it."

SECOND DEFECT: mu0 IS NOT THE PER-DROPLET AMBIENT RATE
------------------------------------------------------
`empty_umi` is built from `count_unique_ebv_umis`, which only returns barcodes
present in the EBV BAM. So `mean(empty_umi)` averages over ambient droplets that
ALREADY CARRY at least one EBV molecule, making mu0 >= 1 structurally against a
true per-droplet rate orders of magnitude lower. Worse, the inflation scales
with each library's EBV load, so two libraries are not called at the same
stringency -- which is exactly the cross-library comparison the assay exists to
make. The denominator must be the number of ambient droplets, not the number of
EBV-bearing ones.
"""

from __future__ import annotations

import gzip
import logging

import pytest

from rebveal._capture_counts import call_counts_over_null


class TestDepthScaledNull:
    """A cell must not be called merely for being deep."""

    def test_flat_null_calls_the_deep_ambient_cell(self):
        """Baseline: this is the defect, and it must stay reproducible.

        `deep` carries 10 EBV UMI because it is 10x deeper than everything
        else, not because it is infected. Against a flat null it looks enriched.
        """
        cell_umi = {f"c{i}": 1 for i in range(200)}
        cell_umi["deep"] = 10
        empty = [1] * 400
        out = call_counts_over_null(cell_umi, empty, ncount=None, fdr=0.01)
        assert "deep" in out, "flat-null behaviour changed; this test is stale"

    def test_depth_scaled_null_does_not_call_it(self):
        """With depth supplied, the same cell is held to a 10x higher null."""
        cell_umi = {f"c{i}": 1 for i in range(200)}
        cell_umi["deep"] = 10
        empty = [1] * 400
        ncount = {f"c{i}": 1_000 for i in range(200)}
        ncount["deep"] = 10_000
        out = call_counts_over_null(cell_umi, empty, ncount=ncount, fdr=0.01)
        assert "deep" not in out, (
            "a cell carrying exactly its depth-proportional share of ambient "
            "was still called; the depth term is not being applied")

    def test_a_genuinely_enriched_deep_cell_survives_the_depth_term(self):
        """The fix must not simply delete deep cells.

        `hot` is 10x deep like `deep`, but carries 200 UMI where depth alone
        predicts 10. It must still be called.
        """
        cell_umi = {f"c{i}": 1 for i in range(200)}
        cell_umi["deep"] = 10
        cell_umi["hot"] = 200
        empty = [1] * 400
        ncount = {f"c{i}": 1_000 for i in range(200)}
        ncount["deep"] = 10_000
        ncount["hot"] = 10_000
        out = call_counts_over_null(cell_umi, empty, ncount=ncount, fdr=0.01)
        assert "hot" in out and "deep" not in out


class TestAmbientRateDenominator:
    """mu0 must be per DROPLET, not per EBV-BEARING droplet."""

    def test_denominator_is_the_droplet_count_when_supplied(self):
        """20 EBV-bearing droplets out of 20,000 is a rate of 0.001, not 1.0."""
        cell_umi = {"a": 3}
        empty = [1] * 20                      # only the EBV-bearing ones
        flat = call_counts_over_null(cell_umi, empty, fdr=0.01)
        scaled = call_counts_over_null(cell_umi, empty, fdr=0.01,
                                       n_empty_droplets=20_000)
        assert not flat, "3 UMI against mu0=1.0 should not clear FDR 0.01"
        assert "a" in scaled, (
            "3 UMI against a true ambient rate of 0.001/droplet must be called; "
            "the droplet denominator is being ignored")

    def test_missing_denominator_warns_loudly(self, caplog):
        """Silence here is what made two libraries incomparable."""
        with caplog.at_level(logging.WARNING):
            call_counts_over_null({"a": 3}, [1] * 20, fdr=0.01)
        assert any("droplet" in r.message.lower() for r in caplog.records), (
            "computing mu0 over EBV-bearing droplets only must say so; "
            "the inflation scales with library EBV load and silently breaks "
            "cross-library comparison")

    def test_denominator_below_the_observed_count_is_refused(self):
        """More EBV-bearing droplets than droplets is a caller bug, not data."""
        with pytest.raises(ValueError, match="n_empty_droplets"):
            call_counts_over_null({"a": 3}, [1] * 20, n_empty_droplets=5)


class TestRunWiresDepthThrough:
    """The orchestrator must actually supply what the callee accepts."""

    def test_capture_call_forwards_ncount(self, monkeypatch):
        seen = {}

        def _spy(sample, bam_path, cell_barcodes, **kw):
            seen.update(kw)
            return ({}, {})

        import rebveal._capture_mode as cm
        monkeypatch.setattr(cm, "capture_call_sample", _spy)
        from rebveal._run import _capture_call
        _capture_call("S", "b.bam", {"AAA"}, 0.01, ncount={"AAA": 1234})
        assert seen.get("ncount") == {"AAA": 1234}, (
            "_capture_call dropped ncount on the floor, which is the defect")

    def test_read_cell_ncount_matches_read_cell_barcodes_normalisation(self, tmp_path):
        """Depth keyed on suffixed barcodes would never join the BAM's CB tags.

        Returning a raw whitelist was already "a silent, total failure of the
        hyb path" once (see `read_cell_barcodes`). Depth must normalise identically.
        """
        d = tmp_path / "filtered_feature_bc_matrix"
        d.mkdir()
        with gzip.open(d / "barcodes.tsv.gz", "wt") as f:
            f.write("AAACCCAAGAAACACT-1\nAAACCCAAGAAACCAT-1\n")
        with gzip.open(d / "features.tsv.gz", "wt") as f:
            f.write("ENSG1\tG1\tGene Expression\nENSG2\tG2\tGene Expression\n")
        with gzip.open(d / "matrix.mtx.gz", "wt") as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n")
            f.write("2 2 3\n1 1 5\n2 1 7\n1 2 11\n")

        from rebveal._capture_mode import read_cell_barcodes, read_cell_ncount
        bcs = read_cell_barcodes(str(d))
        nc = read_cell_ncount(str(d))
        assert set(nc) == bcs, "ncount keys must match the whitelist exactly"
        assert nc["AAACCCAAGAAACACT"] == 12 and nc["AAACCCAAGAAACCAT"] == 11


class TestTheWiringIsActuallyImported:
    """A monkeypatched test cannot see a missing import.

    Every test above passed while `_run`'s hyb function called
    `read_cell_ncount` without importing it -- they patch
    `capture_call_sample`, so the real call site never ran and the NameError
    never fired. In production it would have raised on the first sample, after
    the align stage, i.e. after the expensive part.
    """

    def test_every_capture_mode_name_used_by_the_hyb_path_is_imported(self):
        import ast
        import inspect

        import rebveal._run as run_mod
        import rebveal._capture_mode as cm

        src = inspect.getsource(run_mod)
        tree = ast.parse(src)

        imported = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.ImportFrom) and node.module == "rebveal._capture_mode":
                imported |= {a.asname or a.name for a in node.names}

        # only names DEFINED in _capture_mode -- dir() also lists everything
        # the module itself imported (csv, gzip, Dict, ...), which _run imports
        # from their real homes.
        public = {n for n in dir(cm)
                  if not n.startswith("_")
                  and getattr(getattr(cm, n), "__module__", None) == cm.__name__}
        used = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)}
        # names that live in _capture_mode, are referenced in _run, and are not
        # defined locally there
        local = {n.name for n in ast.walk(tree)
                 if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))}
        need = (used & public) - local - {"os", "json", "logger"}

        missing = sorted(need - imported)
        assert not missing, (
            f"_run references {missing} from rebveal._capture_mode without "
            f"importing them; the hyb path would NameError at runtime")
