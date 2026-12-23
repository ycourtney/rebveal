"""`rebveal align` must emit the STAR flags the lab's Gate-1 template emits.

WHY THIS FILE EXISTS
--------------------
Two alignment paths exist for the same FASTQs:

  1. `TEMPLATE_realign.sbatch` -- the substrate of record, validated by
     a flag-checking script (Gate 1) before every cohort submission.
  2. `rebveal align` -- the one-command path, whose STAR flags are hardcoded in
     `cli.py` and which Gate 1 structurally cannot inspect, because the flags
     never appear in the job script it greps.

They disagreed, so the same reads produced different numbers depending on which
path ran, and only one of the two passed the project's own substrate rules:

    flag                    template (validated)        rebveal (was)
    soloUMIdedup            1MM_Directional_UMItools    1MM_CR
    sjdbFileChrStartEnd     ebv_junctions.tab           absent
    outFilterMultimapNmax   20                          50
    outSAMattributes        NH HI AS nM CB UB           CR UR CY UY CB UB NH

Two of these are named in the project's standing orders:

- `1MM_CR` under-collapses at the 99.4% saturation these libraries run at.
- Supplying no junction list while ALSO setting `--alignSJoverhangMin 20` is
  the documented anti-pattern: "raising --alignSJoverhangMin without annotated
  junctions makes you LESS sensitive." rebveal did exactly that, and the
  curated `ebv_junctions.tab` was sitting packaged and unused the whole time.

The junction file has to be resolved from the STAR INDEX's contigs, not the
BAM's -- at align time no BAM exists yet.
"""

from __future__ import annotations

import pytest


def _index(tmp_path, contigs, overhang=149):
    """Minimal STAR index directory: enough for the contig/overhang readers."""
    d = tmp_path / "star_idx"
    d.mkdir()
    (d / "chrName.txt").write_text("".join(f"{c}\n" for c in contigs))
    (d / "SA").write_bytes(b"x")
    (d / "Genome").write_bytes(b"x")
    (d / "genomeParameters.txt").write_text(f"sjdbOverhang\t{overhang}\n")
    return d


RESCUE = ["chr1", "V01555.2", "EBV_DEL", "V01555_TRJUNC"]


class TestJunctionsArePackagedAndResolvable:
    def test_the_curated_junction_file_ships_with_rebveal(self):
        from rebveal._reference_set import BUILDS

        j = BUILDS["rescue"].get("junctions")
        assert j is not None, "rescue build declares no junction file"
        assert j.exists(), f"declared junction file is missing: {j}"

    def test_junctions_resolve_with_the_rest_of_the_set(self):
        from rebveal._reference_set import BUILDS, resolve_reference_set

        rs = resolve_reference_set(BUILDS["rescue"]["contigs"])
        assert rs.junctions is not None
        assert rs.junctions.exists()

    def test_junction_file_names_only_this_builds_contigs(self):
        """A junction list is chrom/start/end. Feeding STAR junctions on a
        contig the index does not have is the same class of error as the
        NC_007605 mask that matched nothing."""
        from rebveal._reference_set import BUILDS, resolve_reference_set

        rs = resolve_reference_set(BUILDS["rescue"]["contigs"])
        named = {l.split("\t")[0] for l in rs.junctions.read_text().splitlines()
                 if l.strip() and not l.startswith("#")}
        stray = named - set(BUILDS["rescue"]["contigs"])
        assert not stray, f"junctions reference contigs outside the build: {stray}"


class TestAlignFlagsMatchTheTemplate:
    """Assert on the actual argv rebveal builds, not on source text."""

    @pytest.fixture
    def cmd(self, tmp_path, monkeypatch, stub_missing_external_tools):
        """Drive the real `align` command and capture the STAR argv."""
        from click.testing import CliRunner

        from rebveal import cli

        captured = {}

        def fake_run(argv, *a, **k):
            if argv and str(argv[0]) == "STAR":
                captured["argv"] = [str(x) for x in argv]

            class R:
                returncode = 0
                stdout = stderr = ""
            return R()

        monkeypatch.setattr(cli.subprocess, "run", fake_run)

        idx = _index(tmp_path, RESCUE)
        r1 = tmp_path / "r1.fq.gz"; r1.write_bytes(b"")
        r2 = tmp_path / "r2.fq.gz"; r2.write_bytes(b"")
        wl = tmp_path / "wl.txt"; wl.write_text("AAAACCCCGGGGTTTT\n")

        res = CliRunner().invoke(cli.align, [
            "--r1", str(r1), "--r2", str(r2), "--star-index", str(idx),
            "--whitelist", str(wl), "--out-dir", str(tmp_path / "out"),
            "--umi-len", "12", "--threads", "2",
        ])
        if "argv" not in captured:
            pytest.fail(
                "STAR was never invoked, so the flags could not be checked. "
                f"exit={res.exit_code} output={res.output[-700:]}")
        return captured["argv"]

    def _val(self, cmd, flag):
        return cmd[cmd.index(flag) + 1] if flag in cmd else None

    def test_umi_dedup_matches_the_template(self, cmd):
        assert self._val(cmd, "--soloUMIdedup") == "1MM_Directional_UMItools"

    def test_curated_junctions_are_passed(self, cmd):
        assert "--sjdbFileChrStartEnd" in cmd, (
            "no junction list passed; with --alignSJoverhangMin 20 also set "
            "this is the documented anti-pattern")

    def test_multimap_cap_matches_the_template(self, cmd):
        assert self._val(cmd, "--outFilterMultimapNmax") == "20"

    def test_cb_ub_still_requested(self, cmd):
        """CB/UB are load-bearing: the caller counts CBxUB molecules."""
        i = cmd.index("--outSAMattributes")
        attrs = []
        for tok in cmd[i + 1:]:
            if tok.startswith("--"):
                break
            attrs.append(tok)
        assert "CB" in attrs and "UB" in attrs

    def test_sorted_by_coordinate_preserved(self, cmd):
        """STARsolo only emits corrected CB/UB on the sorted BAM; Unsorted +
        CB/UB is a fatal STAR parameter error."""
        assert "SortedByCoordinate" in cmd
