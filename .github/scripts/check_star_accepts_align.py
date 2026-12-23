"""Assert STAR accepts the command `rebveal align` actually builds.

Unit tests mock `subprocess.run` and compare command strings, so they can
(and did) lock in a command STAR rejects outright:

    EXITING because of fatal PARAMETERS error: CB and/or UB attributes in
    --outSAMattributes can only be output in the sorted BAM file.

STAR validates its parameter set before it loads the genome, so pointing
`--genomeDir` at a nonexistent path exercises parameter checking without
building an index. A PARAMETERS error means we are broken; a genome error
means the parameters were accepted.

Both capture modes are checked: `hyb` rewrites the filter flags in place via
`_apply_star_overrides`, which is exactly the kind of composition that can
produce a self-contradictory command.
"""
from __future__ import annotations

import gzip
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

from click.testing import CliRunner

from rebveal import cli

PARAM_ERROR = "fatal PARAMETERS error"


def _write_inputs(tmp: Path) -> None:
    for name, seq in (("r1.fq.gz", "A" * 28), ("r2.fq.gz", "A" * 90)):
        with gzip.open(tmp / name, "wt") as fh:
            fh.write(f"@r\n{seq}\n+\n{'I' * len(seq)}\n")
    (tmp / "idx").mkdir(exist_ok=True)
    (tmp / "wl.txt").write_text("AAAACCCCGGGGTTTT\n")


def build_star_cmd(tmp: Path, capture_mode: str) -> list:
    """Capture the STAR argv `rebveal align` constructs, without running it."""
    captured = {}
    real_run = subprocess.run

    def fake_run(cmd, **kwargs):
        if cmd and cmd[0] == "STAR":
            captured["cmd"] = list(cmd)
            raise SystemExit(0)
        return subprocess.CompletedProcess(cmd, 0, stdout=b"")

    cli.subprocess.run = fake_run
    try:
        result = CliRunner().invoke(cli.main, [
            "align",
            "--r1", str(tmp / "r1.fq.gz"),
            "--r2", str(tmp / "r2.fq.gz"),
            "--star-index", str(tmp / "idx"),
            "--whitelist", str(tmp / "wl.txt"),
            "--out-dir", str(tmp / f"out_{capture_mode}"),
            "--umi-len", "12",
            "--capture-mode", capture_mode,
        ])
    finally:
        cli.subprocess.run = real_run

    if "cmd" not in captured:
        sys.exit(
            f"[{capture_mode}] align never invoked STAR "
            f"(exit={result.exit_code})\n{result.output}"
        )
    return captured["cmd"]


#: Counter giving every STAR invocation its own --outTmpDir.
_RUN = itertools.count()

#: STAR aborts if --outTmpDir already exists, and it performs that check
#: BEFORE parameter validation. Every invocation here shares one process (so
#: one PID, so one `star_rebveal_<pid>` path from cli.py), and rebveal's own
#: `rm -rf` of that path is itself a `subprocess.run` that the capture stub
#: swallows. Reusing the path therefore makes STAR fail on the temp directory
#: and never reach the parameter check -- which would silently turn this gate
#: into a no-op. The negative control below is what exposed that.
def _star_rejects(cmd: list, tmp: Path) -> tuple:
    """Run `cmd` with a bogus genome; return (rejected_on_parameters, output)."""
    cmd = list(cmd)
    cmd[cmd.index("--genomeDir") + 1] = str(tmp / "no_such_genome")
    fresh_tmp = tmp / f"startmp_{next(_RUN)}"  # must NOT exist
    if "--outTmpDir" in cmd:
        cmd[cmd.index("--outTmpDir") + 1] = str(fresh_tmp)
    else:
        cmd += ["--outTmpDir", str(fresh_tmp)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    out = (proc.stdout or "") + (proc.stderr or "")
    if "could not make temporary directory" in out:
        sys.exit(
            "gate is broken: STAR aborted on --outTmpDir before it validated "
            f"parameters, so nothing was actually checked.\n{out.strip()[:600]}"
        )
    return PARAM_ERROR in out, out


def main() -> None:
    failures = []
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        _write_inputs(tmp)

        for mode in ("standard", "hyb"):
            rejected, out = _star_rejects(build_star_cmd(tmp, mode), tmp)
            if rejected:
                failures.append(
                    f"[{mode}] STAR REJECTED the parameter set:\n{out.strip()[:900]}"
                )
            else:
                print(f"[{mode}] STAR accepted the parameter set "
                      f"(failed later on the genome, as expected)")

        # NEGATIVE CONTROL. A gate that cannot fail is worthless -- and this
        # repo has now shipped three verifications that could not fail
        # (a stubbed subprocess, unit tests asserting the broken command, and
        # `echo DONE` after a fatal error). Reintroduce the exact historical
        # defect and require STAR to reject it. If STAR accepts this, the
        # detector above proves nothing and CI must go red.
        broken = build_star_cmd(tmp, "standard")
        i = broken.index("--outSAMtype")
        broken[i + 1 : i + 3] = ["BAM", "Unsorted"]
        rejected, out = _star_rejects(broken, tmp)
        if rejected:
            print("[negative-control] STAR correctly rejects Unsorted + CB/UB "
                  "-- this gate can detect the original defect")
        else:
            failures.append(
                "[negative-control] STAR ACCEPTED `--outSAMtype BAM Unsorted` "
                "alongside CB/UB in --outSAMattributes. That combination is "
                "supposed to be fatal, so this gate is no longer detecting "
                "anything. Do not trust the checks above.\n"
                f"{out.strip()[:900]}"
            )

    if failures:
        print("\n".join(failures))
        sys.exit(1)
    print("OK: STAR accepts the align commands rebveal builds, "
          "and the gate still detects the known-bad command")


if __name__ == "__main__":
    main()
