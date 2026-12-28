"""Command-line interface for rebveal."""
from __future__ import annotations

import logging
import math
import os
import platform
import shutil
import subprocess
import sys
from collections.abc import Iterable
from pathlib import Path

import click

from rebveal._build_pickle import DEFAULT_EBV_CONTIGS
from rebveal._resources import auto_bam_sort_ram, auto_threads, check_tool
from rebveal._run import LIBRARY_PREPS
from rebveal._version import __version__

# Paths to bundled scripts
_PKG_DIR = Path(__file__).parent
_CALL_SCRIPT = _PKG_DIR / "_call_internal.py"

# Canonical EBV reference contig:
# every bundled GTF/splice-catalog/primer-panel targets this contig name.
# Kept for back-compat; the EBV contig set is `DEFAULT_EBV_CONTIGS`, because
# the corrected `star_RESCUE` substrate uses V01555.2 / EBV_DEL /
# V01555_TRJUNC and pinning to one string silently drops every read.
_EBV_CONTIG = DEFAULT_EBV_CONTIGS[0]

# --------------------------------------------------------------------------- #
# STARsolo non-negotiables for the corrected substrate
#
# Both of these were previously hardcoded (or absent) with no override, and
# both silently corrupt the thing rebveal exists to measure.
# --------------------------------------------------------------------------- #

#: `--soloStrand`. BART genes (RPMS1, A73, BARF0) are EXACT antisense overlaps
#: of BALF3/4/5 at 153-161 kb. Under `Unstranded`, every BART read is also
#: credited to the lytic ORF it overlaps -- latency read out as lytic. The
#: corrected substrate (`star_RESCUE`) runs `Reverse`; so does this now.
DEFAULT_SOLO_STRAND: str = "Reverse"

#: `--soloMultiMappers`. Was never passed at all, so STARsolo used its default
#: (`Unique`) and dropped every multimapping read without CB/UB. W-repeat and
#: EBNA-LP reads carry `NH:i:11` -- they multimap across the 11 BamHI-W repeat
#: copies by construction -- so the entire EBNA-LP locus read as a clean zero.
DEFAULT_SOLO_MULTIMAPPERS: tuple = ("Unique", "EM")

#: `--sjdbOverhang` for `build-index`. STAR's guidance is `read_length - 1`;
#: the corrected runs in this project use 150 bp reads, hence 149. The old
#: default of 90 silently produced an index whose annotated junctions are
#: shorter than the reads crossing them.
DEFAULT_SJDB_OVERHANG: int = 149


def _index_sjdb_overhang(star_index: str | Path) -> int | None:
    """Read `sjdbOverhang` out of a STAR index's `genomeParameters.txt`.

    Returns `None` when the file is absent or the key is unreadable -- callers
    treat that as "cannot verify", never as "matches".
    """
    params = Path(star_index) / "genomeParameters.txt"
    if not params.is_file():
        return None
    try:
        for line in params.read_text().splitlines():
            parts = line.split()
            if len(parts) >= 2 and parts[0] == "sjdbOverhang":
                return int(parts[1])
    except (OSError, ValueError):
        return None
    return None


#: gzip magic number. Detection is by content, not by file name, so a gzipped
#: FASTQ called `reads.fq` and a plain one called `reads.fq.gz` both work.
_GZIP_MAGIC = b"\x1f\x8b"


def _is_gzipped(path: str | Path) -> bool:
    """True iff `path` starts with the gzip magic number.

    Raises:
        OSError: if the file cannot be opened.
    """
    with open(path, "rb") as fh:
        return fh.read(2) == _GZIP_MAGIC


def _open_fastq_text(path: str | Path):
    """Open a FASTQ for text reading, gzipped or plain."""
    import gzip as gz
    return gz.open(path, "rt") if _is_gzipped(path) else open(path, "rt")


def _first_read_length(fastq: str | Path) -> int | None:
    """Length of the first record's sequence in a FASTQ (gzipped or plain), or None."""
    try:
        with _open_fastq_text(fastq) as f:
            next(f)
            return len(next(f).strip())
    except (OSError, StopIteration, EOFError, UnicodeDecodeError):
        return None


def _read_files_command(*fastqs: str | Path) -> list[str]:
    """STAR `--readFilesCommand ...` tokens for these inputs, or `[]`.

    STAR applies ONE decompressor to every file in `--readFilesIn`, so the
    inputs have to agree. Gzipped inputs get `gzip -dc`, as two argv tokens
    (STAR joins the tokens into the command it runs per file). `zcat` is not
    used: on macOS/BSD it only understands `.Z` and fails on `.gz` with
    "zcat: can't stat: reads.fq.gz.Z". Plain inputs get no flag at all, which
    is STAR's own default of reading the files directly.

    Raises:
        click.ClickException: if some inputs are gzipped and others are not,
            or an input cannot be read.
    """
    try:
        gz_flags = {str(p): _is_gzipped(p) for p in fastqs}
    except OSError as exc:
        raise click.ClickException(f"cannot read FASTQ: {exc}") from exc
    if all(gz_flags.values()):
        if shutil.which("gzip") is None:
            raise click.ClickException(
                "the FASTQs are gzipped but `gzip` is not on PATH, and STAR "
                "needs it to read them. Install gzip, or decompress the FASTQs."
            )
        return ["--readFilesCommand", "gzip", "-dc"]
    if not any(gz_flags.values()):
        return []
    detail = ", ".join(f"{p} ({'gzipped' if z else 'plain'})"
                       for p, z in gz_flags.items())
    raise click.ClickException(
        "STAR reads every --readFilesIn file through one decompressor, so the "
        f"barcode and cDNA FASTQs must both be gzipped or both be plain: {detail}."
    )


#: Appended to a STAR failure that matches `_star_failure_hint`.
ARM64_STAR_HINT: str = (
    "the Homebrew arm64 STAR build cannot load annotated indexes; use an "
    "x86_64 STAR, see docs/install.md")


def _star_failure_hint(star_log: str | Path | None) -> str:
    """One-line hint for a known STAR failure, or "" when none applies.

    A native arm64 STAR on macOS passes every check that it exists and runs,
    then stops at genome load unable to open `geneInfo.tab`, with an exit
    status that says nothing about the cause.

    Args:
        star_log: The failed run's `Log.out`, where STAR records why it exited.

    Returns:
        `ARM64_STAR_HINT` on Apple Silicon when the log names `geneInfo.tab`.
    """
    if star_log is None:
        return ""
    if platform.system() != "Darwin" or platform.machine() != "arm64":
        return ""
    try:
        text = Path(star_log).read_text(errors="replace")
    except OSError:
        return ""
    return ARM64_STAR_HINT if "geneInfo.tab" in text else ""


class _RunLogHandler(logging.Handler):
    """Print rebveal's log records on stderr in the style of `rebveal run`."""

    def emit(self, record: logging.LogRecord) -> None:
        try:
            level = "" if record.levelno < logging.WARNING else f"{record.levelname}: "
            click.echo(f"[rebveal run] {level}{record.getMessage()}", err=True)
        except Exception:                                   # noqa: BLE001
            self.handleError(record)


def _enable_run_logging() -> None:
    """Make rebveal's INFO lines visible during `rebveal run`.

    With no handler configured, Python prints WARNING and above and drops
    INFO, so progress lines such as "reusing existing output" never reach the
    user. Does nothing when the embedding application (or a test harness) has
    already configured logging, so each record is still printed once.
    """
    package_logger = logging.getLogger("rebveal")
    if package_logger.handlers or logging.getLogger().handlers:
        return
    package_logger.addHandler(_RunLogHandler())
    if package_logger.level == logging.NOTSET:
        package_logger.setLevel(logging.INFO)


def _run_checked(cmd: list[str], what: str,
                 star_log: str | Path | None = None) -> None:
    """Run `cmd`, converting failure into ONE clear line, not two tracebacks.

    `subprocess.run(check=True)` raises `CalledProcessError`; when that
    propagates out of a click command it prints the subprocess's own traceback
    followed by this process's, ~40 lines for what is usually a one-character
    config typo. `click.ClickException` prints `Error: <message>` and exits 1.

    Args:
        cmd: The command line to run.
        what: Name of the step, for the error message.
        star_log: For a STAR command, its `Log.out`; read only on failure, to
            add a hint for a known cause (see `_star_failure_hint`).
    """
    exe = cmd[0]
    if os.path.sep not in exe and shutil.which(exe) is None:
        raise click.ClickException(
            f"{what}: required executable {exe!r} is not on PATH."
        )
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as exc:
        hint = _star_failure_hint(star_log)
        raise click.ClickException(
            f"{what} failed (exit {exc.returncode}). Command: {' '.join(map(str, cmd))}"
            + (f"\nHint: {hint}" if hint else "")
        ) from None


def _nonempty(path: str | Path) -> bool:
    """True iff `path` exists and is a non-empty file (or a non-empty dir)."""
    p = Path(path)
    if p.is_dir():
        return any(f.is_file() and f.stat().st_size > 0 for f in p.rglob("*"))
    return p.is_file() and p.stat().st_size > 0

# Default ("honest") STARsolo match/score/splice filters for `align`. Uses an
# ABSOLUTE match-length floor (`outFilterMatchNmin`) instead of a read-length
# ratio, plus real splice-overhang requirements -- appropriate now that reads
# align against a COMBINED host+EBV index (Task 1.1) where host and EBV
# alignments must be judged by the same honest yardstick, not a filter tuned
# for an EBV-only index.
_HONEST_STAR_FILTERS: dict[str, str] = {
    "--outFilterScoreMinOverLread": "0",
    "--outFilterMatchNmin": "40",
    "--alignSJoverhangMin": "20",
    "--alignSJDBoverhangMin": "20",
}
# Legacy permissive filters (the values `align` used before this task), kept
# behind `--legacy-filters` rather than deleted.
_LEGACY_STAR_FILTERS: dict[str, str] = {
    "--outFilterScoreMinOverLread": "0.1",
    "--outFilterMatchNminOverLread": "0.1",
    "--outFilterScoreMin": "0",
}


def _fasta_seq_length(path: str | Path) -> int:
    """Total bp across all sequences in a (possibly multi-contig) FASTA file."""
    length = 0
    with open(path) as f:
        for line in f:
            if not line.startswith(">"):
                length += len(line.strip())
    return length


def _genome_sa_index_nbases(genome_length: int) -> int:
    """STAR's recommended `--genomeSAindexNbases` for a genome this size.

    STAR's own genomeGenerate guidance: for small genomes, use
    `min(14, log2(genomeLength) / 2 - 1)` rounded down. The default of 14
    assumes a mammalian-scale genome; a viral-only EBV index (~172 kb) needs
    ~7, while a combined host+EBV index (~3 Gb) recovers the standard 14.
    Always computed from the actual genome, never hardcoded.
    """
    return min(14, math.floor(math.log2(genome_length) / 2 - 1))


def _concat_text_files(paths: list[str | Path], out_path: str | Path) -> None:
    """Concatenate `paths` into `out_path`, one guaranteed newline between."""
    with open(out_path, "w") as out_f:
        for p in paths:
            with open(p) as in_f:
                data = in_f.read()
            out_f.write(data)
            if not data.endswith("\n"):
                out_f.write("\n")


def _resolve_index_junctions(star_index: str | Path) -> Path | None:
    """Curated `--sjdbFileChrStartEnd` list matching a STAR index's contigs.

    Resolution is from the INDEX, not a BAM: at align time no BAM exists. Reads
    `chrName.txt` and asks the build registry which junction file belongs to
    those contigs, so the junctions can never come from a different genome than
    the reads are being aligned to.

    Returns None (caller warns) when the contigs match no packaged build or the
    matching build ships no junction list -- a missing junction file should
    degrade sensitivity with a warning, not abort an alignment.
    """
    names_file = Path(star_index) / "chrName.txt"
    try:
        contigs = [c for c in names_file.read_text().split() if c]
    except OSError:
        return None
    if not contigs:
        return None
    try:
        from rebveal._reference_set import resolve_reference_set
        return resolve_reference_set(contigs).junctions
    except ValueError:
        return None


def _index_ebv_junction_count(star_index: str | Path,
                              contigs: Iterable[str] | None = None) -> int:
    """Annotated junctions on EBV contigs already baked into a STAR index.

    STAR writes every junction it inserted at `genomeGenerate` (from
    `--sjdbGTFfile` or `--sjdbFileChrStartEnd`) to `sjdbList.out.tab` in the
    index directory, one `chr start end strand` row each.

    Args:
        star_index: STAR genome directory.
        contigs: EBV contig names to count (`align --ebv-contig`). Defaults to
            the packaged allowlist.

    Returns:
        The number of rows whose contig is one of `contigs`; 0 when the table
        is missing or unreadable.
    """
    table = Path(star_index) / "sjdbList.out.tab"
    try:
        rows = table.read_text().splitlines()
    except OSError:
        return 0
    ebv = set(contigs) if contigs else set(DEFAULT_EBV_CONTIGS)
    return sum(1 for row in rows if row.split("\t", 1)[0] in ebv)


def _apply_star_overrides(cmd: list[str], overrides: dict[str, str]) -> list[str]:
    """Return a copy of a STAR arg list with `overrides` applied.

    Each override flag already present in `cmd` has its single value replaced
    in place; any flag not present is appended. Single-value STAR flags only
    (which is all `HYB_STAR_OVERRIDES` needs).
    """
    out = list(cmd)
    for flag, value in overrides.items():
        if flag in out:
            i = out.index(flag)
            out[i + 1] = value
        else:
            out += [flag, value]
    return out


@click.group()
@click.version_option(version=__version__, prog_name="rebveal")
def main() -> None:
    """rebveal: robust EBV enrichment and latency calling in single-cell RNA-seq.

    A statistical framework for calling EBV-infected cells in droplet-based
    scRNA-seq data with ambient-contamination correction and FDR control.
    """


@main.command()
@click.argument("sample")
@click.option("--r1", required=True, type=click.Path(exists=True),
              help="Raw R1 FASTQ, straight from the sequencer (5' 10x: "
                   "[16 CB][UMI: 10bp v2 / 12bp v3][13bp TSO][cDNA]; "
                   "offsets follow --cb-len/--umi-len)")
@click.option("--r2", required=True, type=click.Path(exists=True),
              help="Raw R2 FASTQ (cDNA in its entirety in 5' 10x chemistry)")
@click.option("--out-dir", required=True, type=click.Path(),
              help="Output directory for the barcode + cDNA FASTQs")
@click.option("--umi-len", type=int, default=None,
              help="UMI length in bp: 10 for 10x 5' v2, 12 for 10x 5' v3. "
                   "Determines where the TSO and cDNA start on R1 (the CB "
                   "is always 16bp; only the UMI length -- and thus this "
                   "offset -- differs by chemistry). Defaults to 12 (v3) "
                   "when unset.")
@click.option("--cb-len", type=int, default=16, help="Cell barcode length (default: 16)")
@click.option("--r1-cdna", "r1_cdna", type=click.Choice(["auto", "on", "off"]),
              default="auto", show_default=True, metavar="MODE",
              help="auto, on or off. Recover cDNA from R1 past the barcode+TSO. 'auto' reads "
                   "the layout off R1 itself and skips a 10x 3' library, whose "
                   "R1 carries the poly(dT) primer there instead of cDNA. A "
                   "28bp R1 has nothing to recover under any setting.")
@click.option("--threads", type=int, default=4,
              help="Worker threads for pigz-backed de/compression of the "
                   "raw R1/R2 inputs and barcode/cDNA outputs (default: 4). "
                   "Only affects I/O parallelism -- extraction logic and "
                   "output order are unchanged regardless of this value. "
                   "Ignored (falls back to single-threaded gzip) if `pigz` "
                   "is not on PATH.")
def extract(sample: str, r1: str, r2: str, out_dir: str, umi_len: int | None, cb_len: int,
            r1_cdna: str, threads: int) -> None:
    """Extract barcode + cDNA FASTQs from raw 5' 10x R1/R2 FASTQs.

    Reads ALL read pairs directly from the sequencer's raw R1/R2 FASTQs
    (not just CellRanger-unmapped reads, and not from a CellRanger BAM at
    all -- a CellRanger BAM never stores R1's cDNA, only CR/UR tags plus
    R2, so recovering R1's cDNA requires the original raw FASTQs).

    R1's fixed 5' 10x layout is [1-16 CB][17-{16+umi_len} UMI][next 13bp
    TSO][remainder cDNA] -- 12bp UMI (v3, default) puts the TSO at 29-41
    and cDNA at base 42; 10bp UMI (v2) puts the TSO at 27-39 and cDNA at
    base 40. Each read pair emits a barcode record (R1's first
    ``cb_len + umi_len`` bp) paired with R2 as one cDNA record, and --
    when R1 is long enough -- a SECOND barcode+cDNA record pair carrying
    R1's cDNA (TSO stripped). Both cDNA records for a read share its
    CB+UMI, and the barcode FASTQ emits that barcode twice so the barcode
    and cDNA FASTQs stay strictly 1:1 by record position, which is what
    STARsolo's CB_UMI_Simple mode requires. Pass the SAME --umi-len to
    `rebveal align` (or set
    `umi_len` in a `rebveal run` study.yaml), since STARsolo's
    --soloUMIlen must match what this command actually emitted.
    """
    from rebveal._extract import THREE_PRIME, detect_r1_layout, extract_reads

    layout = detect_r1_layout(r1, cb_len=cb_len)
    click.echo(f"[rebveal extract] R1 layout: {layout.kind} "
               f"({layout.confidence:.0%} of {layout.n_sampled} reads sampled)")
    if umi_len is None:
        # v3 default (prior behavior) unless R1 itself pins the UMI length.
        umi_len = layout.umi_len or 12
    mine_r1 = r1_cdna == "on" or (r1_cdna == "auto" and layout.kind != THREE_PRIME)
    if layout.kind == THREE_PRIME:
        click.secho(
            "[rebveal extract] R1 looks like 10x 3' chemistry (poly(dT) after "
            "the UMI). " + (
                "--r1-cdna on: mining it anyway, as told; those records are "
                "primer, not cDNA." if mine_r1 else
                "Not mining R1 for cDNA; R2 only. Align this library with "
                "--solo-strand Forward."),
            fg="yellow")

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    out_r1 = out_path / f"{sample}_R1.fq.gz"
    out_cdna = out_path / f"{sample}_cdna.fq.gz"

    click.echo(f"[rebveal extract] Sample: {sample}")
    click.echo(f"[rebveal extract] Raw R1: {r1}")
    click.echo(f"[rebveal extract] Raw R2: {r2}")
    click.echo(f"[rebveal extract] Barcode out: {out_r1}")
    click.echo(f"[rebveal extract] cDNA out: {out_cdna}")
    click.echo(f"[rebveal extract] cb_len={cb_len} umi_len={umi_len} threads={threads}")

    stats = extract_reads(r1, r2, out_r1, out_cdna, cb_len=cb_len, umi_len=umi_len,
                          threads=threads, mine_r1=mine_r1)
    click.echo(
        f"[rebveal extract] {stats['n_reads']} read pairs; "
        f"{stats['n_r1_cdna_recovered']} R1-cDNA records recovered "
        f"({stats['n_tso_mismatch']} with a TSO mismatch, still extracted "
        "at the fixed offset)"
    )
    # Never print a success banner over an empty result. Zero read pairs means
    # empty or unreadable input FASTQs; the downstream STARsolo run would
    # otherwise "succeed" on nothing.
    if stats["n_reads"] == 0:
        raise click.ClickException(
            f"extract read ZERO read pairs from {r1} / {r2}. "
            "Check that these are the sequencer's raw (non-empty) FASTQs."
        )
    for produced in (out_r1, out_cdna):
        if not _nonempty(produced):
            raise click.ClickException(
                f"extract wrote no content to {produced} despite reading "
                f"{stats['n_reads']} read pairs."
            )
    click.secho(f"[rebveal extract] Done. Wrote {out_r1} and {out_cdna}", fg="green")


@main.command()
@click.option("--r1", required=True, type=click.Path(exists=True), help="R1 FASTQ (barcode+UMI)")
@click.option("--r2", required=True, type=click.Path(exists=True), help="R2 FASTQ (cDNA)")
@click.option("--star-index", "star_index", required=True, type=click.Path(exists=True),
              help="STAR genome index (EBV-only, or a combined host+EBV index "
                   "from `build-index --host-fasta`)")
@click.option("--whitelist", required=True, type=click.Path(exists=True),
              help="10x barcode whitelist (chemistry-matched)")
@click.option("--out-dir", required=True, type=click.Path(), help="Output directory")
@click.option("--umi-len", type=int, default=None,
              help="UMI length in bp. If unset, auto-detected from R1 length - 16")
@click.option("--cb-len", type=int, default=16, help="Cell barcode length (default: 16)")
@click.option("--threads", type=int, default=None,
              help="STAR --runThreadN. Default: this job's core allocation "
                   "(SLURM_CPUS_PER_TASK, else the CPU affinity mask), or 8 "
                   "when neither can be read.")
@click.option("--capture-mode", "capture_mode", type=click.Choice(["standard", "hyb"]),
              default="standard",
              help="'hyb' applies relaxed splice-junction settings for "
                   "hybridization-capture (TWIST) libraries aligned to "
                   "NC_007605. Use 'standard' for everything else. "
                   "Default: standard.")
@click.option("--legacy-filters", "legacy_filters", is_flag=True, default=False,
              help="Use permissive alignment filters "
                   "(outFilterScoreMinOverLread 0.1 / outFilterMatchNminOverLread "
                   "0.1 / outFilterScoreMin 0) instead of the default "
                   "(outFilterScoreMinOverLread 0 / outFilterMatchNmin 40 / "
                   "alignSJoverhangMin 20 / alignSJDBoverhangMin 20). The "
                   "permissive set admits short spurious alignments to EBV; "
                   "use it only to reproduce results that were made with it. "
                   "Default: off.")
@click.option("--ebv-contig", "ebv_contig", multiple=True,
              help="EBV contig name(s) to subset into ebv_only.bam. "
                   f"Repeatable; default {list(DEFAULT_EBV_CONTIGS)}. Any "
                   "contig not present in the aligned BAM's header is skipped; "
                   "if NONE is present the command fails rather than writing "
                   "an empty ebv_only.bam.")
@click.option("--solo-strand", "solo_strand",
              type=click.Choice(["Reverse", "Forward", "Unstranded"]),
              default=DEFAULT_SOLO_STRAND, show_default=True,
              help="STARsolo --soloStrand. 'Unstranded' credits antisense BART "
                   "reads (RPMS1/A73/BARF0) to the lytic ORFs they exactly "
                   "overlap at 153-161 kb, turning latency into false lytic "
                   "signal. Reverse is right for 10x 5' chemistry; 10x 3' "
                   "needs Forward (study.yaml: `solo_strand: Forward`).")
@click.option("--solo-multimappers", "solo_multimappers", multiple=True,
              default=DEFAULT_SOLO_MULTIMAPPERS, show_default=True,
              help="STARsolo --soloMultiMappers. Repeatable. W-repeat and "
                   "EBNA-LP reads carry NH:i:11 (11 BamHI-W copies); without "
                   "EM they get no CB/UB and the whole locus reads as a clean "
                   "zero. Pass --solo-multimappers Unique alone to disable EM.")
@click.option("--limit-bam-sort-ram", "limit_bam_sort_ram", type=int, default=None,
              help="STAR --limitBAMsortRAM in bytes for the coordinate-sort BAM "
                   "write. Default: 45% of the memory available to this job "
                   "(SLURM allocation, else cgroup limit), and never less than "
                   "24 GB. Raise it if STAR stops with fatal error 102 while "
                   "sorting the BAM, which happens after mapping and counting "
                   "have finished. As a guide, a 968M read-pair library needed "
                   "35.7 GB at 100 bins. A high limit costs nothing: STAR "
                   "allocates what the sort needs, not the limit.")
@click.option("--bam-sorting-bins", "bam_sorting_bins", type=int, default=100,
              help="STAR --outBAMsortingBinsN: number of genome bins the "
                   "coordinate sort is split across (STAR's own default is "
                   "50; rebveal defaults to 100). Sort-RAM need is roughly "
                   "(BAM size / bins), so doubling STAR's default roughly "
                   "halves the RAM needed out of the box, at the cost of more "
                   "temporary files under --outTmpDir.")
def align(r1: str, r2: str, star_index: str, whitelist: str, out_dir: str,
          umi_len: int | None, cb_len: int, threads: int | None,
          capture_mode: str, legacy_filters: bool,
          ebv_contig: tuple[str, ...], solo_strand: str,
          solo_multimappers: tuple[str, ...],
          limit_bam_sort_ram: int | None, bam_sorting_bins: int) -> None:
    """Align extracted reads to the (combined host+EBV) reference with STARsolo.

    `extract` emits ALL read pairs, so this is a full alignment: with a
    combined host+EBV index (`build-index --host-fasta`), host-derived reads
    align to the host contigs instead of being force-mapped onto the small
    EBV genome.

    Filters default to an absolute match-length floor plus real
    splice-overhang requirements, with no MAPQ filter (to preserve W-repeat
    reads). --legacy-filters switches to a more permissive set.

    STAR writes a COORDINATE-SORTED BAM. The sort is required: STARsolo only
    attaches corrected barcode/UMI tags (CB/UB) to a sorted BAM, and every
    downstream step reads those tags. On a deep library the sort needs
    memory, roughly (BAM size / bins): raise --bam-sorting-bins and
    --limit-bam-sort-ram, and give it --threads.

    After STAR finishes, the BAM is filtered to the EBV contig(s) and written
    to out-dir/ebv_only.bam (sorted and indexed). The full BAM is then deleted
    to reclaim disk. The count matrix stays in
    Solo.out/GeneFull_ExonOverIntron/raw/.
    """
    # Why the sort is not negotiable (do not re-introduce `BAM Unsorted`): an
    # earlier revision set `--outSAMtype BAM Unsorted` to dodge the
    # deep-library sort cost. STAR rejects that outright ("CB and/or UB
    # attributes in --outSAMattributes can only be output in the sorted BAM
    # file"), and falling back to the RAW tags (CR/UR) would silently
    # reintroduce the uncorrected-barcode smear that once made a single
    # infected cell look like a cluster of EBV+ cells (one cell spread over
    # its Hamming-2 neighbours). The cost is real but tractable: for a library
    # of 682M read pairs (1.37B alignment records against a combined host+EBV
    # index), --outBAMsortingBinsN 100 needed 11.8 GB of sort RAM, down from
    # 25.8 GB at STAR's default 50 bins. The EBV subset is taken by RNAME with
    # a `samtools view -e` expression, so no coordinate index is needed, and
    # --threads drives both STAR's --runThreadN and `samtools sort -@`.
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    if umi_len is None:
        r1_len = _first_read_length(r1)
        if r1_len is None:
            raise click.ClickException(
                f"could not read a first record from the barcode FASTQ {r1} "
                "to auto-detect the UMI length. Check that it is a non-empty "
                "FASTQ (gzipped or plain), or pass --umi-len."
            )
        umi_len = r1_len - cb_len
        click.echo(f"[rebveal align] Auto-detected UMI length: {umi_len}bp")

    if umi_len not in (10, 12):
        click.secho(
            f"[rebveal align] Warning: UMI length = {umi_len}bp is unusual "
            f"(expected 10 for 3' v2, 12 for 3' v3 / 5' v3)",
            fg="yellow",
        )

    # `--sjdbOverhang` is baked into the index at build time; STAR uses the
    # index's value here. It must be `read_length - 1` or annotated junctions
    # are shorter than the reads crossing them, which quietly costs splice
    # sensitivity (and a mismatch against an on-the-fly GTF is fatal). The
    # build-index default was 90 while every corrected run used 149, so say so
    # out loud rather than letting it pass unremarked.
    from rebveal._fetch_index import incomplete_fetch_hint
    unfinished_fetch = incomplete_fetch_hint(star_index)
    if unfinished_fetch:
        click.secho(f"[rebveal align] Warning: {unfinished_fetch}", fg="yellow")

    index_overhang = _index_sjdb_overhang(star_index)
    read_len = _first_read_length(r2)
    if index_overhang is None:
        click.secho(
            f"[rebveal align] Warning: could not read sjdbOverhang from "
            f"{star_index}/genomeParameters.txt -- cannot verify it matches "
            "your read length.",
            fg="yellow",
        )
    elif read_len and index_overhang < read_len - 1:
        # Only the SHORT direction costs anything: the annotated junction
        # flanks are then shorter than a read crossing them. An overhang longer
        # than `read_length - 1` loses nothing (STAR's guidance for mixed read
        # lengths is `max(ReadLength) - 1`), so 91 bp reads on a 149 index are
        # fine and must not be told to rebuild a combined host index.
        click.secho(
            f"[rebveal align] Warning: index sjdbOverhang = {index_overhang} but "
            f"cDNA reads are {read_len}bp (STAR wants read_length - 1 = "
            f"{read_len - 1}). Rebuild with "
            f"`rebveal build-index --sjdb-overhang {read_len - 1}` if splice "
            "sensitivity matters -- the annotated junctions are otherwise "
            "shorter than the reads crossing them.",
            fg="yellow",
        )
    elif read_len and index_overhang > read_len - 1:
        click.echo(f"[rebveal align] index sjdbOverhang = {index_overhang} "
                   f"(cDNA reads are {read_len}bp; an overhang longer than "
                   "read_length - 1 costs no splice sensitivity)")
    else:
        click.echo(f"[rebveal align] index sjdbOverhang = {index_overhang}")

    click.echo(f"[rebveal align] soloStrand = {solo_strand}; "
               f"soloMultiMappers = {' '.join(solo_multimappers)}")
    if solo_strand == "Unstranded":
        click.secho(
            "[rebveal align] Warning: --solo-strand Unstranded credits "
            "antisense BART reads (RPMS1/A73/BARF0) to the lytic ORFs they "
            "overlap at 153-161 kb. Latency will read out as lytic.",
            fg="yellow",
        )
    if "EM" not in solo_multimappers:
        click.secho(
            "[rebveal align] Warning: --solo-multimappers without EM drops "
            "W-repeat / EBNA-LP reads (NH:i:11) with no CB/UB. That locus will "
            "read as zero regardless of how much of it is there.",
            fg="yellow",
        )

    # Both tools, before STAR. `align` does not touch samtools until the very
    # end -- it subsets the sorted BAM to ebv_only.bam once STAR is done -- so
    # without this the run discovers a missing samtools only after hours of
    # alignment. That happened on a real 2e9-read library: STAR finished, the
    # coordinate sort finished, and the stage then died on
    # `FileNotFoundError: samtools` 14.5 hours in. `rebveal run` preflights
    # this; the standalone stage commands did not.
    # `align` does not touch samtools until the very end, when it subsets the
    # sorted BAM to ebv_only.bam. Without this, a missing samtools is discovered
    # only AFTER the alignment: on a real 2e9-read library STAR finished, the
    # coordinate sort finished, and the stage then died on
    # `FileNotFoundError: samtools` 14.5 hours in.
    #
    # Presence only, deliberately: executing a probe here would be recorded by
    # any caller that has substituted subprocess, and the deeper "on PATH but
    # broken" check already runs in `rebveal run`'s preflight
    # (rebveal._resources.check_tool).
    if shutil.which("samtools") is None:
        raise click.ClickException(
            "samtools is not on PATH. align would run STAR for hours and then "
            "fail at the final EBV-only BAM subset, which is the last thing it "
            "does. Load samtools before starting."
        )

    # Size the two knobs that a person cannot know in advance but the process
    # can read off the job it is running inside. Both only ever go UP from the
    # historical fixed defaults (8 threads / 24 GB), so no previously-working
    # invocation changes behaviour, and an explicit flag always wins.
    if threads is None:
        threads = auto_threads(fallback=8)
    if limit_bam_sort_ram is None:
        limit_bam_sort_ram = auto_bam_sort_ram()
    click.echo(f"[rebveal align] threads = {threads}; "
               f"--limitBAMsortRAM = {limit_bam_sort_ram / 1e9:.1f} GB; "
               f"--outBAMsortingBinsN = {bam_sorting_bins}")

    # STAR's --outTmpDir holds the coordinate-sort bins (--outBAMsortingBinsN
    # of them), so on a deep library it needs tens of GB. Honour $TMPDIR --
    # under SLURM that is the node-local scratch (e.g.
    # /local/scratch/$USER/slrmtmp.$JOBID, ~1.4 TB/node), whereas a hardcoded
    # /tmp is typically a few GB on a compute node and would fail the sort.
    star_tmp = os.path.join(os.environ.get("TMPDIR") or "/tmp",
                            f"star_rebveal_{os.getpid()}")
    if os.path.exists(star_tmp):
        subprocess.run(["rm", "-rf", star_tmp])

    cmd = [
        "STAR",
        "--genomeDir", star_index,
        "--readFilesIn", r2, r1,
        *_read_files_command(r2, r1),
        "--soloType", "CB_UMI_Simple",
        "--soloCBstart", "1",
        "--soloCBlen", str(cb_len),
        "--soloUMIstart", str(cb_len + 1),
        "--soloUMIlen", str(umi_len),
        "--soloBarcodeReadLength", "0",
        "--soloStrand", solo_strand,
        "--soloMultiMappers", *solo_multimappers,
        # `GeneFull_ExonOverIntron` stays the feature the pipeline counts from
        # (`_run.py` reads Solo.out/GeneFull_ExonOverIntron/raw). `Gene` is
        # emitted ALONGSIDE it as a cross-check and is not otherwise consumed.
        #
        # Why the cross-check is worth one extra matrix: LMP2A is annotated
        # V01555.2:360-166916, a 166 kb gene BODY spanning the EBER loci at
        # 6629-7128. Under plain `GeneFull` every EBER read is multi-gene
        # (EBER1 + LMP2A) and is dropped -- measured on one EBER-enriched library, EBER1
        # goes 56 UMI under `Gene` to 0 under `GeneFull`. `_ExonOverIntron`
        # should prevent that, because the collision is intronic on LMP2A's
        # side and its tie-break prefers the exon. `Gene` is also what the
        # validated realign template counts, so emitting both makes the two
        # pipelines directly comparable instead of merely believed equivalent.
        "--soloFeatures", "Gene", "GeneFull_ExonOverIntron",
        # Matches the validated realign template. `1MM_CR` was the
        # previous default and under-collapses at the ~99.4% saturation these
        # libraries run at, so the same FASTQs gave different molecule counts
        # depending on which of the two alignment paths you used.
        "--soloUMIdedup", "1MM_Directional_UMItools",
        "--soloCellFilter", "None",
        "--soloCBwhitelist", whitelist,
        "--soloCBmatchWLtype", "1MM_multi_Nbase_pseudocounts",
        "--outFilterMultimapNmax", "20",
        # SortedByCoordinate is MANDATORY, not a preference: STARsolo only
        # emits the corrected CB/UB tags on the sorted BAM, and `Unsorted`
        # + CB/UB is a fatal STAR parameter error. See the docstring.
        "--outSAMtype", "BAM", "SortedByCoordinate",
        "--limitBAMsortRAM", str(limit_bam_sort_ram),
        "--outBAMsortingBinsN", str(bam_sorting_bins),
        "--outSAMattributes", "CR", "UR", "CY", "UY", "CB", "UB", "NH",
        "--outSAMmultNmax", "-1",
        "--outTmpDir", star_tmp,
        "--runThreadN", str(threads),
        "--outFileNamePrefix", str(out_path) + "/",
    ]

    # Curated splice junctions, resolved from the INDEX's contigs (no BAM
    # exists yet at align time). Without this, `--alignSJoverhangMin 20` below
    # is the documented anti-pattern: raising the overhang requirement while
    # supplying no annotated junctions makes latency detection LESS sensitive,
    # because a junction read must then clear the anchor on its own.
    sjdb = _resolve_index_junctions(star_index)
    if sjdb is not None:
        cmd += ["--sjdbFileChrStartEnd", str(sjdb)]
        click.echo(f"[rebveal align] curated junctions: {sjdb.name}")
    else:
        # No EXTRA curated list is not the same as no annotated junctions:
        # `build-index` bakes the EBV GTF's junctions into the index via
        # `--sjdbGTFfile`, and the NC_007605 build's catalog is derived from
        # that same GTF. Only warn when the index really carries none.
        n_baked = _index_ebv_junction_count(star_index, ebv_contig or None)
        if n_baked:
            click.echo(f"[rebveal align] index carries {n_baked} annotated EBV "
                       "junction(s) from its build GTF; no additional curated "
                       "list ships for these contigs.")
        else:
            click.echo("[rebveal align] Warning: no curated junction list for this "
                       "index's contigs; splice-dependent latency calls will rely "
                       "on a de novo anchor and will be less sensitive.", err=True)
    if capture_mode == "hyb":
        # `HYB_STAR_OVERRIDES` replaces flags IN PLACE (see
        # `_apply_star_overrides`) and was written to replace the legacy
        # ratio-based match filter (`--outFilterMatchNminOverLread`) -- the
        # base filter set hyb was designed against, and the pipeline's only
        # default before this task's honest-filter flip. The honest default
        # emits an ABSOLUTE floor (`--outFilterMatchNmin`) under a different
        # flag name instead, which the ratio override can't match-and-replace:
        # composing hyb on top of `_HONEST_STAR_FILTERS` would leave both the
        # absolute floor (unremoved) and the ratio floor (appended) in the
        # command at once, a stricter-than-intended, self-contradictory
        # composite. Base hyb on the legacy set unconditionally -- regardless
        # of `--legacy-filters`, which only toggles the STANDARD path's
        # default -- so hyb's overrides land on the filter set they were
        # actually designed to replace.
        filters = _LEGACY_STAR_FILTERS
    else:
        filters = _LEGACY_STAR_FILTERS if legacy_filters else _HONEST_STAR_FILTERS
    for flag, value in filters.items():
        cmd += [flag, value]
    if capture_mode == "hyb":
        from rebveal._capture_mode import HYB_STAR_OVERRIDES
        cmd = _apply_star_overrides(cmd, HYB_STAR_OVERRIDES)
    _run_checked(cmd, "STARsolo alignment", star_log=out_path / "Log.out")

    # STAR can die fatally partway through and still leave the output prefix
    # populated; verify the two things downstream stages actually consume
    # before claiming success.
    star_bam = out_path / "Aligned.sortedByCoord.out.bam"
    solo_raw = out_path / "Solo.out" / "GeneFull_ExonOverIntron" / "raw"
    if not _nonempty(star_bam):
        raise click.ClickException(
            f"STAR exited 0 but produced no usable BAM at {star_bam}. "
            f"Check {out_path}/Log.out for a fatal PARAMETERS error."
        )
    if not _nonempty(solo_raw):
        raise click.ClickException(
            f"STAR exited 0 but produced no STARsolo matrix at {solo_raw}. "
            f"Check {out_path}/Log.out."
        )

    # Subset the coordinate-sorted BAM down to the EBV contig(s): with a
    # combined host+EBV index, most alignments in the full BAM are
    # host-derived (that's the point -- they no longer force-map onto EBV),
    # and everything downstream (build/annotate/call) only cares about
    # EBV-mapped reads. The contig set is a LIST, not one hardcoded string:
    # the corrected `star_RESCUE` substrate uses V01555.2 / EBV_DEL /
    # V01555_TRJUNC, and subsetting on the wrong name yields an empty
    # ebv_only.bam that reads exactly like a real zero.
    ebv_bam = out_path / "ebv_only.bam"
    wanted = list(ebv_contig) if ebv_contig else list(DEFAULT_EBV_CONTIGS)
    import pysam
    with pysam.AlignmentFile(str(star_bam), "rb") as bam_fh:
        references = tuple(bam_fh.references)
    present = [c for c in wanted if c in references]
    if not present:
        raise click.ClickException(
            "none of the expected EBV contigs are in the aligned BAM's header, "
            "so ebv_only.bam would be empty.\n"
            f"  BAM contigs:          {references}\n"
            f"  Expected EBV contigs: {tuple(wanted)}\n"
            "  The STAR index was built on a different reference. Rebuild it, or "
            "pass --ebv-contig with the name(s) your index actually uses."
        )
    # An index built on one reference legitimately carries only one of the
    # allowlisted contigs, so a partial match is only worth flagging when the
    # user NAMED the contigs and some are absent -- that's a typo or a wrong
    # index. Otherwise the "Done." line below already reports what was used.
    if ebv_contig and len(present) < len(wanted):
        click.secho(
            "[rebveal align] Warning: subsetting on "
            f"{present}; requested but absent from this BAM's header: "
            f"{[c for c in wanted if c not in present]}",
            fg="yellow",
        )
    # Filter by RNAME with an EXPRESSION, not a coordinate region query, so no
    # index of the full BAM is needed: `-e` is evaluated against each record's
    # own reference name. The predecessor here ran `samtools index <full bam>`
    # purely to enable a region query, which on a deep library indexes tens of
    # GB of host alignments to extract a few MB of EBV. The expression is built
    # from `present` -- the allowlist INTERSECTED with the BAM header -- so it
    # names only contigs that actually exist, and a single-contig index yields
    # exactly `rname=="NC_007605.1"`.
    #
    # The subset is passed through `samtools sort` even though STAR already
    # emitted coordinate order: it is cheap on a subset this size and keeps the
    # step correct if the STAR output type is ever changed again. Only the
    # subset is indexed.
    rname_expr = " || ".join(f'rname=="{c}"' for c in present)
    view_cmd = ["samtools", "view", "-b", "-e", rname_expr, str(star_bam)]
    view_result = subprocess.run(view_cmd, check=True, capture_output=True)
    sort_cmd = ["samtools", "sort", "-@", str(threads), "-o", str(ebv_bam), "-"]
    subprocess.run(sort_cmd, input=view_result.stdout, check=True)
    subprocess.run(["samtools", "index", str(ebv_bam)], check=True)

    # Nothing downstream reads the big full BAM once ebv_only.bam exists (see
    # _run.py: both the standard and hyb pipelines now point exclusively at
    # ebv_only.bam) -- delete it to reclaim disk, which matters on deep
    # libraries where it can be enormous. `missing_ok=True` is defensive (e.g.
    # a caller that already cleaned it up).
    star_bam.unlink(missing_ok=True)

    click.secho(f"[rebveal align] Done. Matrix at {solo_raw} "
                f"EBV-only BAM at {ebv_bam} (contigs: {', '.join(present)})", fg="green")


@main.command(name="build-pickle")
@click.option("--manifest", default=None, type=click.Path(exists=True),
              help="Path to a TSV/CSV with sample_id,bam_path columns.")
@click.option("--bam", default=None, type=click.Path(exists=True),
              help="Single BAM path (requires --sample-id).")
@click.option("--sample-id", "sample_id", default=None, type=str,
              help="Sample ID when using --bam.")
@click.option("--out", required=True, type=click.Path(), help="Output pickle path.")
@click.option("--gtf", default=None, type=click.Path(exists=True),
              help="GTF path (default: bundled EBV GTF).")
@click.option("--min-M", "min_m", default=None, type=int,
              help="Minimum length in bp of a read's longest contiguous "
                   "aligned block; shorter reads are not counted (default 50).")
@click.option("--max-splice", "max_splice", default=None, type=int,
              help="Maximum number of splice junctions in a read; reads "
                   "with more are not counted (default 2).")
@click.option("--config", "config_path", default=None, type=click.Path(exists=True),
              help="Path to a pipeline config.yaml with a 'pipeline:' section "
                   "(reads pipeline.enriched / pipeline.panel; CLI flags win).")
@click.option("--library-prep", "library_prep", default=None,
              type=click.Choice(list(LIBRARY_PREPS)),
              help="How the library was prepared, with the same values as "
                   "`library_prep:` in a `rebveal run` config: none (standard "
                   "10x, no EBV primers) | v1 | v2 | v2.2 (EBVseq primer "
                   "pools) | latency16 (EBVseq latency primer pool, counted "
                   "from the BAM like `none`) | twist (hybridization "
                   "capture). none, v1 and twist work out of the box; v2, "
                   "v2.2 and latency16 need panel files that are not in the "
                   "public package. rebveal cannot infer this from the data, and a "
                   "wrong value gives wrong counts without any error. Sets "
                   "--enriched and --panel for you, so pass this alone. "
                   "With --enriched, either this or --panel is required.")
@click.option("--enriched", is_flag=True, default=False,
              help="Primer-enriched (EBVseq) mode: also count short reads "
                   "that fall inside the primer panel's amplicon windows, "
                   "which --min-M would otherwise drop. Set for you by "
                   "--library-prep. Also settable via pipeline.enriched in "
                   "--config.")
@click.option("--panel", default=None,
              help="Primer panel for --enriched, matching the primer pool "
                   "the library was prepared with: v1 | v2 | v2.2 (the "
                   "16-oligo pool), or the path to a panel YAML. Only v1 "
                   "ships with the public package; v2, v2.2 and latency16 "
                   "are available from the author on request and are found "
                   "through REBVEAL_PANEL_DIR (or `panel_dir:` in --config). "
                   "v2.1 and v2.3 are refused because no validated panel "
                   "exists for them; v2 prints a caveat that its LMP2A oligo "
                   "binds BNRF1. Normally set by --library-prep. Precedence: "
                   "this flag, then pipeline.panel in --config, then 'v2'.")
@click.option("--no-low-complexity-guard", "no_low_complexity_guard", is_flag=True, default=False,
              help="Turn off the low-complexity guard of --enriched mode, so "
                   "any short read landing in a panel amplicon is counted "
                   "whatever its sequence complexity. Default: guard on. "
                   "Leave it on unless you are reproducing an older result.")
@click.option("--ebv-contig", "ebv_contig", multiple=True,
              help="EBV contig to count reads from. Repeatable; replaces the "
                   f"default allowlist {list(DEFAULT_EBV_CONTIGS)}. Reads on "
                   "any other contig are dropped before gene assignment.")
@click.option("--allow-empty", "allow_empty", is_flag=True, default=False,
              help="Skip the reference-mismatch checks and write an empty "
                   "entry for any sample with zero EBV reads. Not needed for "
                   "an ordinary zero: a BAM that carries an allowlisted EBV "
                   "contig and has no reads on it builds without this flag.")
def build_pickle(
    manifest: str | None,
    bam: str | None,
    sample_id: str | None,
    out: str,
    gtf: str | None,
    min_m: int | None,
    max_splice: int | None,
    config_path: str | None,
    library_prep: str | None,
    enriched: bool,
    panel: str | None,
    no_low_complexity_guard: bool,
    ebv_contig: tuple[str, ...],
    allow_empty: bool,
) -> None:
    """Build a cell-gene count pickle from BAM(s) via CIGAR-aware read counting.

    Either --manifest (a TSV/CSV of sample_id,bam_path) or --bam + --sample-id
    is required. Declare how the library was prepared with --library-prep.
    `rebveal run` does this step for you; use this command to count BAMs you
    aligned yourself.
    """
    from rebveal import _build_pickle

    # Force an explicit declaration of the prep. The old behaviour silently
    # defaulted the panel to 'v2' whenever --enriched was passed, so a v2.2
    # library was counted against v2 amplicons -- including the v2.0 LMP2A
    # oligo that binds BNRF1 -- with nothing in the output to say so.
    if library_prep is not None:
        derived = LIBRARY_PREPS[library_prep]
        if panel is not None and derived["panel"] is not None and panel != derived["panel"]:
            raise click.UsageError(
                f"--library-prep {library_prep} implies --panel "
                f"{derived['panel']}, but --panel {panel} was given. Pass one "
                f"or the other."
            )
        # `LIBRARY_PREPS` entries carry `substrate` ("bam" | "matrix"), NOT
        # `enriched`. The `enriched` key exists only on the dict that
        # `resolve_library_prep()` RETURNS, which adds it as
        # `COUNT_SUBSTRATES[substrate]` -- and this call site reads the raw
        # table, not the resolved dict. Reading ["enriched"] here therefore
        # raised `KeyError: 'enriched'` for EVERY value of --library-prep,
        # i.e. the flag was dead on arrival, with no test exercising it at
        # the CLI level to catch that.
        if derived["substrate"] == "matrix":
            enriched = True
            panel = panel or derived["panel"]
        elif panel is not None and derived["panel"] is not None:
            # The prep does have a primer pool, and the panel given matches it
            # (a mismatch was refused above). What does not fit is the counting
            # path: a BAM-counted prep assigns reads by gene overlap and never
            # consults a panel's amplicon windows.
            raise click.UsageError(
                f"--library-prep {library_prep} is counted from the BAM by "
                f"gene overlap, which does not use a primer panel's amplicon "
                f"windows, so --panel {panel} would have no effect. Drop "
                f"--panel: --library-prep {library_prep} is all this command "
                f"needs."
            )
        elif panel is not None:
            raise click.UsageError(
                f"--library-prep {library_prep} uses no primer panel, but "
                f"--panel {panel} was given."
            )
    elif enriched and panel is None:
        raise click.UsageError(
            "--enriched needs the prep declared: pass --library-prep "
            f"({'|'.join(LIBRARY_PREPS)}) or an explicit --panel. No panel is "
            "assumed, because counting a library against the wrong panel's "
            "amplicons gives wrong numbers without any error."
        )

    # Stop before any BAM is opened when the panel is one of the separately
    # distributed ones and is not installed. A YAML path is taken as given.
    from rebveal._enriched import PanelNotInstalledError, require_panel_installed
    needed = panel
    if needed is None and library_prep is not None:
        needed = LIBRARY_PREPS[library_prep]["panel"]
    if needed is not None and not Path(needed).is_file():
        _apply_config_panel_dir(config_path)
        from rebveal._enriched import SEPARATELY_DISTRIBUTED, _PANEL_ALIASES
        if _PANEL_ALIASES.get(needed, needed) in SEPARATELY_DISTRIBUTED:
            try:
                require_panel_installed(needed)
            except PanelNotInstalledError as exc:
                raise click.ClickException(str(exc)) from None

    argv: list[str] = []
    if manifest is not None:
        argv += ["--manifest", manifest]
    if bam is not None:
        argv += ["--bam", bam]
    if sample_id is not None:
        argv += ["--sample-id", sample_id]
    argv += ["--out", out]
    if gtf is not None:
        argv += ["--gtf", gtf]
    if min_m is not None:
        argv += ["--min-M", str(min_m)]
    if max_splice is not None:
        argv += ["--max-splice", str(max_splice)]
    if config_path is not None:
        argv += ["--config", config_path]
    if enriched:
        argv += ["--enriched"]
    if panel is not None:
        argv += ["--panel", panel]
    if no_low_complexity_guard:
        argv += ["--no-low-complexity-guard"]
    for contig in ebv_contig:
        argv += ["--ebv-contig", contig]
    if allow_empty:
        argv += ["--allow-empty"]

    raise SystemExit(_build_pickle.main(argv))


@main.command(name="fetch-index")
@click.option("--out", "out_dir", type=click.Path(path_type=Path), required=True,
              help="Directory to download and unpack the index into.")
@click.option("--record", type=int, default=None,
              help="Zenodo record ID. Defaults to the one this rebveal version "
                   "was tested against; override only deliberately.")
@click.option("--keep-archive", is_flag=True,
              help="Keep the downloaded archive parts after unpacking "
                   "(default: delete them once the index has verified).")
@click.option("--skip-space-check", is_flag=True,
              help="Download even when free space under --out is below the "
                   "bytes still to download plus the unpacked index "
                   "(default: stop before downloading).")
def fetch_index_cmd(out_dir: Path, record: "int | None", keep_archive: bool,
                    skip_space_check: bool) -> None:
    """Download the packaged GRCh38 + EBV STAR index and verify it.

    Fetches the index from Zenodo, checks the archive against the md5 ZENODO
    reports (not one we ship), unpacks it, and then verifies every unpacked file
    against the manifest inside the archive.

    The second check is the one that matters. A subtly wrong reference does not
    raise an error -- it returns plausible numbers. This is also why fetching is
    preferable to building your own: the usual mistake, an EBV-ONLY index,
    force-maps human reads onto the 172 kb viral genome and inflates EBV calls
    in proportion to plasmablast content.

    Needs about 60 GB free at the peak: ~27 GB of downloaded archive parts
    plus the ~29 GB unpacked index. The parts are streamed straight into the
    extractor (no reassembled copy is written) and are removed once the index
    has verified, unless --keep-archive, leaving ~29 GB.

    Safe to re-run after an interruption: parts already downloaded and verified
    are skipped, a half-downloaded part resumes where it stopped, and a finished
    index is recognised and left alone. Progress is printed to stderr.
    """
    from rebveal import _fetch_index
    from rebveal._fetch_index import ZENODO_RECORD

    rec = record if record is not None else ZENODO_RECORD
    if record is not None and record != ZENODO_RECORD:
        click.echo(f"WARNING: using record {record}, but this rebveal was "
                   f"tested against {ZENODO_RECORD}.", err=True)
    try:
        path = _fetch_index.fetch_index(
            out_dir, record=rec, keep_archive=keep_archive,
            skip_space_check=skip_space_check,
            progress=lambda msg: click.echo(msg, err=True))
    except _fetch_index.CLI_ERRORS as exc:
        # One line and a next step: a disk-full or broken-archive error must
        # not reach the user as a traceback.
        raise SystemExit("fetch-index failed: "
                         + _fetch_index.describe_failure(exc, out_dir))
    click.echo(f"index ready: {path}")
    click.echo("pass it to `rebveal align --star-index`, or set `star_index:` "
               "in your study.yaml.")


def _panel_file_problem(path: "Path | None", frame: str) -> str:
    """Why a panel YAML is unusable, or '' when it is fine."""
    import yaml

    if path is None:
        return f"its `reference:` does not say {frame}"
    try:
        data = yaml.safe_load(Path(path).read_text()) or {}
        amplicons = data["amplicons"]
        bad = [a.get("name", "?") for a in amplicons
               if int(a["amplicon_start"]) > int(a["amplicon_end"])]
    except (OSError, yaml.YAMLError, KeyError, TypeError, ValueError) as exc:
        return f"unreadable: {exc!r}"
    if not amplicons:
        return "no amplicons"
    return f"amplicons with start > end: {bad}" if bad else ""


def _apply_config_panel_dir(config_path: "str | None") -> None:
    """Register top-level `panel_dir:` from a --config file, if it has one."""
    if config_path is None:
        return
    import yaml

    from rebveal._enriched import set_panel_dir
    try:
        with open(config_path) as fh:
            raw = yaml.safe_load(fh) or {}
    except (OSError, yaml.YAMLError):
        return  # the build step reports an unreadable config itself
    if isinstance(raw, dict):
        try:
            set_panel_dir(raw.get("panel_dir"))
        except ValueError as exc:
            raise click.ClickException(str(exc)) from None


@main.command(name="selftest")
def selftest() -> None:
    """Check that this install can actually call cells. No data needed.

    Checks that the required Python modules import, that every packaged
    reference file is present, that every latency and lytic gene the caller
    scores exists in the bundled EBV annotations, and that a reference is
    recognised from its contig names. Each of these fails silently in a real
    run (a missing gene scores zero, not an error), so run this once after
    installing. Exits non-zero if any check fails.
    """
    import yaml

    from rebveal._build_pickle import load_gtf_intervals
    from rebveal._reference_set import BUILDS, resolve_reference_set
    from rebveal._resources import RUNTIME_MODULES, check_python_imports
    from rebveal._run import _DEF_LATENCY, _DEF_LYTIC, check_panel_against_gtf

    failures: list[str] = []

    def check(ok: bool, label: str, detail: str = "") -> None:
        click.echo(f"  [{'PASS' if ok else 'FAIL'}] {label}{(' -- ' + detail) if detail else ''}")
        if not ok:
            failures.append(label)

    click.echo(f"rebveal {__version__} selftest\n")
    click.echo("python modules a run imports late")
    import_problems = check_python_imports()
    for name in RUNTIME_MODULES:
        hit = next((p for p in import_problems if repr(name) in p), "")
        check(not hit, f"{name} imports on this node", hit)
    click.echo("")
    click.echo("packaged reference builds")
    for name, spec in sorted(BUILDS.items()):
        missing = [k for k in ("gtf", "fasta", "catalog", "lowcomplexity_bed", "junctions")
                   if spec.get(k) and not all(Path(x).exists() for x in
                                              (spec[k] if isinstance(spec[k], tuple) else (spec[k],)))]
        check(not missing, f"{name}: every declared file present",
              f"missing {missing}" if missing else "")

    click.echo("\nannotation vs panels")
    for name, spec in sorted(BUILDS.items()):
        genes = {iv[2] for iv in load_gtf_intervals(Path(spec["gtf"]))}
        lat = check_panel_against_gtf(_DEF_LATENCY, genes)
        lyt = check_panel_against_gtf(_DEF_LYTIC, genes)
        check(not lat, f"{name}: every latency panel gene resolves", f"dead: {lat}" if lat else "")
        check(not lyt, f"{name}: every lytic panel gene resolves", f"dead: {lyt}" if lyt else "")

    click.echo("\nprimer panels")
    from rebveal._enriched import (PACKAGED_PANELS, SEPARATELY_DISTRIBUTED,
                                   external_panel_dir, installed_panels,
                                   panel_path_for_reference)
    ext = external_panel_dir()
    if ext is not None:
        click.echo(f"  external panel directory: {ext}")
    have = installed_panels()
    for pname in PACKAGED_PANELS + SEPARATELY_DISTRIBUTED:
        frames = have.get(pname, [])
        if not frames:
            if pname in PACKAGED_PANELS:
                check(False, f"{pname}: packaged panel present", "file missing")
            else:
                click.echo(f"  [SKIP] {pname}: not installed (optional) -- "
                           "distributed separately, available from the author "
                           "on request")
            continue
        for frame in frames:
            path = panel_path_for_reference(pname, frame)
            problem = _panel_file_problem(path, frame)
            check(not problem, f"{pname}: {frame} build parses", problem)

    click.echo("\nreference resolution comes from the data")
    for name, spec in sorted(BUILDS.items()):
        try:
            got = resolve_reference_set(set(spec["contigs"])).build
        except ValueError as exc:
            got = f"error: {exc}"
        check(got == name, f"contigs of {name!r} resolve back to {name!r}", f"got {got!r}")

    click.echo("\nsplice catalogs")
    for name, spec in sorted(BUILDS.items()):
        cat = spec.get("catalog")
        if not cat or not Path(cat).exists():
            continue
        entries = yaml.safe_load(Path(cat).read_text())
        names = [e["name"] for e in entries]
        check(len(set(names)) == len(names), f"{name}: catalog names are unique",
              "duplicates collapse entries in the consumer")
        check(all("contig" in e for e in entries), f"{name}: every entry names its contig",
              "coordinates are not interchangeable between contigs")

    click.echo("")
    if failures:
        raise click.ClickException(
            f"{len(failures)} selftest check(s) failed. This install cannot be trusted "
            f"to produce correct calls; do not run it on real data until they pass.")
    click.echo("selftest PASSED -- this install resolves its references and its panels "
               "match every packaged substrate.")


@main.command(name="build-index")
@click.option("--fasta", required=True, type=click.Path(exists=True),
              help="EBV genome FASTA, e.g. NC_007605.1. The bundled EBV "
                   "annotation that matches its contig names is used (see "
                   "--ebv-gtf).")
@click.option("--host-fasta", "host_fasta", default=None, type=click.Path(exists=True),
              help="Optional host genome FASTA. When given, builds a COMBINED "
                   "host+EBV STAR index: host reads compete for alignment "
                   "against the host contig(s) instead of being force-mapped "
                   "onto the small EBV genome, which is a major source of "
                   "false EBV alignments. Recommended for calling cells. "
                   "STAR's --genomeSAindexNbases is sized for the combined "
                   "genome length.")
@click.option("--host-gtf", "host_gtf", default=None, type=click.Path(exists=True),
              help="Optional host GTF, concatenated with the bundled EBV GTF "
                   "when --host-fasta is given, so downstream annotation "
                   "covers both contigs. Requires --host-fasta. Without it, "
                   "the host contig(s) in a combined index carry no gene "
                   "annotation (EBV annotation is unaffected).")
@click.option("--out", required=True, type=click.Path(),
              help="Output directory for STAR genome index")
@click.option("--sjdb-overhang", default=DEFAULT_SJDB_OVERHANG, type=int,
              show_default=True,
              help="STAR --sjdbOverhang, fixed in the index when it is "
                   "built: longest cDNA read length minus 1. The default "
                   "suits reads of up to 150 bp, and shorter reads align "
                   "against it without loss. Raise it only for reads longer "
                   "than 150 bp.")
@click.option("--ebv-gtf", "ebv_gtf_opt", default=None, type=click.Path(exists=True),
              help="EBV GTF to annotate the index with. Default: the bundled "
                   "annotation matching --fasta's contig names. Required when "
                   "--fasta is not one of the EBV references bundled with "
                   "rebveal, since no bundled annotation would name its "
                   "contigs.")
@click.option("--threads", default=4, type=int,
              help="Number of threads (default 4)")
def build_index(fasta: str, host_fasta: str | None, host_gtf: str | None,
                ebv_gtf_opt: str | None,
                 out: str, sjdb_overhang: int, threads: int) -> None:
    """Build the one-time EBV (or combined host+EBV) STAR index.

    Without --host-fasta: an EBV-only index, annotated with the bundled EBV
    GTF that matches --fasta. With --host-fasta: concatenates the host and
    EBV FASTAs (and GTFs, if --host-gtf is also given) into one combined
    reference and sizes STAR's --genomeSAindexNbases for its length. A
    combined index is the one to use for calling cells; `rebveal fetch-index`
    downloads a prebuilt one.
    """
    if host_gtf is not None and host_fasta is None:
        raise click.UsageError("--host-gtf requires --host-fasta")

    # Resolve the EBV GTF from THIS FASTA's contigs. It used to be hardcoded to
    # ebv_nc007605.gtf regardless of --fasta, so building against V01555.2 handed
    # STAR a --sjdbGTFfile naming a contig the genome does not contain.
    if ebv_gtf_opt is not None:
        ebv_gtf = Path(ebv_gtf_opt)
    else:
        from rebveal._reference_set import resolve_reference_set
        contigs = {ln[1:].split()[0] for ln in Path(fasta).read_text().splitlines()
                   if ln.startswith(">")}
        try:
            ebv_gtf = Path(resolve_reference_set(contigs).gtf)
        except ValueError as exc:
            raise click.UsageError(
                f"cannot resolve an EBV GTF for the contigs in {fasta} "
                f"({sorted(contigs)}): {exc} Pass --ebv-gtf explicitly.") from exc
        click.echo(f"EBV GTF resolved from --fasta contigs: {ebv_gtf.name}")
    os.makedirs(out, exist_ok=True)

    if host_fasta is not None:
        genome_fasta = os.path.join(out, "combined_reference.fna")
        _concat_text_files([host_fasta, fasta], genome_fasta)
        if host_gtf is not None:
            gtf = os.path.join(out, "combined_annotation.gtf")
            _concat_text_files([host_gtf, str(ebv_gtf)], gtf)
        else:
            gtf = str(ebv_gtf)
    else:
        genome_fasta = fasta
        gtf = str(ebv_gtf)

    genome_length = _fasta_seq_length(genome_fasta)
    sa_index_nbases = _genome_sa_index_nbases(genome_length)

    cmd = [
        "STAR",
        "--runMode", "genomeGenerate",
        "--genomeDir", out,
        "--genomeFastaFiles", genome_fasta,
        "--sjdbGTFfile", gtf,
        "--sjdbOverhang", str(sjdb_overhang),
        "--genomeSAindexNbases", str(sa_index_nbases),
        "--runThreadN", str(threads),
    ]
    _run_checked(cmd, "STAR genomeGenerate")
    # Don't announce an index that isn't there: genomeGenerate can leave a
    # partial directory behind, and every later stage would then fail with a
    # far less obvious message.
    missing = [f for f in ("SA", "Genome", "chrName.txt")
               if not _nonempty(os.path.join(out, f))]
    if missing:
        raise click.ClickException(
            f"STAR exited 0 but the index at {out} is missing {missing}. "
            f"Check {out}/Log.out."
        )
    click.secho(
        f"[rebveal build-index] STAR index at {out} "
        f"(genome_length={genome_length}, genomeSAindexNbases={sa_index_nbases})",
        fg="green",
    )


@main.command(name="build-counts")
@click.option("--solo-dir", type=click.Path(exists=True), default=None,
              help="STARsolo Solo.out/GeneFull_ExonOverIntron/raw dir (single sample)")
@click.option("--sample-id", default=None, help="Sample id (with --solo-dir)")
@click.option("--manifest", type=click.Path(exists=True), default=None,
              help="TSV/CSV with sample_id,solo_dir columns (multi-sample)")
@click.option("--out", required=True, type=click.Path(), help="Output count pickle path")
def build_counts_cmd(solo_dir, sample_id, manifest, out):
    """Build a count pickle from STARsolo count matrices.

    This is the counting path `rebveal run` uses for primer-enriched (EBVseq
    v1, v2, v2.2) libraries. For other libraries use `rebveal build-pickle`,
    which counts from the BAM.

    --manifest takes precedence over --solo-dir/--sample-id when both are
    given; otherwise --solo-dir + --sample-id is used for a single sample.
    """
    from rebveal._build_counts import build_counts
    import csv as _csv
    if manifest:
        manifest_path = Path(manifest)
        delimiter = "\t" if manifest_path.suffix.lower() == ".tsv" else ","
        with manifest_path.open() as f:
            reader = _csv.DictReader(f, delimiter=delimiter)
            required = {"sample_id", "solo_dir"}
            if reader.fieldnames is None or not required.issubset(reader.fieldnames):
                raise click.UsageError(
                    f"Manifest {manifest_path} must have columns "
                    f"'sample_id' and 'solo_dir'; found {reader.fieldnames}"
                )
            samples = [(r["sample_id"], r["solo_dir"]) for r in reader]
    elif solo_dir and sample_id:
        samples = [(sample_id, solo_dir)]
    else:
        raise click.UsageError("Provide --manifest OR (--solo-dir AND --sample-id)")
    build_counts(samples, out)
    if not _nonempty(out):
        raise click.ClickException(
            f"build-counts produced no output at {out} for {len(samples)} sample(s)."
        )
    click.secho(f"[rebveal build-counts] wrote {out} ({len(samples)} sample(s))", fg="green")


@main.command()
@click.option("--config", "config_path", type=click.Path(exists=True),
              help="Calling config YAML: `samples:`, `output_dir:` and an "
                   "optional `pipeline:` block. The count pickle and cell "
                   "annotation files are read from output_dir.")
@click.option("--cohort", default=None,
              help="Name of a built-in cohort definition, as an alternative "
                   "to --config. None ship with rebveal, so use --config.")
@click.option("--out-dir", default=None, type=click.Path(),
              help="Output directory. Default: `output_dir` from --config.")
@click.option("--fdr-t3", type=float, default=0.01,
              help="FDR cutoff for the calling test: each cell's EBV counts "
                   "against the ambient background, Benjamini-Hochberg "
                   "corrected within each sample. Cells at or below it are "
                   "called (default 0.01).")
@click.option("--fdr-t4", type=float, default=0.01,
              help="FDR cutoff for a secondary test on total EBV counts. It "
                   "is reported for comparison and does not decide which "
                   "cells are called (default 0.01).")
@click.option("--threshold", type=float, default=None,
              help="Force a viral-fraction threshold instead of letting the "
                   "caller select one from the data. Default: selected "
                   "automatically.")
@click.option("--no-precision-filter", is_flag=True, default=False,
              help="Disable the composition precision filter, which compares "
                   "a called cell's latency-gene molecules with its "
                   "late/structural lytic-gene molecules and removes calls "
                   "that look like lytic debris. Default: filter on. On an "
                   "in-silico spike-in benchmark the filter cut the "
                   "false-positive rate from 13.96 to 2.79 per 10,000 cells "
                   "at a 1.14x cost in recall. Turn it off if your question "
                   "is lytic reactivation and not latent infection.")
@click.option("--precision-min-latency-umi", type=int, default=None,
              help="Minimum number of latency-gene UMIs a call needs to pass "
                   "the precision filter (default 0 = no minimum). On the "
                   "same benchmark a minimum of 5 lowered the false-positive "
                   "rate to 1.02 per 10,000 cells, but it also removes "
                   "latently infected cells that carry only 3-5 latency UMIs.")
@click.option("--precision-lytic-programme-umi", type=int, default=None,
              help="Exempt cells carrying at least this many immediate-early "
                   "(BZLF1/BRLF1) UMIs from the precision filter's "
                   "composition rules (default 0 = no exemption). Keeps "
                   "cells that are reactivating; the value 5 is measured but "
                   "not independently validated.")
@click.option("--eber-policy", type=click.Choice(["exclude", "include"]),
              default=None,
              help="Whether EBER1/EBER2 count as latency evidence. Overrides "
                   "the config. `rebveal call` by itself has no library prep "
                   "to read, so its default is exclude; pass include for a "
                   "standard (not EBER-amplified) library. `rebveal run` "
                   "sets this for you from library_prep.")
@click.option("--no-eber-candidates", is_flag=True, default=False,
              help="Switch off the eber_candidate tier of "
                   "ebv_positive_cells.csv. B cells holding EBER below the "
                   "2-molecule calling floor are then written as "
                   "evidence_only. The tier never changes which cells are "
                   "called. Same as pipeline.eber_candidates: false.")
@click.option("--read-support-attested",
              type=click.Choice(["single_record_per_pair"]), default=None,
              help="For a count file built before 1.18.0, or one with no "
                   "sidecar, when the BAM is gone: state that every read "
                   "pair gave 1 alignment record (a 28 bp R1, or no R1 cDNA "
                   "recovery), so its counts equal read-pair counts. Lets a "
                   "read floor or the eber_candidate tier run without a "
                   "rebuild. The outputs record that the unit was attested, "
                   "not measured. Same as pipeline.read_support_attested.")
def call(config_path: str | None, cohort: str | None, out_dir: str | None,
         fdr_t3: float, fdr_t4: float, threshold: float | None,
         no_precision_filter: bool, precision_min_latency_umi: int | None,
         precision_lytic_programme_umi: int | None,
         eber_policy: str | None, no_eber_candidates: bool,
         read_support_attested: str | None) -> None:
    """Run rEBVeal statistical calling on a cell-gene count pickle.

    Needs --config. `rebveal run` does this step for you; use this command to
    call from a count pickle and cell annotation you built yourself
    (`rebveal build-pickle` or `build-counts`, then `annotate-cells`).
    Writes ebv_positive_cells.csv, positive_cells.csv, summary.json and
    v10_calibration.png to the output directory.
    """
    if not config_path and not cohort:
        raise click.UsageError("Either --config or --cohort is required")
    cmd = [sys.executable, str(_CALL_SCRIPT)]
    if config_path:
        cmd += ["--config", config_path]
    if cohort:
        cmd += ["--cohort", cohort]
    if out_dir:
        cmd += ["--outdir", out_dir]
    cmd += ["--fdr-t3", str(fdr_t3), "--fdr-t4", str(fdr_t4)]
    if threshold is not None:
        cmd += ["--threshold", str(threshold)]
    # Forwarded explicitly. `rebveal call` builds this argv by hand, so a flag
    # that is not listed here is silently unreachable from the CLI -- which is
    # exactly what happened to --eber-policy.
    if no_precision_filter:
        cmd += ["--no-precision-filter"]
    if precision_min_latency_umi is not None:
        cmd += ["--precision-min-latency-umi", str(precision_min_latency_umi)]
    if precision_lytic_programme_umi is not None:
        cmd += ["--precision-lytic-programme-umi",
                str(precision_lytic_programme_umi)]
    if eber_policy:
        cmd += ["--eber-policy", eber_policy]
    if no_eber_candidates:
        cmd += ["--no-eber-candidates"]
    if read_support_attested:
        cmd += ["--read-support-attested", read_support_attested]
    # One line, not two stacked tracebacks, when the caller exits nonzero.
    _run_checked(cmd, "rebveal call")


@main.command(name="annotate-cells")
@click.argument("sample_paths", nargs=-1)
@click.option("--cohort", required=True,
              help="Prefix for the output file names: <cohort>_ncount.csv and "
                   "<cohort>_metadata.csv. `rebveal call` reads the prefix "
                   "`rebveal`.")
@click.option("--out-dir", default=".", type=click.Path(), help="Directory for ncount and metadata CSVs")
def annotate_cells(sample_paths: tuple[str, ...], cohort: str, out_dir: str) -> None:
    """Marker-based B/non-B annotation from CellRanger filtered matrices.

    Pass SAMPLE,PATH pairs, where PATH is a filtered_feature_bc_matrix
    directory. Writes <cohort>_ncount.csv and <cohort>_metadata.csv
    (cell,is_b_cell). The marker-based labels are a starting point: for final
    analyses supply your own cell annotation with the `metadata:` key of a
    `rebveal run` config.
    """
    from rebveal._annotate_cells import annotate_sample

    os.makedirs(out_dir, exist_ok=True)
    nc = os.path.join(out_dir, f"{cohort}_ncount.csv")
    md = os.path.join(out_dir, f"{cohort}_metadata.csv")
    if not sample_paths:
        raise click.UsageError("at least one SAMPLE,PATH pair is required")
    for i, sp in enumerate(sample_paths):
        if "," not in sp:
            raise click.UsageError(f"expected SAMPLE,PATH but got {sp!r}")
        name, path = sp.split(",", 1)
        annotate_sample(name, path, nc, md, append=(i > 0))
    for produced in (nc, md):
        if not _nonempty(produced):
            raise click.ClickException(f"annotate-cells produced no rows in {produced}")
    click.secho(f"[rebveal annotate-cells] wrote {nc}, {md}", fg="green")


@main.command(name="run")
@click.option("--config", "config_path", required=True, type=click.Path(exists=True),
              help="Study config YAML. See docs/getting_started.md, and "
                   "examples/slurm/study_cohort.yaml for every key.")
@click.option("--force", is_flag=True,
              help="Redo every stage even if its output exists. Without it, "
                   "a rerun reuses the output of finished stages and logs "
                   "which ones it reused.")
@click.option("--skip-preflight", is_flag=True,
              help="Skip the input/tool preflight check. Only useful when a "
                   "stage's inputs are produced out-of-band.")
@click.option("--sample", "sample_name", default=None,
              help="Process only this sample from the config, writing to "
                   "<output_dir>/<name>/. Lets ONE cohort config drive a SLURM "
                   "array instead of one config per sample. The calls are "
                   "the same either way: the FDR correction is per sample.")
@click.option("--sample-index", "sample_index", type=int, default=None,
              help="Same as --sample but by 0-based position in the config's "
                   "`samples:` list, for $SLURM_ARRAY_TASK_ID. An index out "
                   "of range is an error.")
def run_cmd(config_path, force, skip_preflight, sample_name, sample_index):
    """End-to-end: Cell Ranger outs/ -> EBV+ calls (one command).

    Each sample's `cellranger_dir` in the config must be the Cell Ranger
    `outs/` directory itself: the one that directly contains
    `filtered_feature_bc_matrix/`. For `cellranger multi`, give the `outs/`
    that contains `per_sample_outs/`, or one sample's
    `per_sample_outs/<sample>/count/`. Only the filtered matrix is read; the
    Cell Ranger BAM is not needed.

    Runs a preflight check first: STAR and samtools on PATH, and every
    referenced FASTQ / STAR index / whitelist / cellranger_dir actually
    present, so a bad path is reported before any work starts.

    A rerun reuses the output of stages that already finished and logs one
    line per reused stage. Pass --force to redo them.
    """
    from rebveal import _run
    from rebveal._config_keys import keys_reported
    from rebveal._run import (load_run_config, preflight_run_config,
                              select_one_sample)

    _enable_run_logging()
    try:
        cfg = load_run_config(config_path)
    except (ValueError, KeyError) as exc:
        msg = str(exc)
        # Some loaders already name the file; do not say it twice.
        prefix = "" if msg.startswith(f"{config_path}:") else f"{config_path}: "
        raise click.ClickException(f"{prefix}{msg}") from None
    except OSError as exc:
        raise click.ClickException(f"cannot read config {config_path}: {exc}") from None

    if sample_name is not None and sample_index is not None:
        raise click.UsageError("pass --sample or --sample-index, not both.")
    if sample_name is not None or sample_index is not None:
        try:
            cfg = select_one_sample(cfg, name=sample_name, index=sample_index)
        except ValueError as exc:
            raise click.ClickException(str(exc)) from None
        click.echo(f"[rebveal run] single sample: {cfg['samples'][0]['name']} "
                   f"-> {cfg['output_dir']}")

    if not skip_preflight:
        problems = preflight_run_config(cfg)
        if problems:
            raise click.ClickException(
                "preflight found %d problem(s) in %s:\n  - %s"
                % (len(problems), config_path, "\n  - ".join(problems))
            )

    # `load_run_config` has reported the config's ignored keys. The call stage
    # is handed the same `pipeline:` block and must not report them again.
    with keys_reported():
        _run.run_pipeline(cfg, force=force)
    click.secho("[rebveal run] done", fg="green")


@main.command("merge")
@click.option("--arm", "arms", multiple=True, required=True, metavar="NAME=RUN_DIR",
              help="One per library arm, e.g. --arm gex=/path/run_gex "
                   "--arm eber=/path/run_eber. Repeat for each arm; repeat the "
                   "SAME arm name to pull that arm's samples from several run "
                   "directories (a sample found in two of them is an error).")
@click.option("--sample", "samples", multiple=True,
              help="Sample to merge. Repeat; omit to merge every sample present "
                   "in any arm.")
@click.option("--out-dir", required=True, type=click.Path(),
              help="Directory to write the merged per-sample pickles into. "
                   "Point `rebveal call` at this.")
def merge_cmd(arms: tuple, samples: tuple, out_dir: str) -> None:
    """Pool per-arm molecule tables into one two-stream table per sample.

    For samples with both a gene-expression (GEX) library and a targeted EBV
    (EBVseq) library made from the same cells. Each ARM is one of those
    libraries, run through `rebveal run` on its own. The two are
    complementary: the EBVseq size selection sends long cDNA to the GEX
    library and the short amplicon fraction to the EBV library, so a given
    molecule usually lands in one or the other, and pooling recovers more
    molecules than either library alone.

    Both libraries come from the same reverse-transcription reaction (EBVseq
    primers are added at RT), so a (barcode, UMI) seen in both is one
    physical molecule and is counted once. The command prints the overlap
    fraction; report it alongside any pooled number.
    """
    import json

    from rebveal._merge_arms import PICKLE_NAME, merge_sample
    from rebveal._two_stream import POOLABLE_ARMS

    run_dirs = {}
    for spec in arms:
        if "=" not in spec:
            raise click.ClickException(f"--arm expects NAME=RUN_DIR, got {spec!r}")
        name, _, path = spec.partition("=")
        name = name.strip().lower()
        if name not in POOLABLE_ARMS:
            raise click.ClickException(
                f"arm {name!r} is not poolable. Poolable arms share the cell "
                f"barcode and UMI space: {', '.join(POOLABLE_ARMS)}. TWIST run "
                "on gDNA or saliva has no cell barcodes and must not be merged.")
        p = Path(path.strip())
        if not p.is_dir():
            raise click.ClickException(f"--arm {name}: no such run directory: {p}")
        # An arm's samples are routinely split across run directories, so the
        # same arm name may be given more than once.
        run_dirs.setdefault(name, []).append(p)
    if len(run_dirs) < 2:
        raise click.ClickException("merge needs at least two distinct arms")

    wanted = list(samples)
    if not wanted:
        found = set()
        for dirs in run_dirs.values():
            for p in dirs:
                found |= {d.name for d in p.iterdir()
                          if d.is_dir() and (d / PICKLE_NAME).exists()}
        wanted = sorted(found)
    if not wanted:
        raise click.ClickException(
            f"no sample directory containing {PICKLE_NAME} in any arm")

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    all_stats = []
    for s in wanted:
        try:
            st = merge_sample(run_dirs, s, out)
        except FileNotFoundError as exc:
            click.echo(f"[rebveal merge] SKIP {s}: {exc}", err=True)
            continue
        except ValueError as exc:
            raise click.ClickException(str(exc))
        all_stats.append(st)
        by_arm = " ".join(f"{a}={n}" for a, n in sorted(st["molecules_by_arm"].items()))
        click.echo(
            f"[rebveal merge] {s}: {st['molecules_pooled']} molecules "
            f"({by_arm}), {st['molecules_corroborated']} in >1 arm "
            f"({100 * st['overlap_fraction']:.1f}%), {st['barcodes']} barcodes")
    if not all_stats:
        raise click.ClickException("merged nothing")
    with open(out / "merge_stats.json", "w") as fh:
        json.dump({"arms": {k: [str(x) for x in v] for k, v in run_dirs.items()},
                   "samples": all_stats}, fh, indent=2)
    click.echo(f"[rebveal merge] {len(all_stats)} samples -> {out}")


@main.command()
@click.argument("results", type=click.Path(exists=True))
@click.option("--min-version", default=None,
              help="Fail unless the result was produced by at least this "
                   "rebveal version, e.g. 1.14.0. Compared numerically, so "
                   "1.9.0 correctly sorts below 1.14.0.")
@click.option("--allow-unstamped", is_flag=True, default=False,
              help="Accept a result that has no provenance record (written "
                   "by a rebveal version that did not record one). Only the "
                   "missing record is excused: a version below --min-version "
                   "still fails.")
def verify(results: str, min_version: str | None, allow_unstamped: bool) -> None:
    """Report which rebveal version and reference produced a result set.

    RESULTS is a run's output directory, or its summary.json. Exits non-zero
    for a result set that carries no provenance record.
    """
    from rebveal.provenance import ProvenanceError, require_provenance

    try:
        prov = require_provenance(results, min_version=min_version,
                                  allow_unstamped=allow_unstamped)
    except ProvenanceError as exc:
        raise click.ClickException(str(exc)) from None

    git = prov.get("git") or {}
    dirty = " (DIRTY WORKING TREE)" if git.get("dirty") else ""
    click.echo(f"path:      {results}")
    click.echo(f"version:   {prov.get('rebveal_version') or 'UNSTAMPED'}")
    click.echo(f"algorithm: {prov.get('caller_algorithm', '-')}")
    click.echo(f"git:       {git.get('describe') or git.get('sha', '-')}{dirty}")
    click.echo(f"run (UTC): {prov.get('run_utc', '-')}")

    reference = prov.get("reference") or {}
    if reference:
        click.echo("reference:")
        for label, fingerprint in sorted(reference.items()):
            click.echo(f"  {label}: {fingerprint}")

    floor = prov.get("read_floor") or {}
    if floor:
        click.echo(f"read floor: min_reads_per_umi "
                   f"{floor.get('min_reads_per_umi', '-')}, unit "
                   f"{floor.get('read_support_unit', '-')}, counted from "
                   f"{floor.get('count_substrate', '-')}; min_latency_umi "
                   f"{floor.get('min_latency_umi', '-')}")
    elif not prov.get("unstamped"):
        click.echo("read floor: NOT RECORDED in this result. Check "
                   "pipeline.min_reads_per_umi in its config.")

    if prov.get("unstamped"):
        click.secho("UNSTAMPED: these calls cannot be attributed to a version.",
                    fg="red")
    else:
        click.secho("provenance OK", fg="green")


if __name__ == "__main__":
    main()
