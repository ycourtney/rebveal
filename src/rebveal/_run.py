"""End-to-end orchestrator: Cell Ranger outs/ -> EBV+ calls, one command."""
from __future__ import annotations
import warnings
import json
import csv, gzip, logging, os, pickle, shutil, subprocess, sys
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple
import yaml

from rebveal._resources import (auto_bam_sort_ram, auto_threads,
                                check_python_imports, check_tool)

logger = logging.getLogger(__name__)

#: The caller's own fallback latency panel. This constant exists to stay
#: byte-identical to `_call_internal._DEFAULT_CONFIG_LATENCY_GENES` (pinned by
#: tests/test_run.py) -- it is what a bare `rebveal call --config` uses when a
#: YAML omits `latency_genes`. It is NOT what `rebveal run` defaults to; see
#: `EBER_GENES` and `DEFAULT_EBER_POLICY` below.
#: BART-locus ORFs. NOT optional, and not a marginal addition.
#:
#: In latency 0 and I -- the states that dominate the in vivo reservoir -- the ONLY
#: polyadenylated EBV transcript is the BART primary transcript. EBERs are Pol III and
#: invisible to poly-dT; EBNA1 is low-copy and its GAr is masked. So without these three
#: genes the panel cannot score the quiet reservoir at all, at any threshold.
#:
#: Measured on one hybrid-capture library (star_RESCUE, >=2 UMI, ALL exons,
#: strand-aware, smallest-containing-feature): adding BART raised the cells the
#: panel could score more than fourfold. Count every exon when checking this;
#: a first-exon-per-gene parse understates it, since A73 alone has 4 exons
#: spanning 157,110-160,323.
#:
#: BART is also the most strain-robust part of the panel. Across 23 patient
#: sLCL genomes, RPMS1 and EBER1 carry 0 variants/kb and BARF0 1-6, including
#: in the four type 2 samples -- while LMP1, also in this panel, is the single
#: most divergent gene in the genome (median 18.1/kb, max 47.4).
#:
#: The packaged GTFs annotate the locus as ONE gene, `BART`. RPMS1/A73/BARF0
#: are three ORFs on a single spliced transcript whose blocks overlap -- A73's
#: fourth exon sits entirely inside the BARF0 block -- so annotating them
#: separately credited one molecule to two genes: 7.7% of one primary-cell library's
#: BART-region molecules and 1.2% of LCL2's. Correcting the exon model then gained 373
#: cells on LCL2 (+9.8%) after that double-count was removed.
#:
#: All four names are listed so the panel works against an older GTF too. Only
#: one naming scheme exists in any single GTF, so the union never double-counts.
BART_GENES = ["BART", "RPMS1", "A73", "BARF0"]

#: The SAME locus under two names, and which one appears depends on the
#: substrate. The packaged GTFs say `EBNA-LP_exon`; the star_RESCUE GTF -- what
#: hybrid-capture per-cell calls run on -- says `EBNA-LP_locus` and carries
#: 36 exons under it. The panel named only the first, so on the cohort's own
#: substrate it asked for a gene that did not exist, matched nothing, and
#: reported no error. Measured cost: 4.2% of true positives.
#:
#: Both are listed for the same reason the legacy BART ORF names are: exactly
#: one of them exists in any given GTF, so the union cannot double-count. That
#: invariant is asserted in tests/test_panel_gtf_agreement.py.
EBNA_LP_ALIASES = ["EBNA-LP_exon", "EBNA-LP_locus"]

#: The LMP2 locus under its three names. `LMP2_TRfusion` exists ONLY on the
#: star_RESCUE build, which carries the extra V01555_TRJUNC contig; the packaged
#: NC_007605 and V01555.2 builds have no such contig and never will. Declaring it
#: an alias sibling rather than a bare panel entry does two jobs at once:
#:   * `check_panel_against_gtf` counts the group satisfied when ANY member is
#:     present, so the other two builds do not emit a permanent false "missing"
#:     warning -- which is how a guard gets trained out of usefulness.
#:   * locus counting collapses it onto LMP2, so a cell with one TR-crossing read
#:     and ten LMP2A reads counts ONE latency locus, not two. Otherwise the
#:     precision filter's >=2-loci clause and the HIGH tier both inflate.
#: It stays a DISTINCT gene for evidence purposes: it is the only marker in the
#: build that can only exist in a circularised episome.
LMP2_ALIASES = ["LMP2A", "LMP2B", "LMP2_TRfusion"]

_DEF_LATENCY = (["BYRF1_EBNA2","EBNA1","EBER1","EBER2"] + EBNA_LP_ALIASES
                + ["EBNA3A","EBNA3B","EBNA3C","LMP1"] + LMP2_ALIASES + BART_GENES)


#: Names that are MUTUALLY EXCLUSIVE spellings of one gene: exactly one member
#: appears in any given GTF, which is what makes listing them all in the panel
#: safe from double-counting. Asserted per build in tests/test_panel_gtf_agreement.
_EXCLUSIVE_NAME_ALIASES = (frozenset(EBNA_LP_ALIASES), frozenset(BART_GENES))

#: Members of one LOCUS, for the purpose of "is this panel entry dead on this
#: build". Superset of the above: LMP2A/LMP2B/LMP2_TRfusion are distinct genes
#: that CO-EXIST, so they are emphatically not mutually exclusive spellings --
#: conflating the two ideas asserts a property LMP2 does not have.
_PANEL_ALIAS_GROUPS = _EXCLUSIVE_NAME_ALIASES + (frozenset(LMP2_ALIASES),)


def check_panel_against_gtf(panel, gtf_genes):
    """Panel entries that match no gene in the GTF, after collapsing aliases.

    A panel gene absent from the GTF in use scores a silent zero -- no error, no
    warning, just a gene that never fires. That is the failure mode this project
    has lost the most time to, so a run must announce it rather than discover it
    months later.

    Args:
        panel: The latency (or lytic) gene names being scored.
        gtf_genes: Every ``gene_name`` present in the GTF actually in use.

    Returns:
        Panel entries with no match and no matching alias sibling, in order.
    """
    def _norm(name: str) -> str:
        """Collapse separator style so BSLF2/BMLF1 == BSLF2_BMLF1."""
        return name.replace("/", "_")

    present = set(gtf_genes)
    present_norm = {_norm(g) for g in present}
    #: A panel entry may also name ONE member of a fused ORF pair.
    present_parts = {p for g in present for p in _norm(g).split("_") if p}
    missing = []
    for gene in panel:
        if gene in present or _norm(gene) in present_norm:
            continue
        if _norm(gene) in present_parts:
            continue
        group = next((g for g in _PANEL_ALIAS_GROUPS if gene in g), None)
        if group and (group & present):
            continue
        missing.append(gene)
    return missing
_DEF_LYTIC = ["BZLF1","BRLF1","BHLF1"]

#: EBER1/EBER2. In this dataset EBER reads are a BULK AMPLICON: they carry
#: EBER1's own sequence where the cell barcode belongs, so they were never
#: single-cell evidence at all. They are also an ambient magnet -- the highest
#: per-cell coverage of any EBV locus in an ambient-dominated droplet run.
#: `_call_internal.py` weights them 10, the highest of any gene, and will
#: return `Latency_I` on EBER-alone evidence. Excluding them from the default
#: panel is the only lever available on this side of the module boundary.
EBER_GENES: Tuple[str, ...] = ("EBER1", "EBER2")

#: The policy `rebveal run` falls back to when a config names no library prep
#: it knows (a raw dict handed to `run_pipeline`), and the default for every
#: enriched prep. Since 1.18.0 it is NOT the default for a standard library:
#: `default_eber_policy` returns "include" for `library_prep: none`.
#:
#: "exclude" is right for TWIST/EBVseq panels (EBER there is a bulk amplicon
#: carrying EBER1's own first 16 bp in the barcode slot) and wrong for plain
#: 5' GEX, where EBER is the best per-cell marker: ~10^6-10^7 copies per
#: infected cell, and in latency 0/I much of what a cell transcribes at all.
#:
#: Measured cost of the wrong value, on Younis 2025 (5' v2 GEX) realigned on
#: correct substrate: 23.19 EBV+ B cells per 10K with EBER, 0.43 without.
#:
#: Either way `rebveal._eber_policy.detect_eber_amplicon` runs at pickle-build
#: time, and `_assert_eber_policy_matches_data` checks the policy against its
#: verdict in both directions: an exclude over genuine EBER stops the run, an
#: include over an amplicon puts a caveat on the answer file.
#:
#: `rebveal call` run by itself has no library prep to read and still
#: defaults to "exclude" (`_call_internal.DEFAULT_EBER_POLICY`).
DEFAULT_EBER_POLICY = "exclude"
_EBER_POLICIES = ("exclude", "include")


def default_eber_policy(library_prep: Optional[str]) -> str:
    """The `eber_policy` used when the config does not set one.

    Since 1.18.0 the default follows the library. Plain 10x GEX
    (`library_prep: none`) defaults to ``"include"``: EBER there is genuine
    per-cell signal and the most abundant EBV RNA in a latently infected cell,
    so leaving it out misses real cells. Every enriched prep keeps
    ``"exclude"``, because EBER in those libraries can arrive as a bulk
    amplicon that carries no cell barcode. An explicit `eber_policy:` always
    wins.

    Args:
        library_prep: The config's `library_prep` value, or None when the
            caller has no prep (a raw dict handed to `run_pipeline`).

    Returns:
        ``"include"`` for ``"none"``, otherwise ``"exclude"``.
    """
    return "include" if library_prep == "none" else DEFAULT_EBER_POLICY

def resolve_configured_eber_policy(cfg: Dict) -> Tuple[str, str]:
    """Settle the one effective `eber_policy` of a run config, in place.

    The key is accepted at the top level and, for configs written for
    `rebveal call`, under `pipeline:`. The caller reads the `pipeline:` copy
    first, so a run that resolved one value while the caller used the other
    reported one policy and applied another. After this call the top-level
    key holds the policy and `pipeline:` holds none.

    Args:
        cfg: The run config. `eber_policy` and `eber_policy_source` are set
            and `pipeline.eber_policy` is removed.

    Returns:
        `(policy, source)`; source is ``"config"`` when the user wrote the
        policy and ``"default"`` when it came from `library_prep`.

    Raises:
        ValueError: The two locations disagree, or the value is not one of
            `_EBER_POLICIES`.
    """
    pipe = cfg.get("pipeline") if isinstance(cfg.get("pipeline"), dict) else {}
    if "eber_policy" in pipe:
        nested = pipe["eber_policy"]
        if "eber_policy" in cfg and cfg["eber_policy"] != nested:
            raise ValueError(
                f"eber_policy is set twice and the values differ: "
                f"eber_policy: {cfg['eber_policy']!r} at the top level and "
                f"pipeline.eber_policy: {nested!r}. Keep one. The top level "
                "is where `rebveal run` reads it.")
        cfg["eber_policy"] = nested
        del pipe["eber_policy"]
    if "eber_policy" in cfg:
        source = (cfg.get("eber_policy_source")
                  if cfg.get("eber_policy_source") in ("default", "config")
                  else "config")
    else:
        cfg["eber_policy"] = default_eber_policy(cfg.get("library_prep"))
        source = "default"
        logger.info("eber_policy not set; using %r, the default for "
                    "library_prep: %s", cfg["eber_policy"], cfg.get("library_prep"))
    if cfg["eber_policy"] not in _EBER_POLICIES:
        raise ValueError(
            f"eber_policy must be one of {list(_EBER_POLICIES)}, got "
            f"{cfg['eber_policy']!r}")
    cfg["eber_policy_source"] = source
    return cfg["eber_policy"], source


def _check_eber_candidates_setting(cfg: Dict) -> None:
    """`pipeline.eber_candidates` is a switch: true or false, nothing else."""
    pipe = cfg.get("pipeline") if isinstance(cfg.get("pipeline"), dict) else {}
    value = pipe.get("eber_candidates")
    if value is not None and not isinstance(value, bool):
        raise ValueError(
            f"pipeline.eber_candidates must be true or false, got {value!r}.")


def _check_read_support_attested(cfg: Dict) -> None:
    """`pipeline.read_support_attested` takes one value; see `_read_support`."""
    from rebveal._read_support import ATTEST_KEY, validate_attestation
    pipe = cfg.get("pipeline") if isinstance(cfg.get("pipeline"), dict) else {}
    try:
        validate_attestation(pipe.get(ATTEST_KEY))
    except ValueError as exc:
        raise ValueError(f"pipeline.{exc}") from exc


def _assert_default_include_fits_libraries(cfg: Dict) -> None:
    """Refuse a DEFAULTED include when a sample is not a standard library.

    `library_prep: none` defaults `eber_policy` to include, which is right
    for standard gene expression. A sample that declares another `library:`
    or `enriched: true` is an enriched library inside such a config, and EBER
    in an enriched library can be a bulk amplicon with no real cell barcode.
    Nobody chose include for it, so the config has to.

    Raises:
        ValueError: Naming the samples, when the policy was defaulted.
    """
    if (cfg.get("eber_policy_source") != "default"
            or cfg.get("library_prep") != "none"):
        return
    odd = [str(s.get("name")) for s in cfg.get("samples") or []
           if isinstance(s, dict)
           and ((s.get("library") or "gex") != "gex" or s.get("enriched") is True)]
    if odd:
        raise ValueError(
            f"eber_policy is not set, and with library_prep: none it would "
            f"default to 'include', but {len(odd)} sample(s) are not standard "
            f"gene-expression libraries: {', '.join(odd)}. EBER in an "
            "enriched library can be a bulk amplicon that carries no real "
            "cell barcode, and counting it would call cells on an artifact. "
            "Set `eber_policy: exclude` or `eber_policy: include` at the top "
            "level of the config so the choice is yours.")


#: `rebveal run`'s default latency panel: the caller's list minus EBER.
_DEF_LATENCY_NO_EBER = [g for g in _DEF_LATENCY if g not in EBER_GENES]

# Columns `_call_internal.py` recognizes for B-cell / celltype labeling
# (see its `bcell_col` / `broad_celltype_col` resolution). If a user-supplied
# `--metadata` file has none of these, `_call_internal.py` silently falls
# back to `all_are_bcells = True` -- every cell (B or not) gets treated as a
# B cell, which quietly wrecks specificity. Fail fast instead.
_RECOGNIZED_CELLTYPE_COLS = {"is_b_cell", "is_bcell", "broad_celltype", "celltype"}

# Columns holding an explicit boolean B-cell flag (checked first by
# `_call_internal.py`, so a file carrying one needs no label translation).
_BOOL_BCELL_COLS = ("is_b_cell", "is_bcell")
# Columns holding a free-text cell-type LABEL.
_LABEL_CELLTYPE_COLS = ("broad_celltype", "celltype")

# --------------------------------------------------------------------------- #
# Cell-type label vocabulary
#
# `_call_internal.py:911` accepts exactly three literals -- 'B_cell',
# 'Plasma_cell', 'Plasma' -- and when NO column matches at all it silently
# sets `all_are_bcells = True`, putting every T cell, monocyte and platelet in
# the B-cell denominator. Standard Azimuth PBMC labels ("B naive", "B
# intermediate", "B memory", "Plasmablast") match none of the three, so a
# colleague handing over a perfectly normal Azimuth annotation gets either
# zero B cells or, one column rename away, every cell called a B cell.
#
# We can't change that literal list (another team owns the file), so we
# translate here instead: a metadata file carrying a LABEL column is rewritten
# with derived `is_b_cell` / `is_t_cell` boolean columns, which
# `_call_internal.py` prefers over the label column anyway. Matching is
# case-insensitive and substring/token based.
# --------------------------------------------------------------------------- #

#: Substrings that identify the B lineage, including antibody-secreting cells.
#: "plasma" covers Plasma / Plasma_cell / Plasmablast / plasma cell in one go;
#: the plasmacytoid-DC false friend is excluded ahead of this check.
_B_LINEAGE_SUBSTRINGS = (
    "b_cell", "b cell", "b-cell", "bcell",
    "plasma",
    "germinal center", "germinal centre", "gc b",
    "memory b", "naive b", "atypical b", "transitional b", "activated b",
    "lymphoblastoid",
)
#: Token-level B labels (Azimuth L2 puts the lineage token first: "B naive").
_B_LINEAGE_TOKENS = ("b", "b_cell", "bcell", "plasmablast", "plasma", "plasmacell")
#: "plasmacytoid dendritic cell" contains "plasma" but is NOT B lineage.
#: "pdc" is matched as a whole TOKEN, not a substring, so a hypothetical
#: "PDCD1+ B cell" is not misrouted.
_PLASMA_FALSE_FRIEND_SUBSTRINGS = ("plasmacytoid",)
_PLASMA_FALSE_FRIEND_TOKENS = ("pdc", "asdc")

#: Substrings identifying the T lineage (used to fill `is_t_cell`).
_T_LINEAGE_SUBSTRINGS = (
    "t_cell", "t cell", "t-cell", "tcell", "cd4", "cd8", "treg", "mait",
    "gdt", "dnt", "thymocyte",
)
_T_LINEAGE_TOKENS = ("t", "t_cell", "tcell")

#: Everything else we recognise as a legitimate, non-B annotation. A label
#: matching NONE of these vocabularies is what triggers the hard failure --
#: it means the column holds cluster ids or some private scheme, and silently
#: calling all of it non-B would be just as wrong as calling it all B.
_OTHER_KNOWN_SUBSTRINGS = (
    "nk", "ilc", "innate lymphoid",
    "mono", "macrophage", "mdc", "cdc", "dendritic", "dc", "plasmacytoid",
    "neutrophil", "eosinophil", "basophil", "granulocyte", "mast",
    "platelet", "megakaryocyte", "eryth", "rbc", "hspc", "progenitor",
    "stem", "myeloid", "lymphoid", "doublet", "unknown", "unassigned",
    "other", "ambiguous", "debris", "epithelial", "endothelial",
    "fibroblast", "stromal", "neuron", "glia", "astrocyte", "microglia",
)


def _norm_label(label: str) -> str:
    """Lowercase, strip quotes/whitespace, collapse separators to spaces."""
    return label.strip().strip('"\'').lower().replace("-", " ").replace(".", " ")


def classify_celltype_label(label: str) -> str:
    """Classify a free-text cell-type label as ``'B'``, ``'T'``, ``'other'`` or ``'unknown'``.

    Case-insensitive, substring/token based, so the standard Azimuth PBMC
    vocabulary ("B naive", "B intermediate", "B memory", "Plasmablast") lands
    in the B lineage where `_call_internal.py`'s three exact literals miss it.

    Args:
        label: A raw value from a `broad_celltype` / `celltype` column.

    Returns:
        ``'B'`` (B lineage, incl. plasmablasts and plasma cells), ``'T'``,
        ``'other'`` (recognised but not B or T), or ``'unknown'`` (matched no
        vocabulary at all -- the caller should treat this as a hard error).
    """
    norm = _norm_label(label)
    if not norm:
        return "unknown"
    tokens = [t for t in norm.replace("_", " ").split() if t]

    # pDC first: "plasmacytoid dendritic cell" would otherwise match "plasma".
    if any(ff in norm for ff in _PLASMA_FALSE_FRIEND_SUBSTRINGS):
        return "other"
    if any(t in _PLASMA_FALSE_FRIEND_TOKENS for t in tokens):
        return "other"
    if any(s in norm for s in _B_LINEAGE_SUBSTRINGS):
        return "B"
    if any(t in _B_LINEAGE_TOKENS for t in tokens):
        return "B"
    if any(s in norm for s in _T_LINEAGE_SUBSTRINGS):
        return "T"
    if any(t in _T_LINEAGE_TOKENS for t in tokens):
        return "T"
    if any(s in norm for s in _OTHER_KNOWN_SUBSTRINGS):
        return "other"
    return "unknown"


def _validate_user_metadata(path: str) -> None:
    """Validate a user `--metadata` file's celltype column and vocabulary.

    Two failure modes, both previously silent:

    1. No recognised celltype column at all -- `_call_internal.py` falls back
       to `all_are_bcells = True` and every cell in the run becomes a B cell.
    2. A recognised LABEL column whose values match no known vocabulary (e.g.
       raw cluster ids). `_call_internal.py` compares against three exact
       literals, so every such label lands in the non-B set without comment;
       for a study whose finding is EBV enrichment in the ASC compartment,
       that quietly moves the signal cells into the null.

    Raises:
        ValueError: On either.
    """
    with open(path, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        label_col = next((c for c in _LABEL_CELLTYPE_COLS if c in fields), None)
        has_bool = any(c in fields for c in _BOOL_BCELL_COLS)
        labels = {row[label_col] for row in reader} if label_col else set()

    if not _RECOGNIZED_CELLTYPE_COLS.intersection(fields):
        raise ValueError(
            f"`metadata:` file {path!r} has no cell-type column (header: "
            f"{fields}). Add one of {sorted(_RECOGNIZED_CELLTYPE_COLS)}: "
            "`is_b_cell` holds TRUE/FALSE, `celltype` holds labels. Without "
            "it every cell in the file would be treated as a B cell, and "
            "calls in non-B cells could not be recognised as false positives."
        )
    if has_bool or label_col is None:
        return

    classified = {lbl: classify_celltype_label(lbl) for lbl in labels}
    unknown = sorted(lbl for lbl, kind in classified.items() if kind == "unknown")
    if unknown:
        raise ValueError(
            f"`metadata:` file {path!r}: column {label_col!r} holds "
            f"{len(unknown)} label(s) rebveal does not recognise as a cell "
            f"type: {unknown[:10]}{' ...' if len(unknown) > 10 else ''}. "
            "An unrecognised label would be counted as a non-B cell, so B or "
            "plasma cells under such a label would be left out of calling and "
            "used as negatives. Rename the labels to standard cell-type names "
            "(Azimuth PBMC labels work), or add an explicit `is_b_cell` "
            "TRUE/FALSE column."
        )
    if not any(kind == "B" for kind in classified.values()):
        raise ValueError(
            f"`metadata:` file {path!r}: column {label_col!r} contains no "
            f"B or plasma cell label (saw {sorted(labels)[:10]}). rebveal calls "
            "EBV+ cells among B-lineage cells, so there would be no cell to "
            "call. Check the label names, or add an `is_b_cell` TRUE/FALSE "
            "column."
        )


def _metadata_reference(samples: Sequence[dict]) -> Dict[str, set]:
    """Barcodes each sample's metadata rows should line up with.

    The sample's own Cell Ranger filtered barcodes, unless it names a
    `paired_cellranger_dir`: an enriched library calls few of its own cells,
    and labels exported from the paired GEX object are right to cover the
    paired run's cells instead. A sample whose matrix cannot be read is left
    out and is then checked by name only.

    Args:
        samples: The `samples` entries to resolve.

    Returns:
        ``{sample name: set of bare barcodes}``.
    """
    from rebveal._capture_mode import read_cell_barcodes

    out: Dict[str, set] = {}
    for s in samples:
        try:
            source = s.get("paired_cellranger_dir") or s["cellranger_dir"]
            found = matrix_dir(source, s["name"])
            if found:
                out[s["name"]] = set(read_cell_barcodes(str(found)))
        except (KeyError, OSError):
            continue
    return out


def _paired_reference_dirs(samples: Sequence[dict]) -> Dict[str, str]:
    """``{sample: matrix dir of its paired GEX run}`` for the caller config."""
    out: Dict[str, str] = {}
    for s in samples:
        paired = s.get("paired_cellranger_dir")
        if not paired:
            continue
        try:
            found = matrix_dir(paired, s.get("name"))
        except (FileNotFoundError, OSError):
            found = None
        if found:
            out[s["name"]] = str(found)
    return out


def _metadata_id_problems(path: str, samples: Sequence[dict],
                          cohort: Optional[Sequence[str]] = None,
                          allow_unmatched: bool = False) -> List[str]:
    """Check that a user `metadata:` table's cell IDs will join, before aligning.

    The IDs are read exactly as the caller will read them and compared, per
    sample, with the barcodes of that sample's Cell Ranger filtered matrix (or
    of its paired GEX run, see :func:`_metadata_reference`).

    Args:
        path: The user's metadata CSV.
        samples: The `samples` entries this invocation processes.
        cohort: Every sample name the config lists, when `samples` is one
            sample selected from a larger config. A bare barcode is assigned
            to a sample only when the CONFIG has exactly one.
        allow_unmatched: The config sets `pipeline.metadata_allow_unmatched`.

    Returns:
        One problem line if the table cannot join, else an empty list.
    """
    from rebveal._cell_keys import (CellJoinError, CellKeyReader,
                                    check_table_join, read_table_keys)

    entries = [s for s in samples if isinstance(s, dict) and s.get("name")]
    reader = CellKeyReader([s["name"] for s in entries],
                           f"metadata table {path}", cohort=cohort)
    reference = {(name, bc) for name, bcs in _metadata_reference(entries).items()
                 for bc in bcs}
    paired = any(s.get("paired_cellranger_dir") for s in entries)
    try:
        check_table_join(
            reader, read_table_keys(path, reader), reference,
            "the Cell Ranger filtered barcodes"
            + (" (of the paired GEX run where one is set)" if paired else ""),
            allow_unmatched=allow_unmatched)
    except CellJoinError as exc:
        return [str(exc)]
    return []


def _normalize_metadata(src: str, dst: str) -> None:
    """Copy `src` to `dst`, adding derived `is_b_cell` / `is_t_cell` columns.

    `_call_internal.py` resolves `is_b_cell`/`is_bcell` BEFORE
    `broad_celltype`/`celltype`, so emitting explicit booleans is a
    non-invasive way to make its three-literal comparison see the right cells
    while leaving every original column intact. A file that already carries a
    boolean column is copied byte-for-byte (its author was explicit; don't
    second-guess them).
    """
    with open(src, newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        fields = list(reader.fieldnames or [])
        label_col = next((c for c in _LABEL_CELLTYPE_COLS if c in fields), None)
        if any(c in fields for c in _BOOL_BCELL_COLS) or label_col is None:
            shutil.copy(src, dst)
            return
        rows = list(reader)

    out_fields = fields + [c for c in ("is_b_cell", "is_t_cell") if c not in fields]
    counts = {"B": 0, "T": 0, "other": 0}
    os.makedirs(os.path.dirname(os.path.abspath(dst)), exist_ok=True)
    with open(dst, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_fields)
        writer.writeheader()
        for row in rows:
            kind = classify_celltype_label(row.get(label_col, ""))
            counts[kind] = counts.get(kind, 0) + 1
            row["is_b_cell"] = "TRUE" if kind == "B" else "FALSE"
            row["is_t_cell"] = "TRUE" if kind == "T" else "FALSE"
            writer.writerow(row)
    logger.info(
        "metadata: translated %r -> is_b_cell/is_t_cell (%d B, %d T, %d other)",
        label_col, counts["B"], counts["T"], counts["other"],
    )


def _fill_scanner_cell_flags(scanner_csv: str, metadata_csv: str,
                             samples: Sequence[str],
                             cohort: Optional[Sequence[str]] = None) -> int:
    """Fill `is_known_cell` / `is_b_cell` in `splice/splice_scanner.csv`.

    The splice scan runs before any cell label exists, so it writes both
    columns as False for every barcode, including the cells that are later
    called. Nothing reads them back (the caller joins on `cell_key`), so this
    only makes the file say what its header promises: `is_known_cell` is "the
    barcode is a cell in the metadata table", `is_b_cell` is "and it is
    labelled B lineage and not excluded".

    Args:
        scanner_csv: The scanner table to rewrite in place.
        metadata_csv: The run's final `rebveal_metadata.csv`.
        samples: Sample names of this invocation.
        cohort: Every sample name of the study config.

    Returns:
        The number of scanner rows that are known cells. 0 when either file
        is missing or the metadata has no boolean B-cell column.
    """
    from rebveal._cell_keys import (CSV_ENCODING, CellJoinError, CellKeyReader,
                                    find_id_columns)

    if not (os.path.exists(scanner_csv) and os.path.exists(metadata_csv)):
        return 0
    known, b_cells = set(), set()
    reader = CellKeyReader(list(samples), "metadata table", cohort=cohort)
    try:
        with open(metadata_csv, newline="", encoding=CSV_ENCODING) as f:
            rows = csv.DictReader(f)
            fields = rows.fieldnames or []
            ids = find_id_columns(fields, "metadata table")
            b_col = next((c for c in _BOOL_BCELL_COLS if c in fields), None)
            if b_col is None:
                return 0
            for row in rows:
                key = ids.key(row, reader)
                known.add(key)
                excluded = (row.get("exclude") or "").strip('"').strip().upper()
                if excluded in ("TRUE", "1"):
                    continue
                if (row[b_col] or "").strip('"').strip().upper() in ("TRUE", "1"):
                    b_cells.add(key)
    except CellJoinError:
        return 0
    with open(scanner_csv, newline="") as f:
        rows = csv.DictReader(f)
        fields = rows.fieldnames or []
        table = list(rows)
    if not {"sample", "barcode", "is_known_cell", "is_b_cell"} <= set(fields):
        return 0
    for row in table:
        key = (row["sample"], row["barcode"])
        row["is_known_cell"] = key in known
        row["is_b_cell"] = key in b_cells
    tmp = scanner_csv + ".tmp"
    with open(tmp, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(table)
    os.replace(tmp, scanner_csv)
    return sum(1 for row in table if row["is_known_cell"])


def _apply_eber_policy(latency_genes: Sequence[str], policy: str) -> List[str]:
    """Return `latency_genes` with EBER removed when `policy` is 'exclude'."""
    if policy != "exclude":
        return list(latency_genes)
    kept = [g for g in latency_genes if g not in EBER_GENES]
    dropped = [g for g in latency_genes if g in EBER_GENES]
    if dropped:
        logger.warning(
            "eber_policy=exclude: dropped %s from latency_genes. EBER reads in "
            "this substrate are a bulk amplicon (EBER1's own sequence sits where "
            "the cell barcode belongs), so they were never single-cell evidence. "
            "Set eber_policy: include to keep them.",
            dropped,
        )
    return kept


#: Config keys `run_pipeline` dereferences directly. Without this check the
#: What to do about a missing top-level input, appended to the preflight line.
_MISSING_INPUT_HINT = {
    "star_index": (". Download the packaged host+EBV index with "
                   "`rebveal fetch-index --out DIR`, or build one with "
                   "`rebveal build-index --host-fasta ...`"),
    "whitelist": (". Use the 10x barcode whitelist for your chemistry; it ships "
                  "with Cell Ranger under lib/python/cellranger/barcodes/"),
}

#: first thing a colleague sees for a one-key typo is `KeyError: 'samples'`.
_REQUIRED_TOP_LEVEL = ("output_dir", "samples")
_REQUIRED_PER_SAMPLE = ("name", "cellranger_dir")


def _require_config_keys(cfg: Dict, source: str = "config") -> None:
    """Raise a named `ValueError` for any missing required key.

    Reports every problem at once rather than one `KeyError` per round trip.
    """
    problems: List[str] = []
    for key in _REQUIRED_TOP_LEVEL:
        if not cfg.get(key):
            problems.append(f"missing required key {key!r}")
    samples = cfg.get("samples")
    if samples is not None and not isinstance(samples, list):
        problems.append("'samples' must be a list of sample entries")
    elif isinstance(samples, list):
        for i, s in enumerate(samples):
            if not isinstance(s, dict):
                problems.append(f"samples[{i}] must be a mapping, got {type(s).__name__}")
                continue
            for key in _REQUIRED_PER_SAMPLE:
                if not s.get(key):
                    problems.append(f"samples[{i}] missing required key {key!r}")
    if problems:
        raise ValueError(f"{source}: " + "; ".join(problems))


def preflight_run_config(cfg: Dict) -> List[str]:
    """Check everything `rebveal run` needs BEFORE spending hours on STAR.

    Without this, a nonexistent FASTQ / index / whitelist surfaces hours later
    as a `CalledProcessError` raised from inside a subprocess, with the actual
    cause buried in a STAR log.

    Args:
        cfg: A config as returned by :func:`load_run_config`.

    Returns:
        A list of human-readable problems, one per problem, empty when the
        config is runnable. Returning rather than raising lets the caller show
        ALL of them at once.
    """
    problems: List[str] = []
    try:
        _require_config_keys(cfg)
    except ValueError as exc:
        return [str(exc)]

    # Being on PATH is not the same as being RUNNABLE. On a cluster this is the
    # difference that matters: a module can put samtools on PATH while its
    # shared libraries are missing on that particular node, and it then dies
    # with `error while loading shared libraries: libcrypto.so.10` at exit 127
    # -- observed on a cluster AFTER a 7-minute STAR run had already succeeded, and it
    # would land the same way at the end of a 20-hour one. So actually execute
    # each tool.
    for tool, why in (("STAR", "alignment"), ("samtools", "BAM indexing/subsetting")):
        problem = check_tool(tool, why)
        if problem:
            problems.append(problem)

    # The same trap one layer up: a venv can hold numpy while a library numpy
    # links against is missing on this node. Every late stage imports lazily,
    # so without this the run dies after the alignment instead of before it.
    problems.extend(check_python_imports())

    for key, what in (("star_index", "STAR genome index directory"),
                      ("whitelist", "10x barcode whitelist")):
        value = cfg.get(key)
        if not value:
            problems.append(f"config key {key!r} is empty ({what})")
        elif not os.path.exists(value):
            problems.append(f"{key}: {what} does not exist: {value}"
                            + _MISSING_INPUT_HINT.get(key, ""))

    star_index = cfg.get("star_index")
    if star_index and os.path.isdir(star_index):
        missing = [f for f in ("SA", "Genome", "chrName.txt")
                   if not os.path.exists(os.path.join(star_index, f))]
        if missing:
            problems.append(
                f"star_index: {star_index} is not a complete STAR index "
                f"(missing {missing}); rebuild with `rebveal build-index`"
            )
        # A fetched index whose download or unpack was interrupted can hold
        # every expected file and still be truncated.
        from rebveal._fetch_index import incomplete_fetch_hint
        unfinished = incomplete_fetch_hint(star_index)
        if unfinished:
            # A warning, not a stop: an index unpacked by hand beside the
            # manifest looks the same and is complete.
            logger.warning("%s", unfinished)
            warnings.warn(unfinished, UserWarning, stacklevel=2)
        # `library_prep: twist` reads NC_007605 coordinates. Found here and not
        # after extraction, where it surfaced as a traceback.
        if str(cfg.get("capture_mode", "")) == "hyb" and not missing:
            try:
                _assert_hyb_index(star_index)
            except ValueError as exc:
                problems.append(f"star_index: {exc}")

    for i, s in enumerate(cfg.get("samples") or []):
        if not isinstance(s, dict):
            continue
        name = s.get("name", f"samples[{i}]")
        for key in ("r1", "r2"):
            value = s.get(key)
            if not value:
                problems.append(f"{name}: {key} is not set (raw sequencer FASTQ)")
            elif not os.path.exists(value):
                problems.append(f"{name}: {key} does not exist: {value}")
        cr = s.get("cellranger_dir")
        if cr and not os.path.isdir(cr):
            problems.append(f"{name}: cellranger_dir does not exist: {cr}")
        elif cr:
            # Accepts `cellranger count` AND `cellranger multi` layouts; see
            # `matrix_dir`. A multi run whose sample cannot be identified raises
            # rather than guessing, so surface that as a config problem here
            # instead of hours into the run.
            try:
                if matrix_dir(cr, s.get("name")) is None:
                    problems.append(
                        f"{name}: {cr} has no filtered_feature_bc_matrix/ "
                        "(cellranger count) nor per_sample_outs/<sample>/count/"
                        "sample_filtered_feature_bc_matrix/ (cellranger multi) "
                        "-- cellranger_dir must be the outs/-equivalent directory"
                    )
            except FileNotFoundError as exc:
                problems.append(f"{name}: {exc}")

        # A capture-enriched library cannot call its own cells: enrichment
        # strips the host mRNA a cell caller needs. Warn HERE, before hours of
        # alignment, not after. Measured on one hybrid-capture library: its own
        # calls gave 11,949 cells against the paired GEX's 32,527, roughly
        # doubling the reported rate and discarding real EBV+ cells as ambient.
        pd = s.get("paired_cellranger_dir")
        if _is_host_depleted(s, cfg) and not pd:
            warnings.warn(
                f"{name}: enriched library with no `paired_cellranger_dir`. "
                "Its own cell calls will be used, so the denominator is too "
                "small and the reported rate will be INFLATED. Set "
                "`paired_cellranger_dir` to the same-emulsion poly-dT run.",
                UserWarning, stacklevel=2)
        if pd and not os.path.isdir(pd):
            problems.append(f"{name}: paired_cellranger_dir does not exist: {pd}")

    meta = cfg.get("metadata")
    if meta:
        if not os.path.exists(meta):
            problems.append(f"metadata file does not exist: {meta}")
        else:
            try:
                _validate_user_metadata(meta)
            except ValueError as exc:
                problems.append(str(exc))
            else:
                problems.extend(_metadata_id_problems(
                    meta, cfg.get("samples") or [],
                    cohort=cfg.get("cohort_samples"),
                    allow_unmatched=bool((cfg.get("pipeline") or {}).get(
                        "metadata_allow_unmatched", False))))
    return problems


#: How each library was PREPPED. This is the one thing rebveal cannot infer
#: and must not assume: the same FASTQs mean different things depending on
#: whether primers were used and which pool. Getting it wrong is silent --
#: the run completes and the numbers are wrong -- so `library_prep` is
#: REQUIRED and has no default.
#:
#: `library_prep` describes WHAT WAS IN THE TUBE. It is deliberately NOT the
#: same axis as how reads are counted: `count_substrate` selects the counting
#: substrate ("bam" = CIGAR-aware read counting off `ebv_only.bam`, "matrix" =
#: STARsolo GeneFull matrix). A primer-enriched library can legitimately be
#: counted either way -- the Younis SLE arm is v1-enriched in the tube and
#: analysed off the BAM -- so collapsing the two would silently change results.
#:
#: Each entry gives `capture_mode` (genuinely the same axis: it selects the
#: alignment/caller path), the primer panel for `build-pickle`, and the
#: DEFAULT substrate, which `count_substrate` may override explicitly.
LIBRARY_PREPS: Dict[str, Dict] = {
    # standard 10x, no primer enrichment, no capture
    "none":  {"capture_mode": "standard", "panel": None,   "substrate": "bam"},
    # EBVseq primer-enriched, Younis 23-primer pool
    "v1":    {"capture_mode": "standard", "panel": "v1",   "substrate": "matrix"},
    # EBVseq primer-enriched, the 24-primer v2 pool
    "v2":    {"capture_mode": "standard", "panel": "v2",   "substrate": "matrix"},
    # EBVseq primer-enriched, the 16-oligo physical v2.2 pool
    "v2.2":  {"capture_mode": "standard", "panel": "v2.2", "substrate": "matrix"},
    # EBVseq latency staging pool: v2.2 minus its 5 lytic primers (BGLF4, BHLF1,
    # BMRF1, BXLF1/TK, BZLF1). 5 of its 16 oligos target EBER, which is why the
    # short-fragment EBER libraries built from it detect at all. Counted off the
    # BAM rather than the Solo matrix: these are short amplicons and CIGAR-aware
    # counting does not depend on which GeneFull variant the aligner emitted.
    "latency16": {"capture_mode": "standard", "panel": "latency16", "substrate": "bam"},
    # TWIST hyb capture: the two-tier caller never reaches the build stage,
    # so the substrate is not used on this path.
    "twist": {"capture_mode": "hyb",      "panel": None,   "substrate": "bam"},
}

#: `enriched` is the historical spelling of the counting substrate:
#: True -> Solo matrix (`build_counts`), False -> BAM (`build_cohort_pickle`).
COUNT_SUBSTRATES = {"bam": False, "matrix": True}


def resolve_library_prep(cfg: Dict) -> Dict:
    """Validate `cfg["library_prep"]` and derive the settings it implies.

    Raises:
        ValueError: `library_prep` is missing, is not one of `LIBRARY_PREPS`,
            or an explicitly-set `enriched`/`capture_mode` contradicts it.
    """
    prep = cfg.get("library_prep")
    if prep is None:
        raise ValueError(
            "config must declare `library_prep:` -- how the library was "
            "actually prepped. rebveal cannot infer this from the FASTQs, and "
            "assuming it produces a clean run with wrong numbers.\n"
            "  library_prep: none    # standard 10x, no primers\n"
            "  library_prep: v1      # EBVseq primer-enriched, Younis 23-primer pool\n"
            "  library_prep: v2      # EBVseq primer-enriched, 24-primer v2 pool\n"
            "  library_prep: v2.2    # EBVseq primer-enriched, 16-oligo physical v2.2 pool\n"
            "  library_prep: latency16  # EBVseq latency staging pool (v2.2 minus 5 lytic)\n"
            "  library_prep: twist   # TWIST hyb capture\n"
            "none, v1 and twist work out of the box. v2, v2.2 and latency16 "
            "need panel files that are not in the public package (available "
            "from the author on request; see `panel_dir:`)."
        )
    if prep not in LIBRARY_PREPS:
        raise ValueError(
            f"library_prep: {prep!r} is not a recognised prep. Choose one of "
            f"{sorted(LIBRARY_PREPS)}. (There is no v2.1 or v2.3 pool. Use "
            f"v2.2 for v2.2-era libraries.)"
        )

    derived = dict(LIBRARY_PREPS[prep])

    # Counting substrate: defaults from the prep, overridable EXPLICITLY.
    # This is a real analysis choice, not a restatement of the prep -- a
    # primer-enriched library counted off the BAM is a legitimate, different
    # analysis, not a mistake to be corrected.
    substrate = cfg.get("count_substrate", derived["substrate"])
    if substrate not in COUNT_SUBSTRATES:
        raise ValueError(
            f"count_substrate: {substrate!r} is not valid. Choose 'bam' "
            f"(CIGAR-aware counting off ebv_only.bam) or 'matrix' (STARsolo "
            f"GeneFull matrix). Default for library_prep {prep!r} is "
            f"{LIBRARY_PREPS[prep]['substrate']!r}."
        )
    derived["substrate"] = substrate
    derived["enriched"] = COUNT_SUBSTRATES[substrate]

    # A read-support floor needs read support. The matrix substrate is already
    # UMI-collapsed, so its build stores exactly 1 read per molecule and any
    # floor above 1 would drop every molecule: the sample would read as empty.
    pipeline = cfg.get("pipeline") if isinstance(cfg.get("pipeline"), dict) else {}
    floor = pipeline.get("min_reads_per_umi", 1)
    try:
        floor_n = int(floor if floor is not None else 1)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"pipeline.min_reads_per_umi must be a whole number >= 1, "
            f"got {floor!r}") from exc
    if derived["capture_mode"] == "standard" and substrate == "matrix" and floor_n > 1:
        raise ValueError(
            f"pipeline.min_reads_per_umi: {floor_n} cannot be applied with "
            f"count_substrate: matrix (the default for library_prep {prep!r}). "
            "The STARsolo matrix is already UMI-collapsed and records no "
            "per-molecule read support, so every molecule would be dropped "
            "and each sample would read as empty. Set min_reads_per_umi: 1, "
            "or add `count_substrate: bam` to count from the BAM, where a "
            "read-support floor can be applied."
        )

    # `capture_mode` IS the same axis as the prep (it selects the alignment
    # and caller path), so a contradiction there is always an error.
    if "capture_mode" in cfg and cfg["capture_mode"] != derived["capture_mode"]:
        raise ValueError(
            f"library_prep: {prep!r} implies capture_mode: "
            f"{derived['capture_mode']!r}, but the config also sets "
            f"capture_mode: {cfg['capture_mode']!r}. Remove the key -- "
            f"library_prep is the single source of truth for it."
        )

    # `enriched` is now spelled `count_substrate`. Accept the old key only
    # when it agrees, so a config that means something different has to say so
    # in the new vocabulary rather than being silently reinterpreted.
    if "enriched" in cfg and cfg["enriched"] != derived["enriched"]:
        want = "matrix" if cfg["enriched"] else "bam"
        raise ValueError(
            f"config sets enriched: {cfg['enriched']!r}, but library_prep "
            f"{prep!r} defaults to count_substrate: "
            f"{LIBRARY_PREPS[prep]['substrate']!r}. `enriched` is now spelled "
            f"`count_substrate` ('bam' or 'matrix'): write "
            f"`count_substrate: {want}` to keep the current behaviour, and "
            f"drop `enriched`."
        )

    from rebveal._enriched import (PanelNotInstalledError, load_panel,
                                   require_panel_installed, set_panel_dir)
    # `panel_dir:` names an external panel directory, searched before the
    # packaged one. Register it before looking for the panel.
    set_panel_dir(cfg.get("panel_dir"))
    if derived["panel"] is not None:
        # A prep whose panel file is absent stops HERE, at config load, before
        # any alignment. The v2 / v2.2 / latency16 panels are distributed
        # separately from the public package, and a run that silently went on
        # without (or with another) panel would describe a different library.
        try:
            require_panel_installed(derived["panel"])
        except PanelNotInstalledError as exc:
            raise ValueError(
                f"library_prep: {prep!r} cannot run on this install. "
                f"{exc}") from None
        # Surface what is known to be wrong with this prep's panel at the
        # moment the prep is declared, rather than leaving it in a design doc.
        try:
            load_panel(derived["panel"])  # emits the panel's own caveats
        except Exception:  # pragma: no cover - never block a run on a warning
            pass
    return derived


def load_run_config(path: str) -> Dict:
    """Load and default a `rebveal run` study config.

    `library_prep` is REQUIRED (see `LIBRARY_PREPS`); it derives `enriched`
    and `capture_mode`, which must not be set to contradicting values.

    Config-schema note: each entry in `cfg["samples"]` needs a `name`,
    `r1`, `r2`, and `cellranger_dir`:

      - `r1` / `r2`: the sequencer's raw R1/R2 FASTQs (the same ones handed
        to Cell Ranger). Required by the extract stage -- a CellRanger BAM
        never stores R1's own cDNA (only CR/UR tags reconstructed from it,
        plus R2), so recovering it requires the original raw FASTQs (see
        `rebveal._extract` / Task 1.2).
      - `cellranger_dir`: still required for the annotate stage, which reads
        `filtered_feature_bc_matrix/` for marker-based B-cell typing. Must be
        the CellRanger `outs/`-equivalent directory itself, the one that
        directly contains `filtered_feature_bc_matrix/`, not a parent run
        directory that merely holds an `outs/` subdirectory. The Cell Ranger
        BAM is not read.
    """
    try:
        with open(path) as f:
            cfg = yaml.safe_load(f) or {}
    except yaml.YAMLError as exc:
        # A YAML typo used to surface as a 40-line parser traceback.
        raise ValueError(f"not valid YAML: {' '.join(str(exc).split())}") from exc
    if not isinstance(cfg, dict):
        raise ValueError(
            f"the config must be a YAML mapping of keys (output_dir:, samples:, "
            f"...), got a {type(cfg).__name__}. See examples/slurm/study_cohort.yaml."
        )
    # Before any default is written into `cfg`: a key rebveal injects itself
    # must not be reported as something the user wrote.
    from rebveal._config_keys import config_key_warnings
    for line in config_key_warnings(cfg, context="run"):
        logger.warning("%s: %s", path, line)
    # Must run BEFORE any defaulting: `enriched`/`capture_mode` are derived
    # from `library_prep`, so defaulting them first would make the
    # contradiction check compare against a default nobody wrote. In
    # particular there is deliberately no `cfg.setdefault("enriched", False)`
    # ahead of this call -- it would make a config that says `library_prep: v1`
    # and nothing else look like it had explicitly asked for `enriched: False`,
    # and `resolve_library_prep` would raise on a contradiction the user never
    # wrote. The key is set from `derived` immediately below.
    # Internal handoff keys (set by `select_one_sample` / written to the caller
    # config); a value typed into a study config must not be believed.
    cfg.pop("cohort_samples", None)
    cfg.pop("metadata_reference_dirs", None)
    cfg.pop("eber_policy_source", None)
    cfg.pop("eber_policy_check_libraries", None)
    _check_eber_candidates_setting(cfg)
    _check_read_support_attested(cfg)
    derived = resolve_library_prep(cfg)
    cfg["enriched"] = derived["enriched"]
    cfg["capture_mode"] = derived["capture_mode"]
    cfg["panel"] = derived["panel"]
    cfg["count_substrate"] = derived["substrate"]

    # EBER policy resolves BEFORE the latency default, because it decides
    # which default panel applies. This supersedes the plain
    # `cfg.setdefault("latency_genes", _DEF_LATENCY)` that stood here: the
    # default gene set depends on the policy, and EBER-inclusive defaults
    # under `eber_policy: exclude` would be filtered right back out.
    # One effective policy: `pipeline.eber_policy` is hoisted or refused here,
    # so what this resolves is what the caller applies.
    policy, _source = resolve_configured_eber_policy(cfg)
    cfg.setdefault("latency_genes",
                   _DEF_LATENCY if policy == "include" else _DEF_LATENCY_NO_EBER)
    cfg["latency_genes"] = _apply_eber_policy(cfg["latency_genes"], policy)
    cfg.setdefault("lytic_genes", _DEF_LYTIC)
    p = cfg.setdefault("pipeline", {})
    p.setdefault("fdr_t3", 0.01); p.setdefault("fdr_t4", 0.01)
    p.setdefault("min_latency_umi", 2); p.setdefault("restrict_to_bcells", True)
    p.setdefault("paired", False)
    # Top-level chemistry knob, styled like `whitelist`/`star_index`: 12
    # (10x 5' v3, default -- unchanged prior behavior) or 10 (10x 5' v2).
    # Threaded into BOTH the extract stage (drives `extract_reads`'s
    # barcode/TSO/cDNA offsets) and the align stage (STARsolo's
    # `--soloUMIlen`) -- see `_extract`/`_align` below. `cb_len` is not
    # exposed here; it stays fixed at 16 (both extract's and align's own
    # CLI default).
    cfg.setdefault("umi_len", 12)
    # STARsolo `--soloStrand`: which strand of the transcript the cDNA read
    # carries. `Reverse` for 10x 5', `Forward` for 10x 3'. `auto` (default)
    # reads it off R1 when R1 is long enough to show the chemistry and
    # otherwise uses `Reverse`, the prior behavior. Settable per sample too --
    # see `_resolve_solo_strand`.
    cfg.setdefault("solo_strand", AUTO_SOLO_STRAND)
    _check_solo_strand(cfg["solo_strand"], "study-level `solo_strand`")
    for _s in cfg.get("samples") or []:
        if isinstance(_s, dict) and _s.get("solo_strand") is not None:
            _check_solo_strand(_s["solo_strand"],
                               f"sample {_s.get('name', '?')!r} `solo_strand`")
    # Worker-thread count for the extract stage's pigz-backed de/compression
    # (see `rebveal._extract`/`extract` CLI's own `--threads`, same default).
    # Purely an I/O-parallelism knob -- extraction logic/output order are
    # unaffected regardless of this value; falls back to single-threaded
    # gzip transparently if `pigz` isn't on PATH.
    cfg.setdefault("threads", 4)
    # STAR BAM-sort RAM headroom (deep-library scalability fix): a hardcoded
    # 24 GB `--limitBAMsortRAM` doesn't scale to deep libraries -- a real run
    # with 682M read pairs / 1.37B alignment records needed ~25.77 GB and
    # STAR died with fatal error 102 after extract+mapping+Solo counting all
    # succeeded. Defaults match `align`'s own CLI defaults (see cli.py's
    # `align` command) so an unset study.yaml keeps current behavior exactly.
    # Auto-sized from the job's OWN memory (SLURM allocation, else cgroup),
    # with the historical 24 GB as a floor: this can only ever raise the
    # ceiling, so an unset study.yaml cannot start failing. Raising it is free
    # -- STAR allocates what the sort needs and checks it against the limit.
    cfg.setdefault("limit_bam_sort_ram", auto_bam_sort_ram())
    # STAR --outBAMsortingBinsN: more bins -> less RAM per bin (roughly
    # BAM size / bins). rebveal's default of 100 (double STAR's own default
    # of 50) roughly halves the sort-RAM need out of the box; more temp
    # files under --outTmpDir is the only cost.
    cfg.setdefault("bam_sorting_bins", 100)
    # STAR --runThreadN for the align stage. This is NOT `threads` above:
    # that one is the extract stage's pigz I/O knob and has no effect on
    # STAR. Default 8 matches `align`'s own CLI default, so an unset
    # study.yaml keeps prior behavior exactly -- but any SLURM job with
    # --cpus-per-task > 8 should set this to match, or STAR leaves the rest
    # of the allocation idle (an 11h39m mapping stage on a 12h wall).
    cfg.setdefault("star_threads", auto_threads(fallback=8))
    # capture_mode: 'standard' (default) is byte-identical to legacy behavior;
    # 'hyb' routes to the TWIST/NC_007605 two-tier path (see _capture_mode).
    cm = cfg.setdefault("capture_mode", "standard")
    if cm not in ("standard", "hyb"):
        raise ValueError(f"capture_mode must be 'standard' or 'hyb', got {cm!r}")
    _require_config_keys(cfg, source=path)
    # `run_pipeline` always does extract+align, both of which need a real
    # STAR index and barcode whitelist -- fail fast here with a clear config
    # error instead of letting a blank path reach STAR and produce a
    # cryptic "genomeDir does not exist" / "solo barcode whitelist" failure.
    if not cfg.get("star_index"):
        raise ValueError("config needs a non-empty 'star_index' (from `rebveal build-index`)")
    if not cfg.get("whitelist"):
        raise ValueError("config needs a non-empty 'whitelist' (10x chemistry-matched barcode list)")

    # Donor/library become explicit, and a cohort that declares only enrichment
    # channels is refused. One cohort ran EBER-only for weeks because
    # nothing could tell that a donor's GEX entry was simply absent -- the
    # channels were distinguished by NAME (`donor1_GEX`), and a guard that parses
    # names is guessing. Backward compatible: both fields are inferred when not
    # given, so every existing config keeps working.
    from rebveal._cohort_schema import assert_gex_present, normalise
    normalise(cfg)
    assert_gex_present(cfg)
    _assert_default_include_fits_libraries(cfg)
    return cfg


def _stage_env() -> dict:
    """Environment for a stage subprocess, with `rebveal` guaranteed importable.

    Stages are spawned as SCRIPTS (`python .../_call_internal.py`), so the child
    does not inherit the parent's `sys.path` -- only `PYTHONPATH`. If rebveal is
    importable in the parent for any reason the child cannot reproduce (a source
    checkout, an editable install the child's interpreter does not see, a venv
    layout), the child dies with ModuleNotFoundError AFTER extract, align and
    counting have already run. The parent knows where it imported itself from,
    so it passes that on rather than assuming the child can work it out.
    """
    env = dict(os.environ)
    pkg_parent = str(Path(__file__).resolve().parents[1])
    parts = [pkg_parent] + [q for q in env.get("PYTHONPATH", "").split(os.pathsep) if q]
    env["PYTHONPATH"] = os.pathsep.join(dict.fromkeys(parts))   # dedupe, keep order
    return env


def _stage_run(cmd, stage: str) -> None:
    """Run a stage subprocess, turning failure into ONE clear line.

    A bare `subprocess.run(check=True)` that propagates out of `rebveal run`
    prints the child's traceback and then this process's -- roughly 40 lines
    for what is usually a one-character config typo. `click.ClickException`
    renders as `Error: <message>` and exits 1.
    """
    try:
        subprocess.run(cmd, check=True, env=_stage_env())
    except subprocess.CalledProcessError as exc:
        import click
        raise click.ClickException(
            f"{stage} failed (exit {exc.returncode}). "
            f"Command: {' '.join(map(str, cmd))}"
        ) from None


#: `solo_strand` value meaning "work it out from R1".
AUTO_SOLO_STRAND: str = "auto"

#: STARsolo `--soloStrand` values `rebveal align` accepts, plus `auto`.
#: Case-sensitive, because STAR is.
SOLO_STRANDS: Tuple[str, ...] = ("Reverse", "Forward", "Unstranded", AUTO_SOLO_STRAND)

#: 10x 5': the cDNA read (R2) is antisense to the transcript. 10x 3' is the
#: opposite and needs `Forward`.
DEFAULT_SOLO_STRAND: str = "Reverse"


def _check_solo_strand(value: object, where: str) -> None:
    """Refuse a `solo_strand` STARsolo would not understand.

    Args:
        value: The configured value.
        where: What to call it in the error (study-level or a named sample).

    Raises:
        ValueError: If `value` is not one of `SOLO_STRANDS`.
    """
    if value not in SOLO_STRANDS:
        raise ValueError(
            f"{where} must be one of {list(SOLO_STRANDS)} (case-sensitive), "
            f"got {value!r}. Use Reverse for 10x 5' libraries and Forward "
            f"for 10x 3'; auto reads it off R1 when R1 is long enough.")


def _r1_layout(sample: dict):
    """This sample's R1 layout, or None when R1 is absent or unreadable."""
    r1 = sample.get("r1")
    if not r1 or not _exists(r1):
        return None
    from rebveal._extract import detect_r1_layout
    try:
        return detect_r1_layout(r1)
    except (OSError, ValueError) as exc:
        print(f"  [chemistry] {sample.get('name', '?')}: could not sample R1 ({exc})")
        return None


def _resolve_solo_strand(sample: dict, study_default: str) -> str:
    """`--soloStrand` for one sample: the sample's own value, else the study's.

    Like UMI length, strand is a property of the library as built, so a cohort
    mixing 5' and 3' chemistry sets it per sample. `auto` reads it off R1: a
    TSO after the UMI means 5' (`Reverse`), poly(dT) means 3' (`Forward`). A
    28 nt R1 shows neither, so `auto` falls back to `Reverse` and says that it
    could not check. An explicit value is always honoured, and contradicted
    out loud if R1 visibly disagrees.

    Args:
        sample: One entry of the config's `samples` list.
        study_default: The study-level `solo_strand`.

    Returns:
        A member of `SOLO_STRANDS`.

    Raises:
        ValueError: If the resolved value is not a legal `--soloStrand`.
    """
    value = sample.get("solo_strand")
    if value is None:
        value = study_default
    name = sample.get("name", "?")
    _check_solo_strand(value, f"sample {name!r} `solo_strand`")

    from rebveal._extract import FIVE_PRIME, THREE_PRIME
    implied = {FIVE_PRIME: "Reverse", THREE_PRIME: "Forward"}
    layout = _r1_layout(sample)
    seen = implied.get(layout.kind) if layout is not None else None

    if value != AUTO_SOLO_STRAND:
        if seen is not None and value != seen:
            print(f"  [chemistry] {name}: WARNING solo_strand is {value} but R1 "
                  f"looks like 10x {layout.kind.replace('_', ' ')} "
                  f"({layout.confidence:.0%} of {layout.n_sampled} reads), "
                  f"which needs {seen}. Using {value} as configured.")
        return value
    if seen is not None:
        if seen != DEFAULT_SOLO_STRAND:
            print(f"  [chemistry] {name}: R1 looks like 10x "
                  f"{layout.kind.replace('_', ' ')} ({layout.confidence:.0%} of "
                  f"{layout.n_sampled} reads). Using solo_strand={seen}.")
        return seen
    if layout is not None:
        print(f"  [chemistry] {name}: R1 is {layout.kind.replace('_', ' ')}, so "
              f"it cannot show 5' vs 3'. Using solo_strand={DEFAULT_SOLO_STRAND} "
              f"(10x 5'); set `solo_strand: Forward` if this is a 3' library.")
    return DEFAULT_SOLO_STRAND


def _solo_strand_contradictions(counts_pkl, strand_by_sample: Dict[str, str]) -> Dict[str, str]:
    """Libraries whose aligned reads contradict the `--soloStrand` they ran with.

    The one chemistry check that does not depend on R1 length. The BAM build
    measures, per library, whether EBV reads sit sense or antisense to the
    genes they overlap. `Reverse` expects antisense and `Forward` expects
    sense; the opposite means STARsolo's count matrix is strand-inverted.

    Only a measured, opposite verdict counts. A 5' library whose R1 was mined
    is a sense/antisense mixture by construction and reads as indeterminate,
    which is no evidence either way.

    Args:
        counts_pkl: Counts pickle whose sidecar carries the measurements.
        strand_by_sample: `--soloStrand` each sample was aligned with.

    Returns:
        `{sample: measured_strand}` for each contradicted library. Empty when
        the sidecar is missing, as on the Solo-matrix (enriched) build.
    """
    expected = {"Reverse": "antisense", "Forward": "sense"}
    try:
        import json as _json
        from rebveal._build_pickle import sidecar_path
        sp = sidecar_path(Path(counts_pkl))
        libs = (_json.loads(sp.read_text()) or {}).get("libraries") or {} if sp.exists() else {}
    except (OSError, ValueError) as exc:
        logger.warning("could not read strand measurements from the sidecar: %s", exc)
        return {}
    out: Dict[str, str] = {}
    for name, strand in strand_by_sample.items():
        measured = (libs.get(name) or {}).get("strand_filter")
        want = expected.get(strand)
        if want and measured in expected.values() and measured != want:
            out[name] = measured
    return out


# Thin wrappers (patched in tests); each shells to the existing rebveal stage.
def _resolve_umi_len(sample: dict, study_default: int) -> int:
    """UMI length for one sample: explicit > detected from reads > study default.

    Chemistry is a property of the SAMPLE, not the study: 10x 5' v2 has a 10 bp
    UMI and v3 has 12 bp, and a cohort can mix them. Detection reads the TSO's
    offset in R1, which pins the UMI length exactly, because the TSO string and
    the 16 bp CB are identical across both chemistries.

    Getting this wrong fails quietly rather than loudly -- cDNA is taken from a
    shifted offset and every UMI picks up the same constant TSO bases -- so a
    disagreement with the study default is printed, never silently resolved.
    """
    explicit = sample.get("umi_len")
    if explicit is not None:
        return int(explicit)

    r1 = sample.get("r1")
    if not r1 or not _exists(r1):
        return study_default

    name = sample.get("name", "?")
    from rebveal._extract import detect_umi_len
    try:
        detected, confidence, n_sampled = detect_umi_len(r1)
    except (OSError, ValueError) as exc:
        print(f"  [chemistry] {name}: could not sample R1 ({exc}); "
              f"using umi_len={study_default}")
        return study_default

    if detected is None:
        # No TSO anywhere. A 3' R1 pins its UMI length a different way.
        layout = _r1_layout(sample)
        if layout is not None and layout.umi_len is not None:
            if layout.umi_len != study_default:
                print(f"  [chemistry] {name}: R1 looks like 10x "
                      f"{layout.kind.replace('_', ' ')} with umi_len="
                      f"{layout.umi_len}; study default is {study_default}. "
                      f"Using {layout.umi_len}.")
            return layout.umi_len
        return study_default
    if confidence < 0.9:
        print(f"  [chemistry] {name}: WARNING ambiguous chemistry (best "
              f"umi_len={detected} at only {confidence:.0%} of {n_sampled} "
              f"reads). Using {study_default}; set `umi_len:` on this sample "
              f"to be explicit.")
        return study_default
    if detected != study_default:
        print(f"  [chemistry] {name}: detected umi_len={detected} "
              f"({confidence:.0%} of {n_sampled} reads); study default is "
              f"{study_default}. Using {detected}.")
    return detected


def _extract(name, r1, r2, out_dir, umi_len=12, threads=4):
    # Current `extract` CLI contract (Task 1.2 hard cutover): SAMPLE is a
    # POSITIONAL argument (not --sample), and the input is the sequencer's
    # raw R1/R2 FASTQs via --r1/--r2 (not --bam -- a CellRanger BAM never
    # stores R1's own cDNA, only CR/UR tags plus R2, so recovering R1's cDNA
    # requires the original raw FASTQs; see rebveal._extract). Writes the
    # SAMPLE-PREFIXED `<out_dir>/<name>_R1.fq.gz` (barcode) and
    # `<out_dir>/<name>_cdna.fq.gz` (cDNA) -- see cli.py's `extract` command.
    #
    # `umi_len` (default 12 = 10x 5' v3, matching `extract`'s own CLI
    # default) is passed through EXPLICITLY -- see `_align` below for why
    # this must agree with what `_align` tells STARsolo.
    #
    # `threads` (default 4, matching `extract`'s own CLI default) drives
    # the pigz-backed de/compression worker count (rebveal._extract's perf
    # fix) -- purely an I/O-parallelism knob, no effect on extraction logic
    # or output order/content.
    _stage_run([sys.executable, "-m", "rebveal.cli", "extract", name,
                "--r1", r1, "--r2", r2, "--out-dir", out_dir,
                "--umi-len", str(umi_len), "--threads", str(threads)],
               f"extract ({name})")


def _align(r1, r2, star_index, whitelist, out_dir, umi_len=12,
           limit_bam_sort_ram=24000000000, bam_sorting_bins=100,
           star_threads=8, solo_strand=DEFAULT_SOLO_STRAND):
    # `umi_len` MUST equal whatever `_extract` was actually called with:
    # extract emits a barcode FASTQ of length `cb_len + umi_len`, and
    # STARsolo's `CB_UMI_Simple` mode reads exactly `--soloUMIlen` bp of
    # UMI right after `--soloCBlen` bp of CB from that same file. If this
    # disagrees with extract's chemistry (e.g. a 26bp v2 barcode read with
    # `--soloUMIlen 12`), STARsolo silently reads 2bp of the NEXT read's
    # barcode as "UMI" and every UMI comes out wrong/zeroed. `align`'s CLI
    # forwards this straight to `--soloUMIlen` (see cli.py's `align`).
    #
    # `limit_bam_sort_ram`/`bam_sorting_bins` (defaults match `align`'s own
    # CLI defaults -- see cli.py) are forwarded explicitly, same rationale
    # as `umi_len`: keeps the study.yaml `limit_bam_sort_ram`/
    # `bam_sorting_bins` knobs (see `load_run_config`) actually reaching
    # STARsolo's `--limitBAMsortRAM`/`--outBAMsortingBinsN` on deep libraries.
    #
    # `star_threads` MUST be forwarded for the same reason: `align`'s own
    # `--threads` CLI default is 8, so omitting it here pinned STAR to
    # `--runThreadN 8` regardless of the SLURM allocation. A real 16-CPU
    # run spent 11h39m on mapping alone with half the allocation idle,
    # and the BAM sort was still queued when the 12h wall hit.
    #
    # `solo_strand`: same omission, worse consequence. `align` defaults to
    # `Reverse` (10x 5'), so a 3' library run from study.yaml had every read
    # counted against the opposite-strand gene with no way to say otherwise.
    _stage_run([sys.executable, "-m", "rebveal.cli", "align", "--r1", r1, "--r2", r2,
                "--star-index", star_index, "--whitelist", whitelist, "--out-dir", out_dir,
                "--umi-len", str(umi_len),
                "--solo-strand", solo_strand,
                "--threads", str(star_threads),
                "--limit-bam-sort-ram", str(limit_bam_sort_ram),
                "--bam-sorting-bins", str(bam_sorting_bins)], "align")


def _align_hyb(r1, r2, star_index, whitelist, out_dir, umi_len=12,
               limit_bam_sort_ram=24000000000, bam_sorting_bins=100,
               star_threads=8, solo_strand=DEFAULT_SOLO_STRAND):
    """Hyb-capture align: same STARsolo call with `--capture-mode hyb`, which
    swaps in the relaxed splice-junction preset (see `_capture_mode`) so
    documented EBV splices survive to reach the splice-certainty tier.

    `umi_len` carries the same extract/align-agreement requirement as
    `_align` above; `limit_bam_sort_ram`/`bam_sorting_bins` carry the same
    BAM-sort-RAM-headroom forwarding requirement as `_align` above -- the
    hyb capture path hits the same deep-library STAR fatal-error-102 risk
    as the standard path, so it must forward these too. `star_threads`
    likewise: the hyb path was pinned to `--runThreadN 8` by exactly the
    same omission.
    """
    _stage_run([sys.executable, "-m", "rebveal.cli", "align", "--r1", r1, "--r2", r2,
                "--star-index", star_index, "--whitelist", whitelist, "--out-dir", out_dir,
                "--umi-len", str(umi_len), "--capture-mode", "hyb",
                "--solo-strand", solo_strand,
                "--threads", str(star_threads),
                "--limit-bam-sort-ram", str(limit_bam_sort_ram),
                "--bam-sorting-bins", str(bam_sorting_bins)], "align (hyb)")


def _capture_call(sample, bam_path, cell_barcodes, fdr, ncount=None):
    """Run both hyb tiers on one sample (thin wrapper, patched in tests).

    Forwards `ncount`, the per-cell host depth, for the same reason the mask is
    forwarded below and by way of the same bug. `capture_call_sample` had
    accepted and documented `ncount` all along; this wrapper had no such
    parameter, so every production hyb run reached
    `call_counts_over_null(..., ncount=None)` -- whose docstring says "the null
    is a flat Poisson rate for every cell", and whose module docstring names
    that configuration as the historical TWIST failure mode, "a naive count
    threshold flags high-depth non-B cells that merely carry more ambient
    molecules". A flat null skews calls toward deep cells, which in a B-cell
    cohort reads as plasmablasts, i.e. as the biology one expects to find.

    Explicitly forwards the low-complexity mask BED (Task 2.2): the counting
    tier's EBNA2-polyC artifact defense (see `_capture_counts`) previously
    existed but was never actually applied on this path -- `mask_bed`
    defaulted to `None`/unmasked because nothing here passed it. Wiring it
    explicitly (rather than relying solely on `capture_call_sample`'s own
    default) keeps that dependency visible at the orchestrator call site.
    """
    from rebveal._capture_mode import HYB_LOWCOMPLEXITY_BED, capture_call_sample
    return capture_call_sample(sample, bam_path, cell_barcodes, fdr=fdr,
                                mask_bed=str(HYB_LOWCOMPLEXITY_BED),
                                ncount=ncount)


def _build(samples, out, enriched, gtf=None, ebv_contigs=None, ref_fasta=None):
    """Build the merged format-2 counts pickle for every sample, one call.

    When `enriched` is True, `samples` is a list of (sample_id, solo_dir)
    tuples pointing at STARsolo's `GeneFull_ExonOverIntron/raw` matrix, and
    the merge goes through `build_counts` (Task 1's matrix-based builder).

    When `enriched` is False (standard 10x), `samples` is a list of
    (sample_id, bam_path) tuples pointing at STAR's aligned BAM, and the
    merge goes through `build_cohort_pickle` (CIGAR-aware read counting
    straight from the BAM). Either branch is a single call over all
    samples -- there's only one merged `rebveal_cell_genes.pkl`.

    Args:
        gtf: Optional GTF path (config key `gtf`). Defaults to the packaged
            NC_007605 annotation. Must describe the SAME reference build the
            BAMs were aligned against -- `build_cohort_pickle` raises rather
            than emitting an empty pickle when it doesn't.
        ebv_contigs: Optional EBV contig allowlist (config key
            `pipeline.ebv_contigs`). Without this the config key would be dead
            on the `rebveal run` path, which is the path a colleague uses.
        ref_fasta: Optional reference sequence for splice-motif strand
            assignment (config key `reference_fasta`). When unset, resolved
            from the contigs in play -- see the comment at the call site for
            why filename-based resolution silently disabled the motif path.
    """
    if enriched:
        from rebveal._build_counts import build_counts
        return build_counts(samples, out)
    from rebveal._build_pickle import (DEFAULT_GTF, build_cohort_pickle,
                                        load_gtf_intervals,
                                        resolve_gtf_for_contigs)
    bam_samples = [(sample_id, Path(bam_path)) for sample_id, bam_path in samples]

    # Resolve the GTF BY CONTIG, exactly as the reference FASTA already is.
    # `DEFAULT_GTF` annotates NC_007605.1 + EBV_DEL; a star_RESCUE BAM carries
    # V01555.2 + EBV_DEL + V01555_TRJUNC, so the only shared contig is EBV_DEL
    # and V01555.2 -- the main 172 kb genome, 141 exons -- went unannotated
    # while the run reported "4 EBV genes discovered" as though complete.
    chosen_gtf = Path(gtf) if gtf else None
    ref_set = None
    if bam_samples:
        try:
            import pysam
            from rebveal._reference_set import resolve_reference_set
            with pysam.AlignmentFile(str(bam_samples[0][1]), "rb") as bam:
                bam_contigs = set(bam.references)
            # One set for the whole run: GTF, FASTA, splice catalog and mask
            # all from the SAME build. Resolving them independently is how the
            # NC_007605-on-V01555.2 mismatch kept reappearing in new places.
            ref_set = resolve_reference_set(bam_contigs, explicit_gtf=chosen_gtf)
            logger.info("%s", ref_set.provenance)
            chosen_gtf = ref_set.gtf
            if chosen_gtf != DEFAULT_GTF:
                logger.info("GTF resolved by contig: %s (BAM carries %s)",
                            chosen_gtf.name,
                            ", ".join(sorted(c for c in bam_contigs
                                             if "V01555" in c or "EBV" in c
                                             or "NC_007605" in c)))
        except ValueError:
            raise
        except Exception as exc:                            # noqa: BLE001
            logger.warning("could not read BAM contigs (%s); falling back to %s",
                           exc, DEFAULT_GTF.name)
            chosen_gtf = chosen_gtf or DEFAULT_GTF
    intervals = load_gtf_intervals(chosen_gtf or DEFAULT_GTF)
    # Only forward the allowlist when it was actually configured, so the
    # packaged default stays the single source of truth.
    extra = {"ebv_contigs": list(ebv_contigs)} if ebv_contigs else {}

    # Hand on the REST of the resolved set. Resolving a reference set and then
    # letting each stage fall back to its own NC_007605 default is precisely
    # the bug this indirection exists to remove: on a rescue BAM the mask would
    # otherwise leave 8,249 bp of V01555.2 and 2,456 bp of EBV_DEL unmasked,
    # and the splice-motif check would read a genome the reads never touched.
    if ref_set is not None:
        if ref_set.lowcomplexity_bed is not None:
            extra["mask_bed"] = ref_set.lowcomplexity_bed
            logger.info("low-complexity mask: %s (build %r)",
                        ref_set.lowcomplexity_bed.name, ref_set.build)
        if ref_set.fasta and not ref_fasta:
            extra["reference_fasta"] = list(ref_set.fasta)
            logger.info("splice-motif reference: %s (build %r)",
                        ", ".join(f.name for f in ref_set.fasta), ref_set.build)

    # The reference FASTA turns on splice-motif strand assignment. It is not
    # optional in practice: strandedness is a property of the library as built,
    # and two of the four samples measured here are effectively unstranded
    # (43.7% and 74.0% purity). For those, read orientation says nothing and the
    # splice motif is the ONLY way to tell BART (+) from BALF (-), which sit on
    # the same coordinates on opposite strands.
    #
    # Resolution is by CONTIG, not by filename. Picking `NC_007605.fna` for a
    # BAM aligned to V01555.2 loads a reference no read can be looked up in, so
    # the motif path returns nothing and looks exactly like a library with no
    # spliced reads. Measured on LCL2 (54.0% strand purity = unstranded):
    # NC_007605.fna gave 0 motif-strand reads, V01555.2.fna gave 46,195.
    if ref_fasta:
        extra["reference_fasta"] = Path(ref_fasta)
    else:
        # Every contig `count_bam` will accept a read from, not just the ones
        # the GTF annotates: on one library, 9.3M of 17.7M primary reads sit on
        # EBV_DEL / V01555_TRJUNC, and each of those has its own packaged
        # sequence under reference/rescue/.
        from rebveal._build_pickle import DEFAULT_EBV_CONTIGS
        wanted = ({iv[3] for iv in intervals}
                  | set(ebv_contigs or DEFAULT_EBV_CONTIGS))
        chosen = _resolve_reference_fastas(wanted, gtf)
        if chosen:
            extra["reference_fasta"] = chosen
            print("  [strand] splice-motif reference: "
                  + ", ".join(p.name for p in chosen))
        else:
            print("  [strand] no reference FASTA covers %s; splice-motif strand "
                  "assignment is OFF. Unstranded libraries cannot separate "
                  "BART from BALF." % sorted(wanted))
    return build_cohort_pickle(bam_samples, intervals, Path(out), **extra)


# Re-exported so `_build`'s resolution and the standalone `build-pickle` CLI
# cannot drift apart -- the whole defect this fixes was one entry point wiring
# a reference the other did not.
def _packaged_contig_fastas():
    from rebveal._build_pickle import packaged_contig_fastas
    return packaged_contig_fastas()


def _resolve_reference_fastas(wanted_contigs, gtf=None):
    from rebveal._build_pickle import resolve_reference_fastas
    return resolve_reference_fastas(wanted_contigs, gtf)


def _is_host_depleted(sample: Dict, cfg: Dict | None) -> bool:
    """Does this library concentrate EBV at the expense of host coverage?

    Such a library CANNOT call its own cells: every cell caller uses host signal
    to tell a cell from an empty droplet, and one real capture library ran at a median 89
    host UMI/cell against its paired GEX's 5,147. It called 11,949 of the 32,527
    cells actually in the emulsion, which inflates the rate AND discards real
    EBV+ cells as ambient.

    TWO config keys mean this, and BOTH must be checked:

    * ``capture_mode == "hyb"``  -- TWIST hybridisation capture. Note that
      ``library_prep: twist`` derives ``enriched=False``, because in this
      codebase ``enriched`` means "counting substrate is a matrix", NOT
      "EBV-enriched". Checking ``enriched`` alone therefore misses TWIST
      entirely -- the exact library class this protection exists for.
    * ``enriched is True``       -- EBVseq primer enrichment (v1 / v2 / v2.2).

    Both are TOP-LEVEL keys derived by ``load_run_config`` from
    ``library_prep``; neither is part of the per-sample schema. A per-sample
    override is honoured if one is set explicitly.
    """
    if sample.get("enriched") is not None:
        return bool(sample["enriched"])
    if sample.get("capture_mode") is not None:
        return str(sample["capture_mode"]) == "hyb"
    c = cfg or {}
    return bool(c.get("enriched")) or str(c.get("capture_mode", "")) == "hyb"


def resolve_sample_denominator(sample: Dict, cfg: Dict | None = None):
    """Resolve which barcodes count as cells for one sample, with provenance.

    rebveal takes cells from an external CellRanger run. That is correct for a
    poly-dT library, and WRONG for a capture-enriched one: enrichment strips
    host mRNA (one capture library: median 89 UMI/cell vs its paired GEX's 5,147),
    and cell callers need host signal to tell a cell from an empty droplet. That
    library "called" 11,949 of the 32,527 cells in its own emulsion, which
    roughly doubled its reported rate AND discarded real EBV+ cells as
    ambient. One cause, two errors, opposite directions.

    Args:
        sample: Sample config. Uses ``cellranger_dir``, optional ``enriched``,
            and optional ``paired_cellranger_dir`` naming the same-emulsion
            poly-dT run to borrow cells from.

    Returns:
        A :class:`rebveal._cell_denominator.CellDenominator`. Callers MUST
        surface ``provenance``; ``is_reliable`` is False when the rate is
        inflated and the result needs a caveat attached.

    Raises:
        FileNotFoundError: If the barcode file is absent. Guessing a denominator
            is worse than failing.
    """
    from rebveal._cell_denominator import resolve_denominator

    # The sample name disambiguates a `cellranger multi` run holding several
    # samples under per_sample_outs/.
    own = _barcodes_file(sample["cellranger_dir"], sample.get("name"))
    paired_dir = sample.get("paired_cellranger_dir")
    paired = _barcodes_file(paired_dir, sample.get("name")) if paired_dir else None
    return resolve_denominator(own, paired, is_enriched=_is_host_depleted(sample, cfg))


def _eber_amplicon_libraries(counts_pkl) -> Dict[str, Optional[str]]:
    """Libraries whose build-time EBER verdict is a positive amplicon finding.

    `eber_policy_suggested: exclude` is not that: the detector also suggests
    exclude when a library has too few EBER barcodes to judge, which is most
    patient libraries. Only `eber_is_amplicon: true` counts. A sidecar written
    before that field existed is read by its verdict text, where an
    undecided verdict says "unknown".

    Args:
        counts_pkl: Path to the counts pickle; its sidecar holds the verdicts.

    Returns:
        `{library: verdict text}`. Empty when there is no sidecar, it cannot
        be read, or no library was judged an amplicon.
    """
    try:
        from rebveal._build_pickle import sidecar_path
        sp = sidecar_path(Path(counts_pkl))
        if not sp.exists():
            return {}
        libs = (json.loads(sp.read_text()) or {}).get("libraries") or {}
    except (OSError, ValueError, AttributeError) as exc:
        logger.warning("could not read EBER verdicts from the sidecar: %s", exc)
        return {}
    out: Dict[str, Optional[str]] = {}
    for name, facts in libs.items():
        facts = facts or {}
        verdict = facts.get("eber_verdict")
        if "eber_is_amplicon" in facts:
            amplicon = facts["eber_is_amplicon"] is True
        else:
            amplicon = (facts.get("eber_policy_suggested") == "exclude"
                        and "unknown" not in str(verdict or "unknown").lower())
        if amplicon:
            out[name] = verdict
    return out


def _assert_eber_policy_matches_data(counts_pkl, policy: str, cfg: Dict) -> str:
    """Fail when the configured EBER policy contradicts what the reads show.

    `eber_policy` must be resolved in `load_run_config`, before any BAM is
    opened -- it decides which default latency panel applies. The evidence for
    the right value only exists after the build, when
    `_eber_policy.detect_eber_amplicon` has seen each library's barcode
    structure. That ordering is why the policy cannot simply be `auto`.

    So the check runs here instead, on the sidecar the build wrote. Excluding
    genuine EBER is not a small error: on Younis it moved the result from 23.19
    to 0.43 EBV+ B cells per 10K, an apparent zero from inside the biological
    range. It used to be a log line, which is invisible in a long run.

    Set `eber_policy_ack: true` to proceed anyway -- deliberate and recorded,
    rather than silent.

    Args:
        counts_pkl: Path to the counts pickle whose sidecar carries the verdicts.
        policy: The resolved `eber_policy`.
        cfg: Run config; `eber_policy_ack` waives the check.

    Raises:
        ValueError: The data says EBER is genuine and the policy excludes it.

    Returns:
        How the policy was checked: ``"not_applicable"`` (nothing to check),
        ``"acked"``, ``"verified"``, ``"amplicon_suspected"`` or
        ``"unverifiable"``. ``"amplicon_suspected"`` is the include side: the
        policy counts EBER and at least 1 library's EBER reads look like a
        bulk amplicon. The run goes on, because one very EBER-rich cell can
        fool the detector, and the answer file carries a caveat naming the
        libraries. ``"unverifiable"`` is a
        WARNING path, not an error -- but it must not stop at a log line, so
        the caller records it in `call_config.yaml` and it becomes a caveat on
        `ebv_positive_cells.csv`. A run whose EBER exclusion was never checked
        should say so on the answer file, not only in a log nobody scrolls
        back to.
    """
    if policy != "exclude":
        suspect = _eber_amplicon_libraries(counts_pkl)
        if not suspect:
            return "not_applicable"
        if cfg.get("eber_policy_ack"):
            return "acked"
        logger.warning(
            "eber_policy is %r but EBER looks like a BULK AMPLICON in %d "
            "librar%s: %s. EBER-based calls and eber_candidate rows from "
            "those libraries are suspect, and the answer file says so. Set "
            "`eber_policy: exclude` if EBER was amplified there, or "
            "`eber_policy_ack: true` to keep %r and silence this.",
            policy, len(suspect), "y" if len(suspect) == 1 else "ies",
            "; ".join(f"{n} ({r})" for n, r in sorted(suspect.items())), policy)
        return "amplicon_suspected"
    if cfg.get("eber_policy_ack"):
        return "acked"
    libs = {}
    try:
        import json as _json
        from rebveal._build_pickle import sidecar_path
        sp = sidecar_path(Path(counts_pkl))
        if sp.exists():
            libs = (_json.loads(sp.read_text()) or {}).get("libraries") or {}
    except Exception as exc:                                    # noqa: BLE001
        logger.warning("could not read EBER verdicts from the sidecar: %s", exc)
        return "unverifiable"

    judged = {n: f for n, f in libs.items()
              if (f or {}).get("eber_policy_suggested")}
    if not judged:
        # Say so rather than passing quietly. `detect_eber_amplicon` runs inside
        # `count_bam` and needs {barcode: {umi: read_count}}; the enriched
        # Solo.out builder synthesises read_count=1 per UMI, so the amplicon
        # test cannot be computed there and must not be faked. An unchecked
        # `exclude` is exactly the silent failure this guard exists to stop.
        logger.warning(
            "eber_policy='exclude' could not be checked against the data: no "
            "per-library EBER verdict is available (enriched / Solo.out builds "
            "carry no per-UMI read support). If EBER is genuine signal in these "
            "libraries, excluding it drops real calls.")
        return "unverifiable"

    genuine = {name: (facts or {}).get("eber_verdict")
               for name, facts in judged.items()
               if (facts or {}).get("eber_policy_suggested") == "include"}
    if not genuine:
        return "verified"
    detail = "; ".join(f"{n} ({r})" for n, r in sorted(genuine.items()))
    raise ValueError(
        f"eber_policy is 'exclude' but EBER looks GENUINE per-cell signal in "
        f"{len(genuine)} librar{'y' if len(genuine) == 1 else 'ies'}: {detail}. "
        "Excluding it here drops real calls rather than protecting them "
        "(measured on Younis: 23.19 -> 0.43 EBV+ B cells per 10K). Set "
        "`eber_policy: include`, or `eber_policy_ack: true` to keep 'exclude' "
        "deliberately.")


def matrix_dir(cellranger_dir, sample_name=None):
    """Locate the filtered matrix directory under `cellranger_dir`.

    `cellranger count` writes `outs/filtered_feature_bc_matrix/`. `cellranger
    multi` writes `outs/per_sample_outs/<sample>/count/sample_filtered_feature_bc_matrix/`
    -- a different parent AND a different basename. rebveal only ever reads the
    matrix (it never opens the CellRanger BAM, whose reference carries no EBV
    contig), so supporting `multi` is purely a path-resolution problem.

    Args:
        cellranger_dir: The `outs/`-equivalent directory, or a `multi` run's
            `outs/` containing `per_sample_outs/`, or a single sample's
            `per_sample_outs/<s>/count/`.
        sample_name: Disambiguates a `multi` run carrying several samples.

    Raises:
        FileNotFoundError: When a `multi` layout holds several samples and
            `sample_name` matches none of them. Guessing a denominator would
            silently change every rate, so this refuses instead.

    Returns:
        `Path` to the matrix directory, or `None` if no layout matches.
    """
    root = Path(str(cellranger_dir))
    for sub in ("filtered_feature_bc_matrix",            # count
                "sample_filtered_feature_bc_matrix",     # multi, dir is .../count/
                "filtered"):                             # legacy
        if (root / sub).is_dir():
            return root / sub

    psd = root / "per_sample_outs"
    if psd.is_dir():
        cands = sorted(p for p in psd.iterdir()
                       if (p / "count" / "sample_filtered_feature_bc_matrix").is_dir())
        if sample_name is not None:
            for p in cands:
                if p.name == str(sample_name):
                    return p / "count" / "sample_filtered_feature_bc_matrix"
        if len(cands) == 1:
            return cands[0] / "count" / "sample_filtered_feature_bc_matrix"
        if cands:
            raise FileNotFoundError(
                f"{root} is a `cellranger multi` run with {len(cands)} samples "
                f"({', '.join(p.name for p in cands)}) and none matches "
                f"sample_name={sample_name!r}. Name the sample as it appears "
                "under per_sample_outs/, or point cellranger_dir at that "
                "sample's count/ directory -- picking one would silently "
                "change every rate.")
    return None


def _barcodes_file(cellranger_dir, sample_name=None):
    """Locate ``barcodes.tsv[.gz]`` under a CellRanger outs/-equivalent dir.

    Handles both `cellranger count` and `cellranger multi` layouts via
    :func:`matrix_dir`.
    """
    import os
    bases = ("barcodes.tsv.gz", "barcodes.tsv")

    md = matrix_dir(cellranger_dir, sample_name)
    if md is not None:
        for base in bases:
            if (md / base).exists():
                return md / base

    # Historical fallback: trees that keep barcodes directly under the outs dir,
    # or in a matrix dir that exists but was not selected above.
    for sub in ("filtered_feature_bc_matrix", "sample_filtered_feature_bc_matrix",
                "filtered", ""):
        for base in bases:
            cand = os.path.join(str(cellranger_dir), sub, base) if sub \
                else os.path.join(str(cellranger_dir), base)
            if os.path.exists(cand):
                return Path(cand)
    raise FileNotFoundError(
        f"no barcodes.tsv[.gz] under {cellranger_dir} -- cannot resolve a cell "
        "denominator, and guessing one would silently change every rate")


def denominator_summary(denominator) -> dict:
    """JSON-serialisable record for ``summary.json``.

    A rate written without this is unquotable: a reader cannot tell whether an
    enriched library borrowed a proper denominator or used its own inflated one.
    """
    return {
        "n_cells": denominator.n_cells,
        "source": denominator.source.value,
        "reliable": denominator.is_reliable,
        "provenance": denominator.provenance,
        "barcode_overlap_with_pair": denominator.overlap,
    }


def _annotate(sample_id, filtered_dir, nc, md, append):
    from rebveal._annotate_cells import annotate_sample
    annotate_sample(sample_id, filtered_dir, nc, md, append=append)


def _splice_scan(bam_paths, out_csv, ref_set=None):
    """Standard-path splice-scan stage (thin wrapper, patched in tests).

    Scans every sample's `ebv_only.bam` (the EBV-subset BAM `_align` writes
    alongside the STARsolo matrix -- see cli.py's `align` command) for
    canonical, anchored (MIN_M_BP=20) splice junctions via
    `rebveal._splice_scan.run_splice_scan`, and writes
    `<outdir>/splice/splice_scanner.csv` in the exact schema
    `_call_internal.py`'s `scanner_csv` reader expects. Without this stage,
    `HAS_SPLICE_SCANNER` is always False on the standard path and the
    splice-certain tier (+ EBNA1 splice corroboration) never fires.

    `ref_set` is resolved from the BAM's own contigs (see `_reference_set`).
    Because this CSV feeds the caller, a scan run against the wrong build is a
    wrong EBV+ call, not merely a wrong diagnostic: `is_canonical` and the gene
    membership of each junction both come from the reference. When it is
    `None`, `run_splice_scan` falls back to the packaged NC_007605 defaults.
    """
    from rebveal._splice_scan import run_splice_scan
    if ref_set is None:
        ref_set = _resolve_ref_set_from_bams([p for _, p in bam_paths])
    return run_splice_scan(bam_paths, out_csv, ref_set=ref_set)


def _resolve_ref_set_from_bams(paths):
    """Resolve the reference set from the first readable BAM's header.

    Returns None (and logs) rather than raising: the splice scan is a
    corroboration stage, so a failure to resolve should degrade to the old
    behaviour, not abort a cohort run.
    """
    from rebveal._reference_set import resolve_reference_set
    for p in paths:
        try:
            import pysam
            if not p or not Path(p).exists() or Path(p).stat().st_size == 0:
                continue
            with pysam.AlignmentFile(str(p), "rb") as bam:
                contigs = list(bam.references)
            if not contigs:
                continue
            rs = resolve_reference_set(contigs)
            logger.info("splice-scan reference: build %r from %s",
                        rs.build, Path(p).name)
            return rs
        except (OSError, ValueError) as exc:
            logger.warning("could not resolve reference set from %s: %s", p, exc)
            continue
    logger.warning("no BAM yielded a reference set; splice scan falls back to "
                   "the packaged NC_007605 defaults")
    return None


def _call(config_path):
    import rebveal
    call_py = Path(rebveal.__file__).parent / "_call_internal.py"
    _stage_run([sys.executable, str(call_py), "--config", config_path], "call")


# --------------------------------------------------------------------------- #
# Stage-output validation
#
# `_exists` used to be `os.path.exists(p) and (size > 0 or isdir(p))`, which
# returns True for ANY existing directory and for a 20-byte empty gzip. Both
# are what a crashed stage leaves behind: a STAR run that died after creating
# `Solo.out/` is then skipped forever, on every subsequent run, and the
# pipeline proceeds on nothing. A zero produced that way is indistinguishable
# from a biological zero -- which is precisely the failure mode this project
# has been bitten by (one batch job printed `EBVreads=0 ... barcodes=0` for
# five samples after a fatal STAR PARAMETERS error).
#
# Rule of thumb, applied below: confirm by CONTENT, never by path.
# --------------------------------------------------------------------------- #


def _gzip_has_content(path) -> bool:
    """True iff `path` is a readable gzip stream with at least one byte inside.

    An "empty" gzip is a valid ~20-byte file, so size alone can't tell it from
    a real (small) FASTQ.
    """
    try:
        with gzip.open(path, "rb") as fh:
            return bool(fh.read(1))
    except (OSError, EOFError):
        return False


def _bam_is_intact(path) -> bool:
    """True iff `samtools quickcheck` passes (BGZF EOF block present, header
    readable). Falls back to a gzip content check when samtools is absent --
    a BAM is BGZF, so a truncated one fails that too, just less thoroughly.
    """
    exe = shutil.which("samtools")
    if exe is None:
        return _gzip_has_content(path)
    try:
        return subprocess.run([exe, "quickcheck", str(path)],
                              stdout=subprocess.DEVNULL,
                              stderr=subprocess.DEVNULL).returncode == 0
    except OSError:
        return False


def _dir_has_content(path) -> bool:
    """True iff the directory tree holds at least one non-empty file."""
    for root, _dirs, files in os.walk(path):
        for name in files:
            try:
                if os.path.getsize(os.path.join(root, name)) > 0:
                    return True
            except OSError:
                continue
    return False


def _exists(p) -> bool:
    """True iff `p` exists AND carries real content (not just a path).

    Type-aware: BAMs go through `samtools quickcheck`, `.gz` files must
    decompress to at least one byte, directories must contain at least one
    non-empty file, everything else must be a non-empty file.
    """
    if not os.path.exists(p):
        return False
    if os.path.isdir(p):
        return _dir_has_content(p)
    try:
        if os.path.getsize(p) <= 0:
            return False
    except OSError:
        return False
    name = str(p)
    if name.endswith(".bam"):
        return _bam_is_intact(p)
    if name.endswith(".gz"):
        return _gzip_has_content(p)
    return True


#: Files STARsolo's raw matrix directory must actually contain. A `Solo.out/`
#: tree left behind by a STAR run that died mid-write passes a bare directory
#: check but has none of these.
_SOLO_REQUIRED = ("barcodes.tsv", "features.tsv", "matrix.mtx")


def _solo_matrix_ok(solo_dir) -> bool:
    """True iff `solo_dir` holds a complete, non-empty STARsolo raw matrix."""
    if not os.path.isdir(solo_dir):
        return False
    present = set(os.listdir(solo_dir))
    for stem in _SOLO_REQUIRED:
        match = next((f for f in present if f == stem or f == stem + ".gz"), None)
        if match is None:
            return False
        if not _exists(os.path.join(solo_dir, match)):
            return False
    return True


def _pkl_covers_samples(pkl_path: str, sample_names) -> bool:
    """True iff `pkl_path` is a loadable format-2 pickle whose top-level
    sample keys are a superset of `sample_names`.

    Guards against the incremental-config footgun: naively skipping the
    build stage just because *a* `rebveal_cell_genes.pkl` exists would leave
    a newly-added sample permanently missing from every downstream call once
    an earlier run already produced a pickle for the old (smaller) sample
    set. Checking actual coverage instead of mere existence forces a rebuild
    whenever `cfg["samples"]` grows.
    """
    if not _exists(pkl_path):
        return False
    try:
        with open(pkl_path, "rb") as f:
            data = pickle.load(f)
    except Exception:
        return False
    return set(sample_names) <= set(data.keys())


def _pkl_read_support_stale(pkl_path: str) -> bool:
    """Whether a counts pickle holds read support in an older unit.

    True for a BAM-counted pickle with at least 1 molecule whose sidecar does
    not record fragment counts: one built before 1.18.0, or one with no
    sidecar. A matrix-built pickle and a pickle with no molecules hold no read
    support, so they are never stale.

    Args:
        pkl_path: The run's counts pickle.
    """
    from rebveal._pickle_compat import carries_read_support, load_raw
    from rebveal._read_support import (UNIT_FRAGMENT, has_molecules,
                                       read_support_unit)
    try:
        raw = load_raw(Path(pkl_path))
    except (OSError, EOFError, pickle.UnpicklingError):
        return False
    if not has_molecules(raw) or not carries_read_support(Path(pkl_path), raw=raw):
        return False
    return read_support_unit(Path(pkl_path)) != UNIT_FRAGMENT


def _pkl_reusable(pkl_path: str, sample_names) -> bool:
    """Whether the build stage can reuse an existing counts pickle.

    The pickle must cover every sample (see `_pkl_covers_samples`). A
    BAM-counted pickle must also record that its read support counts sequenced
    fragments. One built before 1.18.0 counted both alignments of a read pair,
    so its numbers can be twice the true value, and it is rebuilt.

    Args:
        pkl_path: The run's counts pickle.
        sample_names: The samples this run needs.
    """
    if not _pkl_covers_samples(pkl_path, sample_names):
        return False
    if not _pkl_read_support_stale(pkl_path):
        return True
    logger.warning(
        "build: %s was counted by rebveal before 1.18.0, where the 2 alignments "
        "of one read pair counted as 2 reads. Rebuilding it from the BAMs.",
        pkl_path)
    return False


def _fastq_paths_exist(value: object) -> bool:
    """Whether a sample's `r1` or `r2` setting names files that all exist."""
    paths = value if isinstance(value, (list, tuple)) else str(value or "").split(",")
    paths = [str(p).strip() for p in paths if str(p).strip()]
    return bool(paths) and all(os.path.exists(p) for p in paths)


def _check_stale_pickle_can_be_recounted(counts_pkl: str, samples, out: str) -> None:
    """Say what a rerun over an older counts pickle is about to do.

    `rebveal run` recounts a pickle built before 1.18.0 from each sample's
    `ebv_only.bam`. When a BAM is gone the align stage runs again first, which
    can take hours, so that is logged with its reason. When the FASTQs are
    gone too there is nothing to recount from, and the run stops here with the
    ways forward instead of failing inside `extract`.

    Args:
        counts_pkl: The run's counts pickle.
        samples: The config's `samples` entries.
        out: The run's output directory.

    Raises:
        click.ClickException: A sample has neither a BAM nor FASTQs.
    """
    if not (_pkl_covers_samples(counts_pkl, [s["name"] for s in samples])
            and _pkl_read_support_stale(counts_pkl)):
        return
    no_bam, no_input = [], []
    for s in samples:
        name = s["name"]
        sdir = os.path.join(out, name)
        if _exists(os.path.join(sdir, "star", "ebv_only.bam")):
            continue
        no_bam.append(name)
        extracted = all(_exists(os.path.join(sdir, f"{name}_{end}.fq.gz"))
                        for end in ("R1", "cdna"))
        raw = _fastq_paths_exist(s.get("r1")) and _fastq_paths_exist(s.get("r2"))
        if not (extracted or raw):
            no_input.append(name)
    if no_input:
        import click
        from rebveal._read_support import ATTEST_KEY, ATTEST_SINGLE_RECORD
        raise click.ClickException(
            f"{counts_pkl} was counted by rebveal before 1.18.0 (or has no "
            ".reference.json sidecar) and has to be recounted, but there is "
            f"nothing to recount from for: {', '.join(no_input)}. Their "
            "star/ebv_only.bam is gone and so are their FASTQs.\n"
            "  What changed: before 1.18.0 the 2 alignments of one read pair "
            "(the R2 read and the cDNA recovered from a long R1) could count "
            "as 2 reads. From 1.18.0 a read pair counts once.\n"
            "  Ways forward:\n"
            "    1. Restore the BAMs or the FASTQs and run `rebveal run` "
            "again.\n"
            "    2. If these libraries have a 28 bp R1, or were aligned "
            "without R1 cDNA recovery, every read pair gave 1 record and the "
            "counts are unchanged. Call from the existing count file and say "
            f"so: `rebveal call --config {os.path.join(out, 'call_config.yaml')} "
            f"--read-support-attested {ATTEST_SINGLE_RECORD}` (or "
            f"`pipeline.{ATTEST_KEY}: {ATTEST_SINGLE_RECORD}` in that file). "
            "The outputs record that the unit was attested, not measured.\n"
            "  Results made with min_reads_per_umi: 1 and without the "
            "eber_candidate tier don't read read support and are unaffected.")
    if no_bam:
        logger.warning(
            "%s was counted by rebveal before 1.18.0 (or has no sidecar) and "
            "will be recounted. star/ebv_only.bam is missing for %s, so those "
            "samples are aligned again from their FASTQs first. If they have "
            "a 28 bp R1 the counts won't change: `rebveal call "
            "--read-support-attested single_record_per_pair` on the existing "
            "count file avoids the realignment.",
            counts_pkl, ", ".join(no_bam))


def _csv_covers_samples(path: str, sample_names) -> bool:
    """True iff `path` is a readable CSV whose `sample` column already
    covers every name in `sample_names` (same incremental-config rationale
    as `_pkl_covers_samples`, applied to any per-sample-row CSV stage output
    -- currently `rebveal_ncount.csv` (annotate stage) and
    `splice/splice_scanner.csv` (splice-scan stage)).

    Known limitation (splice-scan specifically): a sample with genuinely
    ZERO qualifying splice reads never appears in the `sample` column at all
    (the scanner only emits rows for barcodes with >=1 splice-junction read
    -- see `rebveal._splice_scan.build_scanner_rows`), so such a sample is
    never marked "covered" and the stage re-scans it on every subsequent
    `run_pipeline` call. That's a wasted-recompute cost, not a correctness
    bug: re-scanning a true-negative sample always reproduces the same
    (empty) result.
    """
    if not _exists(path):
        return False
    try:
        with open(path, newline="") as f:
            reader = csv.DictReader(f)
            if reader.fieldnames is None or "sample" not in reader.fieldnames:
                return False
            seen = {row["sample"] for row in reader}
    except Exception:
        return False
    return set(sample_names) <= seen


def _assert_hyb_index(star_index: str) -> None:
    """Check a hyb run's STAR index really is NC_007605-based.

    Reads `chrName.txt` from the index directory. Silent on an unreadable index
    (the existing `star_index` validation already covers absence); this guard
    exists only to catch a reference MISMATCH, which otherwise surfaces as
    `n_positive: 0`.
    """
    from rebveal._capture_mode import assert_hyb_reference
    names_file = os.path.join(str(star_index), "chrName.txt")
    if not os.path.exists(names_file):
        return
    try:
        with open(names_file) as fh:
            contigs = [l.strip() for l in fh if l.strip()]
    except OSError:
        return
    assert_hyb_reference(contigs)


def _log_reused(stage: str, sample: Optional[str] = None) -> None:
    """Say that a stage was skipped because its output is already there.

    A rerun that silently skips a finished stage looks the same as one that
    redid it, so a user who changed an input cannot tell it was not re-read.

    Args:
        stage: Stage name as the user knows it (``extract``, ``align``, ...).
        sample: Sample name for a per-sample stage; None for a cohort stage.
    """
    where = f"{sample}: " if sample is not None else ""
    logger.info("%s%s: reusing existing output (use --force to redo)", where, stage)


def _run_capture_pipeline(cfg: Dict, force: bool = False) -> None:
    """Hyb-capture (TWIST) end-to-end: extract -> align (NC_007605, relaxed
    splice) -> two-tier call -> combined positive_cells.csv.

    Reference is NC_007605 throughout (splice catalog + counting GTF live in
    `_capture_mode`); the call stage runs BOTH the splice-certainty tier and
    the counting-over-null tier, merged into one CSV with a `confidence`
    column. Kept structurally parallel to `run_pipeline` (same absolutize-out
    and idempotent extract/align), but the build/annotate/`_call_internal`
    stack is replaced by the two-tier caller.
    """
    import json
    from rebveal._capture_mode import (build_hyb_summary, combine_tiers,
                                        hyb_b_cell_counts, read_cell_barcodes,
                                        read_cell_ncount, write_positive_cells)

    out = os.path.abspath(cfg["output_dir"]); os.makedirs(out, exist_ok=True)
    whitelist = cfg.get("whitelist", "")
    star_index = cfg.get("star_index", "")
    fdr = cfg.get("pipeline", {}).get("fdr_t3", 0.01)
    umi_len = cfg.get("umi_len", 12)  # 10x chemistry: 12 = 5' v3 (default), 10 = 5' v2
    solo_strand = cfg.get("solo_strand", AUTO_SOLO_STRAND)  # resolved per sample
    threads = cfg.get("threads", 4)  # pigz worker count for the extract stage
    # STAR BAM-sort RAM headroom (see `load_run_config`/`_align`/`_align_hyb`).
    limit_bam_sort_ram = cfg.get("limit_bam_sort_ram") or auto_bam_sort_ram()
    bam_sorting_bins = cfg.get("bam_sorting_bins", 100)
    star_threads = cfg.get("star_threads") or auto_threads(fallback=8)  # NOT `threads`

    splice_all: Dict[str, list] = {}
    count_all: Dict[str, dict] = {}
    strand_by_sample: Dict[str, str] = {}
    for s in cfg["samples"]:
        name = s["name"]; cr = s["cellranger_dir"]; sdir = os.path.join(out, name)
        os.makedirs(sdir, exist_ok=True)
        # `rebveal extract SAMPLE --r1 --r2 --out-dir` (current CLI contract)
        # writes these exact sample-prefixed names -- barcode read + cDNA
        # read (see cli.py's `extract` command / rebveal._extract).
        eff_umi_len = _resolve_umi_len(s, umi_len)
        strand_by_sample[name] = _resolve_solo_strand(s, solo_strand)
        bc_fq = os.path.join(sdir, f"{name}_R1.fq.gz")
        cdna_fq = os.path.join(sdir, f"{name}_cdna.fq.gz")
        if force or not (_exists(bc_fq) and _exists(cdna_fq)):
            _extract(name, s.get("r1", ""), s.get("r2", ""), sdir,
                     umi_len=eff_umi_len, threads=threads)
        else:
            _log_reused("extract", name)
        # Refuse a mismatched reference BEFORE aligning. The hyb caller reads
        # NC_007605 coordinates; a V01555.2 index yields no features and the run
        # reports a clean, biological-looking zero. Checked here rather than
        # after, so the user loses seconds instead of node-hours.
        _assert_hyb_index(cfg.get("star_index", ""))
        star_dir = os.path.join(sdir, "star")
        # `align` (see cli.py) subsets the full BAM down to the EBV-mapped
        # reads and writes them to `ebv_only.bam`, deleting the big one. The
        # two-tier caller below only ever counts EBV reads anyway, so
        # pointing it at the small, pre-filtered `ebv_only.bam` instead of
        # the (potentially enormous) full BAM is behavior-preserving and
        # vastly cheaper.
        bam = os.path.join(star_dir, "ebv_only.bam")
        if force or not _exists(bam):
            _align_hyb(bc_fq, cdna_fq, star_index, whitelist, star_dir, umi_len=eff_umi_len,
                       limit_bam_sort_ram=limit_bam_sort_ram, bam_sorting_bins=bam_sorting_bins,
                       star_threads=star_threads,
                       solo_strand=strand_by_sample[name])
        else:
            _log_reused("align", name)
        _filtered = os.path.join(cr, "filtered_feature_bc_matrix")
        cell_barcodes = read_cell_barcodes(_filtered)
        # Same directory, same matrix, one extra read: the depth covariate that
        # keeps a deep ambient cell from being called for being deep.
        try:
            _ncount = read_cell_ncount(_filtered)
        except (FileNotFoundError, ValueError) as e:
            logger.warning(
                "%s: no per-cell depth from %s (%s). The counting tier will "
                "use a FLAT null, which calls deep cells preferentially. "
                "Treat this sample's hyb calls as depth-confounded.",
                name, _filtered, e)
            _ncount = None
        sc, cc = _capture_call(name, bam, cell_barcodes, fdr, ncount=_ncount)
        splice_all.update(sc); count_all.update(cc)

    rows = combine_tiers(splice_all, count_all)
    if not rows:
        # The standard path raises NoEbvReadsError here. Hyb reported a clean
        # zero instead, which on the most sensitive assay rebveal supports is
        # the most consequential silence in the codebase.
        logger.warning(
            "hyb run produced ZERO positive cells. Before reading this as "
            "biology, check: (1) the index is NC_007605-based, (2) the EBV-only "
            "BAM is non-empty, (3) the detection floor in "
            "rebveal_diagnostics.json says this library could have found "
            "anything. A zero is only biological if the library had power.")
    write_positive_cells(rows, os.path.join(out, "positive_cells.csv"))
    # `per_sample_calls` + `per_sample_b_cells` are what
    # `_collect_sample_diagnostics` reads to compute a detection floor. Without
    # them every hyb run reported `detection_floor: null` while its own
    # zero-call warning told the reader to go consult that floor.
    summary = build_hyb_summary(
        rows, [s["name"] for s in cfg["samples"]],
        b_cells=hyb_b_cell_counts(cfg, out))
    with open(os.path.join(out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # The hyb path is the TWIST/capture path, so its denominators are precisely
    # the ones that cannot be taken from the library's own cell calls. Emitting
    # diagnostics only from the standard pipeline left these runs with no
    # provenance, no power, and no funnel at all.
    try:
        write_run_diagnostics(out, cfg, _collect_sample_diagnostics(cfg, out))
    except Exception as exc:                                    # noqa: BLE001
        logger.error("could not write rebveal_diagnostics.json: %s", exc)
        try:
            with open(os.path.join(out, "rebveal_diagnostics.json"), "w") as fh:
                json.dump({"samples": {}, "error": str(exc), "warnings": [
                    "diagnostics failed; no number in this run is auditable"]},
                          fh, indent=2)
        except OSError:
            pass


def _collect_sample_diagnostics(cfg: Dict, out: str) -> Dict:
    """Gather per-sample counts for the diagnostics file.

    Returns only what can be READ from the run's own outputs. Any field it
    cannot establish is left ABSENT so the diagnostics writer records a null
    rather than inventing a value: a fabricated B-cell count would manufacture
    statistical power out of nothing, which is precisely the failure the
    detection floor exists to prevent.

    B cells come from ``rebveal_metadata.csv`` (``cell,is_b_cell``, written by
    the annotate stage as ``{sample}_{barcode}``). The metric this tool reports
    is EBV+ **B cells**, so this is the denominator, not a decoration.

    Args:
        cfg: Run config, for the sample list.
        out: Run output directory.

    Returns:
        ``{sample_name: {...}}`` with an entry for EVERY configured sample. A
        sample omitted from the output would read as a sample with nothing to
        report, which is not the same as one that was never processed.
    """
    per: Dict[str, Dict] = {}
    names = [s.get("name") for s in cfg.get("samples", []) if s.get("name")]
    for name in names:
        per[name] = {}

    # PREFER the call stage's own per-sample counts. `_call_internal` writes
    # `per_sample_calls` and `per_sample_b_cells` into summary.json, and those
    # are the SAME cell set the calls were made over -- unlike a metadata
    # recount, which for a capture-enriched library is taken from the
    # host-stripped matrix where almost nothing classifies as a B cell.
    summary = os.path.join(out, "summary.json")
    if os.path.exists(summary):
        try:
            with open(summary) as fh:
                sj = json.load(fh)
            calls = sj.get("per_sample_calls") or {}
            bcells = sj.get("per_sample_b_cells") or {}
            for n in names:
                if n in calls:
                    per[n]["ebv_cells"] = int(calls[n])
                if n in bcells:
                    per[n]["b_cells"] = int(bcells[n])
            if calls or bcells:
                return per
        except (OSError, ValueError, TypeError) as exc:
            logger.warning("could not read per-sample counts from %s: %s", summary, exc)

    md = os.path.join(out, "rebveal_metadata.csv")
    if not os.path.exists(md):
        logger.info("no rebveal_metadata.csv: B-cell counts unavailable, so no "
                    "detection floor will be computed (a total-cell count would "
                    "overstate power ~8x and is deliberately NOT substituted)")
        return per

    # Longest name first: sample IDs contain underscores (sampleC2_hyb), and
    # `cell` is `{sample}_{barcode}`, so a first-underscore split would shred
    # them and a shortest-first match would attribute sampleC2_hyb cells to
    # sampleC2.
    ordered = sorted(names, key=len, reverse=True)
    counts: Dict[str, int] = {n: 0 for n in names}
    seen_any = False
    try:
        with open(md, newline="") as fh:
            reader = csv.DictReader(fh)
            if not reader.fieldnames or "is_b_cell" not in reader.fieldnames:
                logger.warning("rebveal_metadata.csv has no is_b_cell column; "
                               "B-cell counts unavailable")
                return per
            for row in reader:
                cell = (row.get("cell") or "").strip()
                if not cell:
                    continue
                for n in ordered:
                    if cell.startswith(n + "_"):
                        seen_any = True
                        if (row.get("is_b_cell") or "").strip().upper() == "TRUE":
                            counts[n] += 1
                        break
    except (OSError, csv.Error) as exc:
        logger.warning("could not read %s: %s -- B-cell counts unavailable", md, exc)
        return per

    if not seen_any:
        logger.warning(
            "no `cell` prefix in %s matched any configured sample; B-cell "
            "counts unavailable (renamed sample, or metadata appended from a "
            "previous run?)", md)
        return per

    for n in names:
        per[n]["b_cells"] = counts[n]

    # W5: a capture-enriched library CANNOT supply its own B-cell count. Its
    # matrix is host-stripped (one capture library: median 89 UMI/cell vs its paired
    # GEX's 5,147), so the marker classifier assigns Unknown -> is_b_cell FALSE
    # to nearly everything and the detection floor would run on a near-zero
    # denominator -- while the denominator field two rows above it in the same
    # JSON correctly reports the paired library's cells.
    for s in cfg.get("samples", []):
        name, pair = s.get("name"), s.get("paired_sample")
        if not name or not _is_host_depleted(s, cfg):
            continue
        if not pair:
            # Infer the partner from the paired cellranger dir if named.
            pd = s.get("paired_cellranger_dir")
            pair = next((o for o in names if o != name and pd and o in str(pd)), None)
        if pair and pair in counts:
            per[name]["b_cells"] = counts[pair]
            logger.info("%s is host-depleted: taking its B-cell count (%d) from "
                        "the paired library %s", name, counts[pair], pair)
    return per


def write_run_diagnostics(out_dir: str, cfg: Dict, per_sample: Dict) -> str:
    """Write ``rebveal_diagnostics.json``: the evidence needed to judge the run.

    A count without its denominator, its power, and its failure mode is a
    number that gets over-read. Every retraction in this project's history came
    from a figure quoted without its caveat, so the run emits all three.

    Args:
        out_dir: Run output directory.
        cfg: Run config, for ``samples`` (cellranger_dir, enriched,
            paired_cellranger_dir).
        per_sample: ``{name: {"ebv_cells": int, "b_cells": int|None,
            "funnel": {...}|None}}``.

    Returns:
        Path to the written file.

    Notes:
        Best-effort by design. A sample whose inputs cannot be read is recorded
        with an ``error`` field rather than aborting a pipeline that otherwise
        succeeded -- but it is never silently dropped, because a missing sample
        reads as a sample with nothing to report.
    """
    from rebveal._detection_floor import detection_floor
    from rebveal._ebv_funnel import Funnel

    samples: Dict[str, Dict] = {}
    warnings_out: List[str] = []

    for s in cfg.get("samples", []):
        name = s.get("name")
        if not name:
            continue
        got = per_sample.get(name, {}) or {}
        rec: Dict = {"denominator": None, "detection_floor": None, "funnel": None}

        try:
            den = resolve_sample_denominator(s, cfg)
            rec["denominator"] = denominator_summary(den)
            if not den.is_reliable:
                warnings_out.append(
                    f"{name!r}: denominator is not reliable -- {den.provenance}")
        except (OSError, KeyError) as exc:
            rec["error"] = f"cannot resolve denominator: {exc}"
            warnings_out.append(f"{name!r}: {rec['error']}")

        b_cells = got.get("b_cells")
        observed = got.get("ebv_cells")
        if observed is None:
            # Defaulting to 0 would write "found nothing, and that zero is
            # reportable as absence" for a library that may have found plenty.
            rec["detection_floor"] = None
            warnings_out.append(
                f"{name!r}: EBV+ cell count unavailable, so no detection floor "
                "was computed. Do NOT read the absent value as zero.")
        elif b_cells is None:
            rec["detection_floor"] = None
            warnings_out.append(
                f"{name!r}: no B-cell count; detection floor not computed "
                "(a total-cell count would overstate power ~8x and is not "
                "substituted)")
        elif b_cells == 0:
            rec["detection_floor"] = None
            warnings_out.append(
                f"{name!r}: ZERO B cells. Any per-B-cell rate is UNDEFINED, "
                "not small.")
        else:
            try:
                fl = detection_floor(
                    n_b_cells=int(b_cells), observed=int(observed),
                    capture_enriched=_is_host_depleted(s, cfg))
                rec["detection_floor"] = {
                    "n_b_cells": fl.n_b_cells, "observed": fl.observed,
                    "expected_low": round(fl.expected_low, 3),
                    "expected_high": round(fl.expected_high, 3),
                    "power_low": round(fl.power_low, 4),
                    "power_high": round(fl.power_high, 4),
                    "verdict": fl.verdict.value,
                    "interpretable_negative": fl.is_interpretable_negative,
                    "report": fl.report,
                }
                if fl.observed == 0 and not fl.is_interpretable_negative:
                    warnings_out.append(
                        f"{name!r}: zero is NOT interpretable as absence "
                        f"({fl.verdict.value}); {fl.report}")
            except ValueError as exc:
                rec["detection_floor"] = None
                warnings_out.append(f"{name!r}: no detection floor: {exc}")

        fun = got.get("funnel")
        if fun:
            try:
                f = Funnel(**fun)
                rec["funnel"] = {"stage": f.stage.value, "report": f.report, **fun}
            except (TypeError, ValueError) as exc:
                rec["funnel"] = None
                warnings_out.append(f"{name!r}: funnel not recorded: {exc}")

        rec["ebv_cells"] = got.get("ebv_cells")
        samples[name] = rec

    # Read-support sensitivity. rebveal counts every UMI by default
    # (min_reads=1), so every run reports what the other thresholds would have
    # given. The threshold is the user's scientific choice, and leaving it
    # implicit is how it gets rediscovered rather than decided.
    read_support: Dict = {}
    pkl = os.path.join(out_dir, "rebveal_cell_genes.pkl")
    if os.path.exists(pkl):
        try:
            from rebveal._pickle_compat import (
                carries_read_support, load_raw, read_support_sensitivity)
            # Report the floor ACTUALLY in use, not a hardcoded 1. This was
            # literally `"current_min_reads": 1`, which would have misreported
            # provenance the moment the value became settable -- and a call set
            # whose molecule floor is not written down is not reproducible.
            cur_floor = int(
                (cfg.get("pipeline", {}) or {}).get("min_reads_per_umi", 1) or 1)
            # One load serves both summaries: a cohort pickle is large.
            raw = load_raw(Path(pkl))
            sens = read_support_sensitivity(Path(pkl), current=cur_floor, raw=raw)
            read_support = {
                "current_min_reads": cur_floor,
                "singleton_fraction": round(
                    float(next(iter(sens.values()))["singleton_fraction"]), 4),
                "by_threshold": {str(k): v for k, v in sens.items()},
                "note": (
                    f"This run counted every molecule (UMI) supported by at "
                    f"least {cur_floor} read pair(s) "
                    f"(pipeline.min_reads_per_umi={cur_floor}). The default is "
                    "1, which counts every molecule. A floor of 2 removes "
                    "molecules seen in a single read pair (the 2 reads of one "
                    "pair count once). The rows in "
                    "by_threshold show what each floor gives on this run; "
                    "docs/read_support.md covers how to choose."),
            }
            # The matrix substrate is already UMI-collapsed: its pickle stores
            # exactly 1 read per molecule, so the >=2 rows are a property of
            # the format and say nothing about the library, and a floor above
            # 1 is a setting that `_validate` rejects there.
            has_support = carries_read_support(Path(pkl), raw=raw)
            del raw
            if not has_support:
                read_support["note"] = (
                    "This run counted from the STARsolo matrix, which is "
                    "already UMI-collapsed and records no per-molecule read "
                    "support. Every molecule is stored with 1 read, so the "
                    "rows above 1 are not a measurement of this library and a "
                    "floor above 1 cannot be applied. To filter on read "
                    "support, count from the BAM (`count_substrate: bam`).")
            # Reported only while the floor is 1: at 2 or above the
            # single-read molecules are already excluded, so there is no gap
            # left to describe.
            cur = sens.get(cur_floor, {}).get("cells", 0)
            two = sens.get(2, {}).get("cells", 0)
            if has_support and cur_floor < 2 and cur and two < cur:
                warnings_out.append(
                    f"read-support: {cur} cells at min_reads={cur_floor} vs "
                    f"{two} at >=2 ({100*(cur-two)/cur:.0f}% of calls rest on "
                    "single-read molecules)")
        except Exception as exc:                            # noqa: BLE001
            logger.warning("read-support sensitivity unavailable: %s", exc)

    path = os.path.join(out_dir, "rebveal_diagnostics.json")
    with open(path, "w") as fh:
        json.dump({"samples": samples, "read_support": read_support,
                   "warnings": warnings_out}, fh, indent=2)
    for w in warnings_out:
        logger.warning("diagnostics: %s", w)
    return path


def select_one_sample(cfg: Dict, name: Optional[str] = None,
                      index: Optional[int] = None) -> Dict:
    """Narrow a cohort config to a single sample, in its own output directory.

    `run_pipeline` iterates `cfg["samples"]` sequentially, so a 12-sample config
    is one job that runs 12 samples back to back. On deep 5' libraries that is
    roughly ten days. The parallelism belongs to the scheduler -- each sample
    wants its own ~16 cores and ~90 GB, so several cannot share one node anyway.

    Splitting is statistically free: BH FDR correction is ALREADY per-sample
    (see `_call_internal`, "Per-sample BH FDR correction" -- pooling across
    samples with different null regimes violates the BH shared-null assumption
    and a noisy sample inflates calls in quieter ones). One sample per job gives
    the same calls as the whole cohort in one config.

    `output_dir` is nested under the sample name because `rebveal_ncount.csv`
    and `rebveal_metadata.csv` are shared files that each sample APPENDS to.
    Concurrent array tasks pointed at one directory would interleave writes into
    them, so isolating the directory is what makes the parallelism safe rather
    than merely faster.

    Args:
        cfg: A loaded run config.
        name: Sample name to keep. Mutually exclusive with `index`.
        index: 0-based position in `cfg["samples"]`, for `$SLURM_ARRAY_TASK_ID`.

    Returns:
        A shallow copy with one sample and a nested `output_dir`.

    Raises:
        ValueError: Neither or both selectors given, no such sample, or the
            index is out of range. Out-of-range is an error and not a silent
            no-op: an array sized wrongly against the config would otherwise
            leave samples quietly unprocessed.
    """
    if (name is None) == (index is None):
        raise ValueError("select_one_sample needs exactly one of name/index")

    samples = list(cfg.get("samples") or ())
    if not samples:
        raise ValueError("config lists no samples")

    if index is not None:
        if not 0 <= index < len(samples):
            raise ValueError(
                f"sample index {index} is out of range: the config lists "
                f"{len(samples)} sample(s), so valid indices are 0.."
                f"{len(samples) - 1}. Check the SBATCH --array range against "
                f"the config."
            )
        chosen = samples[index]
    else:
        matches = [s for s in samples if s.get("name") == name]
        if not matches:
            raise ValueError(
                f"no sample named {name!r} in this config. It lists: "
                f"{[s.get('name') for s in samples]}"
            )
        chosen = matches[0]

    narrowed = dict(cfg)
    # The whole config's sample list travels with the one-sample task: whether
    # a bare barcode in `metadata:` can be assigned to a sample depends on how
    # many samples the CONFIG has, not on how many this task runs.
    narrowed["cohort_samples"] = [str(s.get("name")) for s in samples
                                  if isinstance(s, dict) and s.get("name")]
    narrowed["samples"] = [chosen]
    narrowed["output_dir"] = os.path.join(cfg["output_dir"], str(chosen["name"]))
    logger.info("selected sample %s; output_dir -> %s",
                chosen["name"], narrowed["output_dir"])
    return narrowed


def run_pipeline(cfg: Dict, force: bool = False) -> None:
    # A named error beats `KeyError: 'samples'` from 40 lines down. Runs for
    # library callers too, who never went through `load_run_config`.
    _require_config_keys(cfg)
    # capture_mode routing: 'hyb' takes the NC_007605 two-tier path; anything
    # else (default 'standard' / absent) falls through to the byte-identical
    # legacy pipeline below.
    if cfg.get("capture_mode", "standard") == "hyb":
        return _run_capture_pipeline(cfg, force=force)
    # `out` MUST be absolute: `_call_internal.py` resolves a relative
    # `output_dir` (read back from the `call_config.yaml` we write below)
    # against the *config file's own directory* -- which is itself inside
    # `out`. A relative `out` here would therefore double
    # (e.g. `results/x/results/x`) once `_call_internal.py` re-resolves it.
    out = os.path.abspath(cfg["output_dir"]); os.makedirs(out, exist_ok=True)
    whitelist = cfg.get("whitelist", "")
    star_index = cfg.get("star_index", "")
    umi_len = cfg.get("umi_len", 12)  # 10x chemistry: 12 = 5' v3 (default), 10 = 5' v2
    solo_strand = cfg.get("solo_strand", AUTO_SOLO_STRAND)  # resolved per sample
    threads = cfg.get("threads", 4)  # pigz worker count for the extract stage
    # STAR BAM-sort RAM headroom (see `load_run_config`/`_align`/`_align_hyb`).
    limit_bam_sort_ram = cfg.get("limit_bam_sort_ram") or auto_bam_sort_ram()
    bam_sorting_bins = cfg.get("bam_sorting_bins", 100)
    star_threads = cfg.get("star_threads") or auto_threads(fallback=8)  # NOT `threads`
    counts_pkl = os.path.join(out, "rebveal_cell_genes.pkl")
    nc = os.path.join(out, "rebveal_ncount.csv"); md = os.path.join(out, "rebveal_metadata.csv")
    user_meta = cfg.get("metadata")
    if user_meta:
        _validate_user_metadata(user_meta)
    sample_names = [s["name"] for s in cfg["samples"]]
    if not force and not cfg.get("enriched", False):
        _check_stale_pickle_can_be_recounted(counts_pkl, cfg["samples"], out)

    # Stage 1+2 per sample: extract -> align (idempotent, per-sample outputs).
    # NOTE (config-schema): `s["cellranger_dir"]` must be the outs/-equivalent
    # directory that directly contains `filtered_feature_bc_matrix/` (read by
    # Stage 4's marker annotation; the CellRanger BAM is never opened), or a
    # `cellranger multi` layout -- see `matrix_dir`. `s["r1"]`/`s["r2"]`
    # are the sequencer's raw R1/R2 FASTQs (current `extract` CLI contract);
    # a CellRanger BAM never stores R1's own cDNA, so extract can't derive
    # them from `cellranger_dir` alone.
    solo_dirs = []
    ebv_bam_paths = []
    strand_by_sample: Dict[str, str] = {}
    for s in cfg["samples"]:
        name = s["name"]; sdir = os.path.join(out, name)
        os.makedirs(sdir, exist_ok=True)
        # `rebveal extract SAMPLE --r1 --r2 --out-dir` (current CLI contract)
        # writes these exact sample-prefixed names -- barcode read + cDNA
        # read -- must match here for the skip-check to be correct.
        eff_umi_len = _resolve_umi_len(s, umi_len)
        strand_by_sample[name] = _resolve_solo_strand(s, solo_strand)
        bc_fq = os.path.join(sdir, f"{name}_R1.fq.gz")
        cdna_fq = os.path.join(sdir, f"{name}_cdna.fq.gz")
        if force or not (_exists(bc_fq) and _exists(cdna_fq)):
            _extract(name, s.get("r1", ""), s.get("r2", ""), sdir,
                     umi_len=eff_umi_len, threads=threads)
        else:
            _log_reused("extract", name)
        star_dir = os.path.join(sdir, "star")
        solo = os.path.join(star_dir, "Solo.out", "GeneFull_ExonOverIntron", "raw")
        # `align` (see cli.py) subsets the full BAM down to the EBV-mapped
        # reads and writes them to `ebv_only.bam` (deleting the big one).
        # Both the splice-scan stage (below) AND the cell-gene build stage
        # (`_build`/`build_cohort_pickle`, Stage 3) only ever count reads on
        # the EBV contig (`_build_pickle.count_bam`'s own contig guard drops
        # everything else), so pointing BOTH at this small, pre-filtered BAM
        # instead of a full host+EBV BAM is behavior-preserving for EBV
        # counts and vastly cheaper on deep libraries.
        ebv_bam = os.path.join(star_dir, "ebv_only.bam")
        # Skip-check gates on BOTH artifacts `align` produces, and on CONTENT
        # rather than mere existence. Two separate live failures motivated the
        # two halves, and either half alone still lets one of them through:
        #
        #   - A STAR run that died mid-write leaves a `Solo.out/` that exists
        #     and is incomplete. `_exists` is true for any directory, and true
        #     for a 20-byte empty gzip, so an existence check treats that as
        #     done -- permanently, on every later run. Hence
        #     `_solo_matrix_ok`, which validates all three Solo files.
        #   - A run killed between Solo counting and the EBV subset (e.g. by a
        #     disk quota) leaves a COMPLETE `raw/` with a real matrix.mtx next
        #     to NO ebv_only.bam. Align was then skipped on the rerun,
        #     splice-scan silently wrote 0 rows off the missing BAM, and
        #     build-pickle died on a truncated one. Two real libraries were in
        #     exactly that state at once. Hence the `ebv_bam` term.
        if force or not (_solo_matrix_ok(solo) and _exists(ebv_bam)):
            _align(bc_fq, cdna_fq, star_index, whitelist, star_dir, umi_len=eff_umi_len,
                   limit_bam_sort_ram=limit_bam_sort_ram, bam_sorting_bins=bam_sorting_bins,
                   star_threads=star_threads,
                   solo_strand=strand_by_sample[name])
        else:
            _log_reused("align", name)
        solo_dirs.append((name, solo))
        ebv_bam_paths.append((name, ebv_bam))

    # Stage 2.5: splice-scan. Scans each sample's `ebv_only.bam` for
    # canonical, anchored (MIN_M_BP=20) splice junctions and writes
    # `<outdir>/splice/splice_scanner.csv` in the exact schema
    # `_call_internal.py`'s `scanner_csv` reader expects
    # (`CFG['splice_scanner_csv']`). Without this stage, `HAS_SPLICE_SCANNER`
    # is always False on the standard path and the splice-certain tier
    # (+ EBNA1 splice corroboration) never fires -- see
    # `rebveal._splice_scan.run_splice_scan`.
    splice_csv = os.path.join(out, "splice", "splice_scanner.csv")
    if force or not _csv_covers_samples(splice_csv, sample_names):
        _splice_scan(ebv_bam_paths, splice_csv)
    else:
        _log_reused("splice-scan")

    # Stage 3: build the merged counts pickle in one shot (idempotent on the
    # final merged output, not per-sample -- there's only one
    # rebveal_cell_genes.pkl). Branches on cfg["enriched"]: the matrix-based
    # build_counts for enriched cohorts, or the BAM-based build_cohort_pickle
    # for standard 10x cohorts (see `_build`) -- fed `ebv_bam_paths` (see
    # above: `count_bam`'s own contig guard only ever counts EBV-contig
    # reads, so this is behavior-preserving and far cheaper than the full
    # host+EBV BAM on deep libraries).
    enriched = cfg.get("enriched", False)
    build_samples = solo_dirs if enriched else ebv_bam_paths
    if force or not _pkl_reusable(counts_pkl, sample_names):
        _build(build_samples, counts_pkl, enriched,
               gtf=cfg.get("gtf"),
               ebv_contigs=(cfg.get("pipeline", {}) or {}).get("ebv_contigs"),
               # Without this key the only way to override the splice-motif
               # reference would be to edit the package.
               ref_fasta=cfg.get("reference_fasta"))
    else:
        _log_reused("build")
    # A sample with no EBV reads no longer stops the build (see
    # `_build_pickle._assert_reads_survived`), so say which ones they were here,
    # next to STAR's host mapping rate: the full BAM is already deleted, and
    # that rate is what separates "no EBV reads" from "nothing aligned". The
    # second raises. BAM-substrate builds only: the Solo-matrix build writes no
    # sidecar, and one left behind by an earlier BAM build of this output_dir
    # would describe a different pickle.
    if not enriched:
        from rebveal._zero_ebv import report_zero_ebv_samples
        for _line in report_zero_ebv_samples(
                counts_pkl, {n: os.path.dirname(b) for n, b in ebv_bam_paths}):
            logger.warning("[zero-EBV] %s", _line)
    for _name, _measured in _solo_strand_contradictions(counts_pkl, strand_by_sample).items():
        logger.warning(
            "%s: aligned with --soloStrand %s, but its EBV reads measure %s to "
            "their genes, which is what the OTHER setting expects. This looks "
            "like a 10x %s library. STARsolo's count matrix for it is "
            "strand-inverted; set `solo_strand` on this sample and rerun with "
            "--force.", _name, strand_by_sample[_name], _measured,
            "3'" if _measured == "sense" else "5'")

    # Stage 4: annotate. This always runs (subject to the same coverage-based
    # skip check) regardless of whether the user supplied their own
    # metadata -- `_annotate` is the only producer of `rebveal_ncount.csv`,
    # which the caller opens unconditionally, so skipping it whenever
    # `cfg["metadata"]` is set would leave that file missing on a first run.
    if force or not (_csv_covers_samples(nc, sample_names) and _exists(md)):
        for i, s in enumerate(cfg["samples"]):
            # Resolve the layout rather than assuming `cellranger count`; a
            # `multi` run keeps the matrix at
            # per_sample_outs/<sample>/count/sample_filtered_feature_bc_matrix/.
            # Falls back to the historical path when nothing resolves: existence
            # is preflight's job, and raising here would turn a tolerated
            # absence into a hard failure well beyond supporting a new layout.
            try:
                resolved = matrix_dir(s["cellranger_dir"], s.get("name"))
            except FileNotFoundError:
                resolved = None
            filt = str(resolved) if resolved is not None else os.path.join(
                s["cellranger_dir"], "filtered_feature_bc_matrix")
            _annotate(s["name"], filt, nc, md, append=(i > 0))
    else:
        _log_reused("annotate")

    # User-supplied metadata wins: written over the auto-generated
    # metadata.csv *after* annotate has run, so `rebveal_ncount.csv` always
    # exists but the user's B-cell/cell-type labels are the ones the caller
    # actually reads. `_normalize_metadata` copies byte-for-byte when the file
    # already carries an explicit is_b_cell column, and otherwise translates a
    # free-text celltype column into is_b_cell/is_t_cell so
    # `_call_internal.py`'s three exact literals ('B_cell', 'Plasma_cell',
    # 'Plasma') don't silently miss standard Azimuth labels.
    if user_meta:
        _normalize_metadata(user_meta, md)
    # The scan ran before any label existed; now that the labels are final,
    # make its two per-cell flags true. Output only: nothing reads them back.
    try:
        _fill_scanner_cell_flags(splice_csv, md, sample_names,
                                 cohort=cfg.get("cohort_samples"))
    except (OSError, csv.Error) as exc:
        logger.warning("could not fill is_known_cell/is_b_cell in %s: %s",
                       splice_csv, exc)

    # Stage 5: write the caller config and call (always runs).
    # `eber_policy` is applied here as well as in `load_run_config`, because a
    # library caller can hand `run_pipeline` a raw dict that never went through
    # it. The key itself is recorded in the caller config as the cross-module
    # handoff (see DEFAULT_EBER_POLICY).
    _check_eber_candidates_setting(cfg)
    _check_read_support_attested(cfg)
    policy, policy_source = resolve_configured_eber_policy(cfg)
    eber_check = _assert_eber_policy_matches_data(counts_pkl, policy, cfg)
    eber_amplicon_libs = (sorted(_eber_amplicon_libraries(counts_pkl))
                          if eber_check == "amplicon_suspected" else [])
    latency_genes = _apply_eber_policy(
        cfg.get("latency_genes",
                _DEF_LATENCY if policy == "include" else _DEF_LATENCY_NO_EBER),
        policy,
    )
    # Hand the resolved substrate to the caller. Without it `_call_internal`
    # loads the NC_007605 splice patterns by default, and 22 of the 23 patterns
    # differ between the two bundled references -- so on a rescue BAM the
    # latency flags and the EBNA1 corroboration silently match nothing.
    call_contigs = []
    try:
        rs = _resolve_ref_set_from_bams([p for _, p in ebv_bam_paths])
        if rs is not None:
            call_contigs = sorted(rs.contigs)
    except Exception as exc:                                    # noqa: BLE001
        logger.warning("could not record substrate contigs for the caller: %s",
                       exc)

    call_cfg = os.path.join(out, "call_config.yaml")
    with open(call_cfg, "w") as f:
        yaml.safe_dump({"samples": [{"name": s["name"]} for s in cfg["samples"]],
                        # Every sample of the study config, which is more than
                        # `samples` under `--sample`; see `select_one_sample`.
                        "cohort_samples": list(cfg.get("cohort_samples")
                                               or sample_names),
                        "metadata_reference_dirs":
                            _paired_reference_dirs(cfg["samples"]),
                        "output_dir": out, "pipeline": cfg.get("pipeline", {}),
                        "eber_policy": policy,
                        # Whether anyone chose that policy, and the prep a
                        # default came from; both reach the answer file.
                        "eber_policy_source": policy_source,
                        "library_prep": cfg.get("library_prep"),
                        "eber_policy_check_libraries": eber_amplicon_libs,
                        # Carries an UNVERIFIED exclusion to the answer file.
                        # A warning is invisible in a long run, which is the
                        # same reason this guard raises in its other branch.
                        "eber_policy_check": eber_check,
                        "ebv_contigs": call_contigs,
                        "latency_genes": latency_genes,
                        "lytic_genes": cfg.get("lytic_genes", _DEF_LYTIC)}, f)
    _call(call_cfg)

    # Emit the evidence needed to judge these numbers. Best-effort: a
    # diagnostics failure must never discard a completed run's results.
    try:
        write_run_diagnostics(out, cfg, _collect_sample_diagnostics(cfg, out))
    except Exception as exc:                                    # noqa: BLE001
        # W11: an ABSENT file reads to downstream tooling as "nothing to
        # report". Write a stub so the failure is visible instead.
        logger.error("could not write rebveal_diagnostics.json: %s", exc)
        try:
            with open(os.path.join(out, "rebveal_diagnostics.json"), "w") as fh:
                json.dump({"samples": {}, "error": str(exc), "warnings": [
                    "diagnostics failed; no number in this run is auditable"]},
                          fh, indent=2)
        except OSError:
            pass
