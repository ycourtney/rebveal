"""Derive primer-amplicon YAML references from bare primer sequences.

Maps each bare (handle-stripped) primer to the canonical reference
(NC_007605 by default; V01555.2 selectable via --ref v01555) in four steps:

1. exact forward match.
2. exact reverse-complement match.
3. <=2 mismatch WITH a matched 3' base (forward, then reverse), lowest
   mismatch count wins.
4. exon-confirmed exception: if there is EXACTLY ONE <=2mm hit anywhere in
   the genome on either strand (anchor-agnostic) AND that hit falls inside
   the intended gene's GTF exon, accept it. This resolves primers whose sole
   mismatch against the reference is their 3'-terminal base. This is a
   documented, narrowly-scoped exception, not a global rule change.

Primers that resolve under none of the four rules are OMITTED from the
emitted YAML (not dropped silently, and the generator does not raise): they
are collected and written as a header comment in the emitted file and must
also be listed in schema.md's "Omitted primers" section with their
best-match evidence.

Emits a panel YAML that _enriched.load_panel consumes. Reproducible; do not
hand-edit the YAML.

Usage: python tools/build_primer_reference.py v1 > \
    src/rebveal/reference/primers/nc007605/v1.yaml
(defaults to --ref nc007605; pass --ref v01555 to regenerate the V01555.2
panel into src/rebveal/reference/primers/v1.yaml instead)

Only the published v1 pool is defined here. The sequences of later pools are
not part of the public tree.
"""
from __future__ import annotations
import sys, pathlib
from typing import List, NamedTuple, Optional, Sequence, Tuple

_PKG_ROOT = pathlib.Path(__file__).resolve().parent.parent / "src" / "rebveal"
# Canonical reference decision (2026-07-27): NC_007605 (RefSeq; matches capture_mode). V01555.2 kept selectable for legacy panels via `--ref v01555`.
_REFS = {
    "nc007605": (_PKG_ROOT / "reference" / "NC_007605.fna", _PKG_ROOT / "reference" / "ebv_nc007605.gtf"),
    "v01555":   (_PKG_ROOT / "reference" / "V01555.2.fna", _PKG_ROOT / "reference" / "ebv_v01555.2.gtf"),
}
# Contig name stamped into the emitted YAML's `reference:` header, keyed the
# same as _REFS. Must track whichever --ref was actually chosen (note:
# a prior version hardcoded "V01555.2" here regardless of --ref, mislabeling
# every nc007605 panel's header).
_REF_CONTIG_NAMES = {
    "nc007605": "NC_007605.1",
    "v01555": "V01555.2",
}
_REF_KEY = "nc007605"
_REF, _GTF = _REFS[_REF_KEY]
AMPLICON_FLANK = 150

# Primers already documented (by the V1 primer audit,
# V1 panel audit) as having no <=2mm hit anywhere in V01555.2 under any
# anchor rule. Used only to annotate schema.md/omission comments.
_KNOWN_V1_AUDIT_FAILS = {"BZLF1", "LF2", "LF3", "LMP2_a"}

# V1 panel: transcribed verbatim from the 23 tuples in the V1_PRIMERS list of
# the V1 primer panel audit. Sequences are
# already bare (no 22nt handle) as used by that audit script.
V1: List[Tuple[str, str, str]] = [
    ("BALF4", "BALF4", "CTTCTGCGTAGGCCTGGAAA"),
    ("BALF5", "BALF5", "CTTTCTCGCCCCCTTCACTC"),
    ("BARF1", "BARF1", "CTCCCATCCTTTTCCTTCATAAC"),
    ("BHLF1", "BHLF1", "AGGCGGTTGACATGTAGGTG"),
    ("BHRF1", "BHRF1", "CGCTTGCAAATTACGTGTGT"),
    ("BILF1", "BILF1", "CACCTGGTTCTTGAGAGAGTCC"),
    ("BWRF", "BWRF1", "GACTGGGGTGGACACAGGG"),
    ("BZLF1", "BZLF1", "AGCAGCCACCTCACGGTAGT"),  # lowercase c in source normalized
    ("EBER1", "EBER1", "AAAACATGCGGACCACCAGC"),
    ("EBER2_a", "EBER2", "GCCGAATACCCTTCTCCCAG"),
    ("EBER2_b", "EBER2", "TAGCGGACAAGCCGAATACCCT"),
    ("EBNA1", "EBNA1", "CCTCCTTCATCTCCGTCATCT"),
    ("EBNA2", "BYRF1_EBNA2", "AGCTAGGAGATTCTGTTGTCTCAAA"),
    ("EBNA3B", "EBNA3B", "TAAATGCACCTTGACTGTAATCACT"),
    ("EBNA3C", "EBNA3C", "TAAATGCACCTTGACTGTAATCACT"),
    ("LF2", "LF2", "CTTCCCCGGGAATGTGTGAA"),
    ("LF3", "LF3", "GTTCCGGCCCTGGAGCTC"),
    ("LMP1", "LMP1", "GGAACCAGAAGAACCCAAAAG"),
    ("LMP2_a", "LMP2A", "TCTGGTGGGCATTCTTTATAC"),
    ("LMP2_b", "LMP2A", "AGCATATAGGAACAGTCGTGCC"),
    ("RPMS", "RPMS1", "CACTTCCTCTACAGACGGGC"),
    ("BRLF1", "BRLF1", "GAGGACGGGATAGGTGAACA"),
    ("Wp", "BWRF1", "CCCTGAAGGTGAACCGCTTA"),  # W promoter feeds into BWRF1
]
#: Panels this script can build. `v1` is the published 23-primer pool. The
#: later pools are unpublished and their sequences are kept in a separate
#: module that is not part of the public tree; when that module sits next to
#: this file, its panels are added here.
PANELS = {"v1": V1}
try:
    from build_primer_reference_private import PRIVATE_PANELS
except ImportError:
    PRIVATE_PANELS = {}
PANELS.update(PRIVATE_PANELS)

_COMP = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}
def _rc(s: str) -> str:
    return "".join(_COMP.get(c, "N") for c in reversed(s))

def _load_genome() -> str:
    return "".join(l.strip() for l in open(_REF) if not l.startswith(">")).upper()

def find_exact(genome: str, seq: str) -> List[int]:
    """1-based start positions of every exact forward-strand match."""
    out, i = [], genome.find(seq)
    while i != -1:
        out.append(i + 1)
        i = genome.find(seq, i + 1)
    return out

def _scan(g: str, seq: str, max_mm: int) -> List[Tuple[int, int, bool]]:
    """All (1-based start in g, mismatch count, matched-3'-base) with mm<=max_mm."""
    L = len(seq)
    last = seq[-1]
    hits = []
    for i in range(len(g) - L + 1):
        window = g[i:i + L]
        mm = sum(1 for a, b in zip(window, seq) if a != b)
        if mm <= max_mm:
            hits.append((i + 1, mm, window[-1] == last))
    return hits

def find_near(genome: str, seq: str, max_mm: int = 2) -> List[Tuple[int, int]]:
    """(1-based start, mismatch count) with <=max_mm and a matched 3' base."""
    return [(pos, mm) for pos, mm, ok in _scan(genome, seq, max_mm) if ok]

def _to_fwd_pos(raw_rc_pos: int, seq_len: int, rc_genome_len: int) -> int:
    return rc_genome_len - raw_rc_pos - seq_len + 2

def _exons_for_gene(gtf_intervals: Sequence[Tuple[int, ...]], gene: str) -> List[Tuple[int, int]]:
    # Index rather than unpack: load_gtf_intervals returns
    # (start, end, gene, contig, strand) and has grown fields over time.
    return [(iv[0], iv[1]) for iv in gtf_intervals if iv[2] == gene]

def _overlaps_exon(fwd_pos: int, seq_len: int, exons: Sequence[Tuple[int, int]]) -> bool:
    """fwd_pos is 1-based; exons are 0-based half-open (as load_gtf_intervals returns)."""
    start0 = fwd_pos - 1
    end0 = start0 + seq_len
    return any(s < end0 and start0 < e for s, e in exons)

def _best_match_anywhere(
    genome: str, rc_genome: str, rc_genome_len: int, seq: str, cap: int = 10
) -> Optional[Tuple[int, int, str]]:
    """Widen the scan (only used to document unmapped primers) to find the
    single lowest-mismatch hit anywhere on either strand. Returns
    (mismatch_count, fwd_pos, strand) or None if nothing at all is found
    within `cap` mismatches.
    """
    candidates: List[Tuple[int, int, str]] = []
    for pos, mm, _ in _scan(genome, seq, cap):
        candidates.append((mm, pos, "+"))
    for pos, mm, _ in _scan(rc_genome, seq, cap):
        candidates.append((mm, _to_fwd_pos(pos, len(seq), rc_genome_len), "-"))
    if not candidates:
        return None
    return min(candidates, key=lambda t: t[0])

class Unmapped(NamedTuple):
    """Sentinel carrying best-match evidence for a primer resolved by none
    of rules 1-4 (omit from the YAML, document in schema.md)."""
    best_mm: Optional[int]
    best_pos: Optional[int]
    best_strand: Optional[str]

def resolve_amplicon(
    name: str,
    gene: str,
    seq: str,
    genome: str,
    rc_genome: str,
    rc_genome_len: int,
    gtf_intervals: Sequence[Tuple[int, int, str]],
    flank: int = AMPLICON_FLANK,
):
    """Return (strand, amplicon_start, amplicon_end, provenance) 1-based
    inclusive, or an `Unmapped` instance if no rule (1-4) resolves the
    primer. Never raises for an unmappable primer.
    """
    # 1. exact forward
    f = find_exact(genome, seq)
    if f:
        pos = f[0]
        return "+", max(1, pos - flank), pos + len(seq) - 1 + flank, f"exact fwd @{pos}"
    # 2. exact reverse-complement
    r = find_exact(genome, _rc(seq))
    if r:
        pos = r[0]
        return "-", max(1, pos - flank), pos + len(seq) - 1 + flank, f"exact rev @{pos}"

    # One genome-wide <=2mm scan per strand, reused by rules 3 and 4.
    fwd_hits = _scan(genome, seq, 2)     # (pos in genome, mm, anchor_ok)
    rev_hits = _scan(rc_genome, seq, 2)  # (pos in rc_genome, mm, anchor_ok)

    # 3. <=2mm WITH matched 3' base, forward then reverse, lowest mismatch.
    fwd_anchor = sorted(((p, mm) for p, mm, ok in fwd_hits if ok), key=lambda t: t[1])
    if fwd_anchor:
        pos, mm = fwd_anchor[0]
        return "+", max(1, pos - flank), pos + len(seq) - 1 + flank, f"{mm}mm + @{pos}"
    rev_anchor = sorted(((p, mm) for p, mm, ok in rev_hits if ok), key=lambda t: t[1])
    if rev_anchor:
        raw, mm = rev_anchor[0]
        pos = _to_fwd_pos(raw, len(seq), rc_genome_len)
        return "-", max(1, pos - flank), pos + len(seq) - 1 + flank, f"{mm}mm - @{pos}"

    # 4. Exon-confirmed exception: exactly one <=2mm hit anywhere
    # in the genome, on either strand, anchor-agnostic -- AND it falls inside
    # the intended gene's GTF exon.
    all_hits = [(p, "+", mm) for p, mm, _ in fwd_hits]
    all_hits += [(_to_fwd_pos(p, len(seq), rc_genome_len), "-", mm) for p, mm, _ in rev_hits]
    if len(all_hits) == 1:
        pos, strand, mm = all_hits[0]
        exons = _exons_for_gene(gtf_intervals, gene)
        if _overlaps_exon(pos, len(seq), exons):
            prov = f"{mm}mm no-anchor exon-confirmed @{pos}"
            return strand, max(1, pos - flank), pos + len(seq) - 1 + flank, prov

    # 5. Unmapped: do not raise. Report the best evidence found so
    # the caller can omit this primer and document it in schema.md.
    best = _best_match_anywhere(genome, rc_genome, rc_genome_len, seq)
    if best is None:
        return Unmapped(None, None, None)
    mm, pos, strand = best
    return Unmapped(mm, pos, strand)

def main(panel_name: str) -> None:
    genome = _load_genome()
    rc_genome = _rc(genome)
    rc_len = len(genome)
    from rebveal._build_pickle import load_gtf_intervals
    gtf_intervals = load_gtf_intervals(_GTF)

    resolved: List[Tuple[str, str, str, str, int, int, str]] = []
    omitted: List[Tuple[str, str, Unmapped]] = []
    for name, gene, seq in PANELS[panel_name]:
        result = resolve_amplicon(name, gene, seq, genome, rc_genome, rc_len, gtf_intervals)
        if isinstance(result, Unmapped):
            omitted.append((name, gene, result))
        else:
            strand, start, end, prov = result
            resolved.append((name, gene, seq, strand, start, end, prov))

    if omitted:
        print("# Omitted primers (no acceptable mapping under rules 1-4 of")
        print("# tools/build_primer_reference.py; see schema.md 'Omitted primers'")
        print("# section for full evidence):")
        for name, gene, u in omitted:
            known = " [known V1-panel FAIL vs V01555.2]" if name in _KNOWN_V1_AUDIT_FAILS else ""
            if u.best_mm is None:
                evidence = "no hit found within 10 mismatches on either strand"
            else:
                evidence = f"best match {u.best_mm}mm, {u.best_strand} strand, @{u.best_pos}"
            print(f"#   - {name} ({gene}): {evidence}{known}")

    print(f"panel: {panel_name}")
    print(f"reference: {_REF_CONTIG_NAMES[_REF_KEY]}")
    print("amplicons:")
    for name, gene, seq, strand, start, end, prov in resolved:
        print(f"  - name: \"{name}\"")
        print(f"    gene: {gene}")
        print(f"    primer_seq: {seq}")
        print(f"    strand: \"{strand}\"")
        print(f"    amplicon_start: {start}")
        print(f"    amplicon_end: {end}")
        print(f"    provenance: \"{prov}; flank={AMPLICON_FLANK}\"")

    if omitted:
        names = ", ".join(n for n, _, _ in omitted)
        print(f"omitted primers from panel '{panel_name}': {names}", file=sys.stderr)

if __name__ == "__main__":
    _args = sys.argv[1:]
    if "--ref" in _args:
        _i = _args.index("--ref")
        _REF_KEY = _args[_i + 1]
        _REF, _GTF = _REFS[_REF_KEY]   # reassign module globals before main() reads them
        del _args[_i:_i + 2]
    if not _args or _args[0] not in PANELS:
        sys.exit(f"usage: build_primer_reference.py [--ref nc007605|v01555] "
                 f"{{{'|'.join(sorted(PANELS))}}}")
    main(_args[0])
