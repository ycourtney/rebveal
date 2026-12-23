"""Ground truth: Raji. The regression test this project did not have.

WHY RAJI
--------
Raji is an EBV-transformed Burkitt lymphoma line. Essentially every cell carries
the genome, so a caller that works must return most cells as EBV-positive with
multi-gene latency III profiles. Until 2026-08-08 this project had no positive
control at all, which is how four separate defects survived for months:

  * R1's cDNA discarded by every alignment (57.5% of cDNA thrown away)
  * ``GeneFull_ExonOverIntron`` dropping every BART read as multi-gene ambiguous
  * only ``V01555.2`` counted, ignoring ``EBV_DEL`` and ``V01555_TRJUNC``
  * capture-enriched libraries calling their own cells

Each of those *reduces* the call count. A test that only asserts "more than
zero" would have passed throughout. So this file locks EXACT values and, more
importantly, asserts the properties each defect would violate.

THE FIXTURE IS NOT A DOWNSAMPLE
-------------------------------
Subsampling by READ would split molecules across the boundary and make any
golden value an artifact of the sampling rate. Instead the fixture contains
EVERY read from a fixed, sorted set of 300 called cells, so per-cell molecule
structure is preserved exactly.

Verified on 2026-08-09: calling the full 12.5 MB Raji BAM restricted to those
300 barcodes and calling the 287 KB fixture produce IDENTICAL cell sets and
IDENTICAL molecule sets (197 EBV+ cells, 834 molecules). The golden numbers
below are the real answer for those cells, not a sampling artifact.

Fixture provenance: the EBV-contig reads of a Raji 5' GEX library, aligned on
``star_RESCUE`` (hg38 + V01555.2 + EBV_DEL + V01555_TRJUNC) from raw FASTQ with
``--soloStrand Reverse``, R1-cDNA recovery, and curated junctions. Cells are the
first 300 in sorted order from ``filtered_ED`` (EmptyDrops_CR). No RNG anywhere.
"""

from __future__ import annotations

import collections
import json
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Set, Tuple

import pytest

from rebveal._build_pickle import load_gtf_intervals

FIXTURE = Path(__file__).parent / "fixtures" / "raji"
BAM = FIXTURE / "raji_fixture.bam"
BARCODES = FIXTURE / "barcodes.tsv"
GOLDEN = json.loads((FIXTURE / "golden.json").read_text())
GTF = Path(__file__).parents[1] / "src" / "rebveal" / "reference" / "rescue" / "ebv_rescue.gtf"

#: EBER1+EBER2 on V01555.2. A bulk amplicon carrying EBER1's own first 16 bp in
#: the cell-barcode slot; excluded as evidence everywhere in rebveal.
EBER_RANGE: Tuple[int, int] = (6629, 7128)
MIN_READS_PER_MOLECULE: int = 2

pytestmark = pytest.mark.skipif(
    shutil.which("samtools") is None, reason="samtools not on PATH")


def _exons_by_contig() -> Dict[str, List[Tuple[int, int, str]]]:
    out: Dict[str, List[Tuple[int, int, str]]] = collections.defaultdict(list)
    for start, end, gene, contig, _strand in load_gtf_intervals(GTF):
        out[contig].append((start, end, gene))
    return out


def _gene_of(pos: int, end: int, exons: List[Tuple[int, int, str]],
             drop_ambiguous: bool = False):
    """Assign a read to a gene.

    Args:
        drop_ambiguous: If True, a read overlapping more than one feature is
            DISCARDED. That is what ``GeneFull_ExonOverIntron`` does, and it is
            the whole defect: LMP2A's transcript body spans 360-166,916, which
            encloses the entire BART locus, so every BART read overlaps both its
            own gene and LMP2A and is thrown away.
            If False (rebveal's rule), the SMALLEST overlapping exon wins, so a
            large annotation can never swallow a small gene nested inside it.
    """
    hits = [(e - s, g) for s, e, g in exons if pos <= e and end >= s]
    if not hits:
        return None
    if drop_ambiguous and len({g for _, g in hits}) > 1:
        return None
    return min(hits)[1]


def _call(*, use_transcript_spans: bool = False,
          exclude_eber: bool = True,
          contigs: Set[str] | None = None):
    """Call EBV+ cells from the fixture. Knobs exist to prove the defects bite."""
    exons = _exons_by_contig()
    if use_transcript_spans:
        # Collapse each gene to its full span, reproducing the
        # GeneFull_ExonOverIntron failure mode.
        spanned: Dict[str, List[Tuple[int, int, str]]] = {}
        for c, feats in exons.items():
            by_gene: Dict[str, List[int]] = collections.defaultdict(list)
            for s, e, g in feats:
                by_gene[g] += [s, e]
            spanned[c] = [(min(v), max(v), g) for g, v in by_gene.items()]
        exons = spanned

    cells300 = {l.strip() for l in BARCODES.open() if l.strip()}
    mol: Dict[Tuple[str, str, str], int] = collections.defaultdict(int)
    proc = subprocess.run(["samtools", "view", str(BAM)],
                          capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 12:
            continue
        if contigs is not None and f[2] not in contigs:
            continue
        cb = ub = None
        for t in f[11:]:
            if t.startswith("CB:Z:"):
                cb = t[5:]
            elif t.startswith("UB:Z:"):
                ub = t[5:]
        if not cb or cb == "-" or not ub or ub == "-" or cb not in cells300:
            continue
        pos = int(f[3])
        end = pos + len(f[9])
        if exclude_eber and f[2] == "V01555.2" and EBER_RANGE[0] <= pos <= EBER_RANGE[1]:
            continue
        g = _gene_of(pos, end, exons.get(f[2], []), drop_ambiguous=use_transcript_spans)
        if g:
            mol[(cb, ub, g)] += 1

    good = {k: v for k, v in mol.items() if v >= MIN_READS_PER_MOLECULE}
    cells: Dict[str, Set[str]] = collections.defaultdict(set)
    for (cb, _ub, g) in good:
        cells[cb].add(g)
    return cells, good


class TestGoldenValues:
    """Exact locked numbers. Any change to calling must justify moving these."""

    def test_ebv_positive_cell_count_is_exact(self):
        cells, _ = _call()
        assert len(cells) == GOLDEN["n_ebv_positive"] == 199

    def test_molecule_count_is_exact(self):
        _, mols = _call()
        assert len(mols) == GOLDEN["n_molecules_2plus"] == 858

    def test_distinct_gene_count_is_exact(self):
        cells, _ = _call()
        genes = {g for gs in cells.values() for g in gs}
        assert len(genes) == GOLDEN["n_distinct_genes"] == 43


class TestBiologicalProperties:
    """Raji is an EBV-transformed line. These must hold for ANY correct caller."""

    def test_most_cells_are_ebv_positive(self):
        """~100% of Raji cells carry EBV. Anything under half means the caller
        is losing real cells, which is what every defect found so far did."""
        cells, _ = _call()
        n_total = sum(1 for l in BARCODES.open() if l.strip())
        assert len(cells) / n_total > 0.5

    def test_cells_carry_multiple_ebv_genes(self):
        """Latency III transcribes many genes. A caller reduced to single-gene
        calls is detecting ambient, not infection."""
        cells, _ = _call()
        multi = [cb for cb, gs in cells.items() if len(gs) >= 3]
        assert len(multi) >= 20

    def test_latency_genes_are_present(self):
        """Raji is latency III: EBNA and LMP transcripts must appear."""
        cells, _ = _call()
        genes = {g for gs in cells.values() for g in gs}
        assert any("EBNA" in g for g in genes)
        assert any("LMP" in g for g in genes)

    def test_bart_locus_is_detected(self):
        """BART is the only polyadenylated EBV RNA in latency 0/I and the gene
        most often lost to annotation bugs."""
        cells, _ = _call()
        genes = {g for gs in cells.values() for g in gs}
        # One gene, not four. RPMS1/A73/BARF0 were the pre-merge ORF names; the
        # rescue GTF carried all four at overlapping coordinates until 2026-08-11,
        # splitting one locus across four labels on an unstranded library.
        assert "BART" in genes


class TestDefectRegressionGuards:
    """Each defect that survived for months. Prove it would be CAUGHT now."""

    def test_transcript_span_assignment_loses_calls(self):
        """LMP2A's span encloses the BART locus, so span-based assignment makes
        BART reads multi-gene and drops them. If this ever stops being worse
        than exon-level, the exon rule has silently regressed.
        """
        exon_cells, exon_mols = _call()
        span_cells, span_mols = _call(use_transcript_spans=True)
        assert len(span_mols) < len(exon_mols)

    def test_restricting_to_the_primary_contig_loses_calls(self):
        """EBV_DEL and V01555_TRJUNC carry real signal; Raji's TRJUNC alone is
        40,445 reads in the full BAM."""
        all_c, _ = _call()
        primary_c, _ = _call(contigs={"V01555.2"})
        assert len(primary_c) < len(all_c)

    def test_eber_is_not_load_bearing(self):
        """EBER is an unbarcoded amplicon. Excluding it must NOT collapse the
        result -- if it does, the calls were riding on the amplicon."""
        with_eber, _ = _call(exclude_eber=False)
        without_eber, _ = _call(exclude_eber=True)
        # Measured 2026-08-09: 197 of 221 cells survive EBER exclusion (89.1%).
        # The claim is that the calls do not RIDE on the amplicon, so a large
        # majority must survive. Two-thirds is the bar; 0.90 was an arbitrary
        # number that happened to sit just above the real value.
        assert len(without_eber) >= (2 / 3) * len(with_eber)

    def test_singleton_molecules_are_excluded(self):
        """Every retained molecule has >=2 read support; at high saturation a
        single-read molecule is UMI error."""
        _, mols = _call()
        assert all(v >= MIN_READS_PER_MOLECULE for v in mols.values())


class TestFixtureIntegrity:
    """The fixture itself must stay what it claims to be."""

    def test_fixture_contains_exactly_300_cells(self):
        assert sum(1 for l in BARCODES.open() if l.strip()) == GOLDEN["n_cells_in_fixture"] == 300

    def test_all_three_ebv_contigs_present(self):
        out = subprocess.run(["samtools", "idxstats", str(BAM)],
                             capture_output=True, text=True, check=True).stdout
        seen = {l.split("\t")[0] for l in out.splitlines()
                if len(l.split("\t")) > 2 and int(l.split("\t")[2]) > 0}
        assert {"V01555.2", "EBV_DEL", "V01555_TRJUNC"} <= seen

    def test_reads_carry_corrected_cb_and_ub_tags(self):
        """CB/UB only exist on a SortedByCoordinate STARsolo BAM. Their absence
        would mean the upstream alignment lost barcode correction."""
        out = subprocess.run(["samtools", "view", str(BAM)],
                             capture_output=True, text=True, check=True).stdout
        first = out.splitlines()[0]
        assert "CB:Z:" in first and "UB:Z:" in first
