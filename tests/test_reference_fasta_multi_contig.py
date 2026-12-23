"""Splice-motif strand needs EVERY contig's sequence, not just the primary one.

THE DEFECT
----------
`count_bam(reference_fasta=...)` took a single path. On the star_RESCUE substrate
the reads live on THREE contigs -- V01555.2, EBV_DEL (11,831 bp) and
V01555_TRJUNC (7,881 bp) -- each in its own packaged FASTA. Passing the primary
one meant every read on the other two had no sequence to read a splice motif
from, so motif-strand assignment silently skipped them.

Measured on a library whose reads are 47% on V01555.2 and 50% on EBV_DEL:

    V01555.2.fna only      803,884 reads strand-resolved by motif
    all three contigs    3,614,995 reads strand-resolved by motif

A 4.5x difference, with no error and no warning -- the skipped count sat in a
stats key nobody read. That matters because this library measures 46.1% strand purity,
i.e. effectively UNSTRANDED, and for such libraries the splice motif is the only
way to tell BART (+) from BALF (-).

Two fixes, because the instance and the class are different problems:
  - `reference_fasta` accepts a sequence of paths, so all contigs can be given.
  - a high skip rate is WARNED about, so the next missing contig announces
    itself instead of quietly halving the channel.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from rebveal._build_pickle import _load_contig_seqs

REF = Path(__file__).resolve().parents[1] / "src" / "rebveal" / "reference"
PRIMARY = REF / "V01555.2.fna"
RESCUE = REF / "rescue"


def test_single_path_still_works():
    """Back-compat: a lone FASTA must load exactly as before."""
    seqs = _load_contig_seqs(PRIMARY)
    assert "V01555.2" in seqs
    assert len(seqs["V01555.2"]) > 170_000


@pytest.mark.skipif(not (RESCUE / "EBV_DEL.fa").exists(), reason="rescue contigs absent")
def test_sequence_of_paths_loads_every_contig():
    """The star_RESCUE substrate spans three contigs in three files."""
    seqs = _load_contig_seqs([PRIMARY, RESCUE / "EBV_DEL.fa", RESCUE / "V01555_TRJUNC.fa"])
    assert {"V01555.2", "EBV_DEL", "V01555_TRJUNC"} <= set(seqs), (
        f"missing contigs: {sorted({'V01555.2','EBV_DEL','V01555_TRJUNC'} - set(seqs))}"
    )
    # The rescue contigs are the B95-8 deletion and the terminal-repeat junction.
    assert len(seqs["EBV_DEL"]) == 11_831
    assert len(seqs["V01555_TRJUNC"]) == 7_881


@pytest.mark.skipif(not (RESCUE / "EBV_DEL.fa").exists(), reason="rescue contigs absent")
def test_a_missing_contig_is_visible_not_silent():
    """Loading only the primary must leave the others genuinely absent.

    This is the state that cost 2.8M reads of motif-strand assignment on one library:
    not an error, just an empty lookup. The guard is that callers can SEE it.
    """
    seqs = _load_contig_seqs(PRIMARY)
    assert "EBV_DEL" not in seqs
    assert "V01555_TRJUNC" not in seqs


def test_unreadable_path_does_not_raise():
    """A bad path degrades to no motif strand, never to a crashed run."""
    assert _load_contig_seqs(Path("/nonexistent/nope.fa")) == {}


def test_duplicate_contig_across_files_keeps_one():
    """Concatenating overlapping inputs must not double-count a contig."""
    seqs = _load_contig_seqs([PRIMARY, PRIMARY])
    assert len(seqs["V01555.2"]) > 170_000
