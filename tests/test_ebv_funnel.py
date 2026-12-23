"""Where did a library's EBV reads die? A bare zero is unactionable.

Four libraries on the 2026-08-08 run all reported "0 EBV+ cells" and meant four
completely different things. The funnel is what separates them:

    library            EBVrd  nonEBER  validCB   mol  mol>=2  CELLS
    library 1          25871        0        0     0       0      0   <- EBER only
    library 2          50387    14915        0     0       0      0   <- unbarcoded
    library 3          27935     4654     4624     8       2      0   <- ambient
    library 4       37071552 36644831 27853203  7550    5170   >100   <- real

Library 1 has no EBV transcription at all, only the EBER amplicon. Library 2
has genuine EBV sequence that never came from a barcoded cell. Library 3 has
real molecules sitting in empty droplets. Only library 4 has infected cells. Reporting all four as "0" throws
that away.
"""

from __future__ import annotations

import pytest

from rebveal._ebv_funnel import FunnelStage, Funnel, diagnose


def _funnel(reads=1000, non_eber=900, valid_cb=800, molecules=100,
            mol_2plus=50, cells=10):
    return Funnel(reads=reads, non_eber=non_eber, valid_cb=valid_cb,
                  molecules=molecules, mol_2plus=mol_2plus, cells=cells)


class TestStageDiagnosis:
    def test_no_ebv_reads_at_all(self):
        assert diagnose(_funnel(0, 0, 0, 0, 0, 0)) is FunnelStage.NO_EBV_READS

    def test_collapse_at_non_eber_is_the_eber_amplicon(self):
        """Library 1: 25,871 reads, every one inside the EBER window."""
        f = _funnel(reads=25_871, non_eber=0, valid_cb=0,
                    molecules=0, mol_2plus=0, cells=0)
        assert diagnose(f) is FunnelStage.EBER_AMPLICON_ONLY

    def test_collapse_at_valid_cb_is_unbarcoded_material(self):
        """Library 2: 14,915 genuine non-EBER reads, none barcoded."""
        f = _funnel(reads=50_387, non_eber=14_915, valid_cb=0,
                    molecules=0, mol_2plus=0, cells=0)
        assert diagnose(f) is FunnelStage.UNBARCODED

    def test_collapse_at_read_support_is_shallow_sequencing(self):
        f = _funnel(reads=5_000, non_eber=4_000, valid_cb=3_000,
                    molecules=200, mol_2plus=0, cells=0)
        assert diagnose(f) is FunnelStage.SINGLETON_MOLECULES

    def test_collapse_at_the_cell_test_is_ambient(self):
        """Library 3: 2 molecules survive, both in empty droplets."""
        f = _funnel(reads=27_935, non_eber=4_654, valid_cb=4_624,
                    molecules=8, mol_2plus=2, cells=0)
        assert diagnose(f) is FunnelStage.AMBIENT_NOT_CELLS

    def test_survives_to_cells_is_real_infection(self):
        """Library 4: molecules survive into called cells."""
        f = _funnel(reads=37_071_552, non_eber=36_644_831, valid_cb=27_853_203,
                    molecules=7_550, mol_2plus=5_170, cells=120)
        assert diagnose(f) is FunnelStage.INFECTED_CELLS


class TestFourLibrariesAreDistinguishable:
    def test_the_four_zeros_get_four_different_diagnoses(self):
        """The whole point: 'zero' is not one result."""
        b3 = diagnose(_funnel(25_871, 0, 0, 0, 0, 0))
        n2 = diagnose(_funnel(50_387, 14_915, 0, 0, 0, 0))
        n3 = diagnose(_funnel(27_935, 4_654, 4_624, 8, 2, 0))
        big2 = diagnose(_funnel(37_071_552, 36_644_831, 27_853_203, 7_550, 5_170, 127))
        assert len({b3, n2, n3, big2}) == 4


class TestInvariants:
    def test_stages_must_be_monotonically_non_increasing(self):
        """Each stage is a subset of the previous. A rise means a counting bug."""
        with pytest.raises(ValueError, match="monoton"):
            Funnel(reads=100, non_eber=200, valid_cb=50,
                   molecules=10, mol_2plus=5, cells=1)

    def test_cells_cannot_exceed_surviving_molecules(self):
        with pytest.raises(ValueError):
            Funnel(reads=100, non_eber=90, valid_cb=80,
                   molecules=10, mol_2plus=2, cells=5)

    def test_negative_counts_rejected(self):
        with pytest.raises(ValueError):
            Funnel(reads=-1, non_eber=0, valid_cb=0,
                   molecules=0, mol_2plus=0, cells=0)


class TestReport:
    def test_report_names_the_losing_stage_and_the_numbers(self):
        f = _funnel(reads=50_387, non_eber=14_915, valid_cb=0,
                    molecules=0, mol_2plus=0, cells=0)
        r = f.report
        assert "50,387" in r and "14,915" in r
        assert "unbarcoded" in r.lower()

    def test_report_is_actionable_not_just_descriptive(self):
        """Each diagnosis carries what it MEANS, since that is the point."""
        f = _funnel(25_871, 0, 0, 0, 0, 0)
        assert "amplicon" in f.report.lower()


class TestInvariantsThatWereBroken:
    """Each of these accepted an impossible funnel before the W7 fix."""

    def test_molecules_without_barcoded_reads_is_impossible(self):
        """valid_cb==0 with molecules>0 cannot happen: a molecule needs a
        CB+UB. The old guard `if self.valid_cb and ...` exempted exactly this
        case and labelled it UNBARCODED ("not infected cells"), when in truth
        the counting is broken and the library's status is unknown."""
        with pytest.raises(ValueError, match="molecules"):
            Funnel(reads=50_387, non_eber=14_915, valid_cb=0,
                   molecules=8, mol_2plus=2, cells=0)

    def test_barcoded_reads_must_yield_at_least_one_molecule(self):
        """valid_cb>0 implies molecules>=1: barcoded reads collapse into at
        least one molecule. Accepting valid_cb=5/molecules=0 made the report
        print 'molecules exist but none has >=2-read support', which is false,
        into a results table."""
        with pytest.raises(ValueError, match="molecule"):
            Funnel(reads=100, non_eber=90, valid_cb=5,
                   molecules=0, mol_2plus=0, cells=0)

    def test_cells_may_exceed_mol_2plus_when_read_support_was_not_counted(self):
        """`_pickle_compat` discards read counts, so a caller run on that
        substrate calls cells over molecules never filtered at >=2 reads.
        Raising there turned the funnel silently null on a VALID library."""
        f = Funnel(reads=100, non_eber=90, valid_cb=80,
                   molecules=10, mol_2plus=0, cells=5,
                   read_support_counted=False)
        assert f.cells == 5

    def test_cells_exceeding_mol_2plus_still_rejected_when_support_WAS_counted(self):
        with pytest.raises(ValueError, match="cells"):
            Funnel(reads=100, non_eber=90, valid_cb=80,
                   molecules=10, mol_2plus=2, cells=5)
