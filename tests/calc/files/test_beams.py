"""Tests for module viperleed.calc.files.beams."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-24'
__license__ = 'GPLv3+'

from copy import deepcopy

import pytest
from pytest_cases import fixture

from viperleed.calc.classes.beam import Beam
from viperleed.calc.files.beams import averageBeams

# Weighted (0.25, 0.75) average of the beams in fixture_beam_lists
_EXPECTED_AVERAGE = {(1, 0): {50.0: 2.5, 52.0: 3.5},
                     (0, 1): {50.0: 4.5, 52.0: 7.0},
                     (1, 1): {50.0: 6.5, 52.0: 3.0}}


def _make_beam(indices, intensities):
    """Return a Beam with given Miller indices and intensities."""
    beam = Beam(indices)
    beam.intens = dict(intensities)
    return beam


@fixture(name='beam_lists')
def fixture_beam_lists():
    """Return two lists of the same beams with different intensities."""
    energies = (50.0, 52.0)
    first = [_make_beam((1, 0), zip(energies, (1.0, 2.0))),
             _make_beam((0, 1), zip(energies, (3.0, 4.0))),
             _make_beam((1, 1), zip(energies, (5.0, 6.0)))]
    second = [_make_beam((1, 0), zip(energies, (3.0, 4.0))),
              _make_beam((0, 1), zip(energies, (5.0, 8.0))),
              _make_beam((1, 1), zip(energies, (7.0, 2.0)))]
    return first, second


class TestAverageBeams:
    """Tests for the averageBeams function."""

    weights = (0.25, 0.75)

    def _check_averaged(self, averaged):
        """Check that averaged beams have the expected intensities."""
        result = self._as_dict(averaged)
        assert result.keys() == _EXPECTED_AVERAGE.keys()
        for indices, intensities in _EXPECTED_AVERAGE.items():
            assert result[indices] == pytest.approx(intensities)

    @staticmethod
    def _as_dict(beams):
        """Return {hk: intensities} for a list of beams."""
        return {tuple(int(i) for i in beam.hkfrac): dict(beam.intens)
                for beam in beams}

    def test_same_order(self, beam_lists):
        """Check weighted averaging of beam lists in the same order."""
        averaged = averageBeams(beam_lists, weights=self.weights)
        self._check_averaged(averaged)

    def test_different_order(self, beam_lists):
        """Check that beams are matched by indices, not by position."""
        first, second = beam_lists
        averaged = averageBeams((first, second[::-1]), weights=self.weights)
        self._check_averaged(averaged)
        assert [b.hkfrac for b in averaged] == [b.hkfrac for b in first]

    def test_inputs_unchanged(self, beam_lists):
        """Check that averaging does not modify the input beams."""
        first, second = beam_lists
        before = [self._as_dict(first), self._as_dict(second)]
        averageBeams((first, second[::-1]), weights=self.weights)
        assert [self._as_dict(first), self._as_dict(second)] == before

    def test_mismatched_beams_raises(self, beam_lists):
        """Check complaints for beam lists with different beams."""
        first, second = beam_lists
        second[-1] = _make_beam((2, 0), second[-1].intens)
        with pytest.raises(ValueError, match='mismatched'):
            averageBeams((first, second))

    def test_mismatch_in_last_of_three_raises(self, beam_lists):
        """Check complaints for a mismatch in the third list."""
        first, second = beam_lists
        third = deepcopy(second)
        third[-1] = _make_beam((2, 0), third[-1].intens)
        with pytest.raises(ValueError, match='mismatched'):
            averageBeams((first, second, third))

    def test_extra_beams_in_later_list_raises(self, beam_lists):
        """Check complaints when a later list holds extra beams."""
        first, second = beam_lists
        second.append(_make_beam((2, 0), second[-1].intens))
        with pytest.raises(ValueError, match='mismatched'):
            averageBeams((first, second))

    def test_different_energies_raises(self, beam_lists):
        """Check complaints for beams with different energy ranges."""
        first, second = beam_lists
        second[0].intens[54.0] = 1.0
        with pytest.raises(ValueError, match='energy ranges'):
            averageBeams((first, second))
