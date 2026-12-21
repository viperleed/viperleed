"""Tests for module viperleed.calc.files.beams."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-24'
__license__ = 'GPLv3+'

from copy import deepcopy
import logging

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.beam import Beam
from viperleed.calc.files import beams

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
    def _as_dict(beam_list):
        """Return {hk: intensities} for a list of beams."""
        return {tuple(int(i) for i in beam.hkfrac): dict(beam.intens)
                for beam in beam_list}

    def test_same_order(self, beam_lists):
        """Check weighted averaging of beam lists in the same order."""
        averaged = beams.averageBeams(beam_lists, weights=self.weights)
        self._check_averaged(averaged)

    def test_different_order(self, beam_lists):
        """Check that beams are matched by indices, not by position."""
        first, second = beam_lists
        averaged = beams.averageBeams((first, second[::-1]),
                                      weights=self.weights)
        self._check_averaged(averaged)
        assert [b.hkfrac for b in averaged] == [b.hkfrac for b in first]

    def test_inputs_unchanged(self, beam_lists):
        """Check that averaging does not modify the input beams."""
        first, second = beam_lists
        before = [self._as_dict(first), self._as_dict(second)]
        beams.averageBeams((first, second[::-1]), weights=self.weights)
        assert [self._as_dict(first), self._as_dict(second)] == before

    def test_mismatched_beams_raises(self, beam_lists):
        """Check complaints for beam lists with different beams."""
        first, second = beam_lists
        second[-1] = _make_beam((2, 0), second[-1].intens)
        with pytest.raises(ValueError, match='mismatched'):
            beams.averageBeams((first, second))

    def test_mismatch_in_last_of_three_raises(self, beam_lists):
        """Check complaints for a mismatch in the third list."""
        first, second = beam_lists
        third = deepcopy(second)
        third[-1] = _make_beam((2, 0), third[-1].intens)
        with pytest.raises(ValueError, match='mismatched'):
            beams.averageBeams((first, second, third))

    def test_extra_beams_in_later_list_raises(self, beam_lists):
        """Check complaints when a later list holds extra beams."""
        first, second = beam_lists
        second.append(_make_beam((2, 0), second[-1].intens))
        with pytest.raises(ValueError, match='mismatched'):
            beams.averageBeams((first, second))

    def test_different_energies_raises(self, beam_lists):
        """Check complaints for beams with different energy ranges."""
        first, second = beam_lists
        second[0].intens[54.0] = 1.0
        with pytest.raises(ValueError, match='energy ranges'):
            beams.averageBeams((first, second))


class TestReadIVBEAMS:
    """Tests for the readIVBEAMS function."""

    expected_hk = [(1, 0), (0, 1), (0.5, 0.5)]
    commented = {
        'bang': """\
h k   ! header
1 0   # trailing hash
# 0 2
0 1 % trailing percent

% 2 0
1/2 1/2!no space
""",
        'blank-header': """\

1 0
#1 1

0 1
1/2 1/2
""",
        'hash-header': """\
# h k
1 0
! 1 1
0 1
1/2 1/2
""",
        'whitespace-header': """\
\t
1 0
0 1  ! comment
1/2 1/2
""",
        }
    headers = {
        'comment-only': ('! 1 0', False),
        'hash-comment': ('# 1 0', False),
        'data then comment': ('1 0 ! x', True),
        'data': ('1 0', True),
        'brackets': ('(1 | 0)', True),
        'text': ('h k', False),
        'single number': ('1', False),
        'empty': ('', False),
        }
    invalid_beams = {
        'text': 'x y',
        'zero denominator': '1/0 0',
        'two slashes': '1/2/3 0',
        }

    @staticmethod
    def read_hk(tmp_path, text):
        """Return the beams read from an IVBEAMS file with `text`."""
        ivbeams = tmp_path / 'IVBEAMS'
        ivbeams.write_text(text, encoding='utf-8')
        return [b.hk for b in beams.readIVBEAMS(ivbeams)]

    @parametrize('text', commented.values(), ids=commented)
    def test_comments(self, text, tmp_path):
        """Check that comments in IVBEAMS are ignored."""
        assert self.read_hk(tmp_path, text) == self.expected_hk

    def test_duplicates(self, tmp_path):
        """Check that a beam given more than once is read only once."""
        text = 'header\n1 0\n0 1\n1.0 0.0\n2/2 0\n'
        assert self.read_hk(tmp_path, text) == [(1, 0), (0, 1)]

    def test_keeps_order(self, tmp_path):
        """Check that the beams keep the order of the file."""
        assert self.read_hk(tmp_path, 'h\n1 1\n1 0\n') == [(1, 1), (1, 0)]

    @parametrize('header,warns', headers.values(), ids=headers)
    def test_header_warning(self, header, warns, tmp_path, caplog):
        """Check that only a header that reads as data warns."""
        with caplog.at_level(logging.WARNING):
            beams_read = self.read_hk(tmp_path, f'{header}\n0 1\n')
        assert beams_read == [(0, 1)]
        assert ('may contain data' in caplog.text) is warns

    @parametrize(beam=invalid_beams.values(), ids=invalid_beams)
    def test_invalid_beam(self, beam, tmp_path, caplog):
        """Check that an invalid beam raises with its line number."""
        text = f'header\n\n! comment\n1 0\n\n# more\n{beam}\n'
        with pytest.raises(beams.IVBeamsError,
                           match='Invalid beam in IVBEAMS line 7'):
            self.read_hk(tmp_path, text)
        assert 'IVBEAMS line 7' in caplog.text

    def test_line_number_in_warning(self, tmp_path, caplog):
        """Check that the one-element warning names its line."""
        text = 'header\n\n! comment\n1 0\n\n# more\n1\n'
        with caplog.at_level(logging.WARNING):
            beams_read = self.read_hk(tmp_path, text)
        assert beams_read == [(1, 0)]
        assert 'Line 7' in caplog.text
