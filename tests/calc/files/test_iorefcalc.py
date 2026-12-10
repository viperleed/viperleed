"""Tests for module iorefcalc of viperleed.calc.files."""

__authors__ = ('Florian Kraushofer (@fkraushofer)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-09'
__license__ = 'GPLv3+'

import logging

import pytest

from viperleed.calc.files import iorefcalc


_HEADER = (
    'title\n'
    '   2\n'
    '   1 0.0 0.0 1\n'
    '   2 1.0 0.0 1\n'
    )
# Blocks in the format of superpos: energy, variation number / 10000
_VARIATIONS = (
    ' 50.00 0.0001 1.0 2.0\n'
    ' 50.00 0.0002 3.0 4.0\n'
    ' 51.00 0.0001 5.0 6.0\n'
    ' 51.00 0.0002 7.0 8.0\n'
    )
_N_VARIATIONS = 2


def test_read_fdout_variations():
    """Check the beams read for each variation, in order."""
    # TensErLEED may write termination messages among the data
    termination = '  1.  CORRECT TERMINATION\n'
    text = _HEADER + _VARIATIONS.replace(' 51.00 0.0001',
                                         termination + ' 51.00 0.0001')
    variations = iorefcalc.read_fdout_variations(text)
    assert len(variations) == _N_VARIATIONS
    intensities = [[beam.intens for beam in beams] for beams in variations]
    assert intensities == [
        [{50.0: 1.0, 51.0: 5.0}, {50.0: 2.0, 51.0: 6.0}],
        [{50.0: 3.0, 51.0: 7.0}, {50.0: 4.0, 51.0: 8.0}],
        ]
    assert [beam.hk for beam in variations[0]] == [(0, 0), (1, 0)]


def test_read_fdout_variations_no_warning(caplog):
    """Check that complete variations log nothing."""
    iorefcalc.read_fdout_variations(_HEADER + _VARIATIONS)
    assert not caplog.records


def test_read_fdout_variations_truncated(caplog):
    """Check one warning if a variation lacks the last energy."""
    truncated = _VARIATIONS.rsplit('\n', 2)[0] + '\n'
    variations = iorefcalc.read_fdout_variations(_HEADER + truncated)
    assert len(variations) == _N_VARIATIONS
    warnings = [r for r in caplog.records if r.levelno == logging.WARNING]
    assert len(warnings) == 1


@pytest.mark.parametrize('for_error', [False, True])
def test_read_fdout_matches_first_variation(for_error, tmp_path):
    """Check that readFdOut reads only the first variation."""
    fd_file = tmp_path / 'fd.out'
    fd_file.write_text(_HEADER + _VARIATIONS)
    beams, text = iorefcalc.readFdOut(str(fd_file),
                                      for_error=for_error,
                                      ampfile=None)
    assert text == _HEADER + _VARIATIONS
    first = iorefcalc.read_fdout_variations(text)[0]
    assert [beam.intens for beam in beams] == [beam.intens
                                               for beam in first]
