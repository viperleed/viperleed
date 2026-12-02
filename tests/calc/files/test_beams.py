"""Tests for module viperleed.calc.files.beams."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-24'
__license__ = 'GPLv3+'

import logging

import pytest
from pytest_cases import parametrize

from viperleed.calc.files import beams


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
