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

_EXPECTED_HK = [(1, 0), (0, 1), (0.5, 0.5)]
_COMMENTED = {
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


@parametrize('text', _COMMENTED.values(), ids=_COMMENTED)
def test_read_ivbeams_comments(text, tmp_path):
    """Check that comments in IVBEAMS are ignored."""
    ivbeams = tmp_path / 'IVBEAMS'
    ivbeams.write_text(text, encoding='utf-8')
    assert [b.hk for b in beams.readIVBEAMS(ivbeams)] == _EXPECTED_HK


_HEADERS = {
    'comment-only': ('! 1 0', False),
    'hash-comment': ('# 1 0', False),
    'data then comment': ('1 0 ! x', True),
    'data': ('1 0', True),
    'brackets': ('(1 | 0)', True),
    'text': ('h k', False),
    'single number': ('1', False),
    'empty': ('', False),
    }


@parametrize('header,warns', _HEADERS.values(), ids=_HEADERS)
def test_read_ivbeams_header_warning(header, warns, tmp_path, caplog):
    """Check that only a header that reads as data causes a warning."""
    ivbeams = tmp_path / 'IVBEAMS'
    ivbeams.write_text(f'{header}\n0 1\n', encoding='utf-8')
    with caplog.at_level(logging.WARNING):
        beams_read = beams.readIVBEAMS(ivbeams)
    assert [b.hk for b in beams_read] == [(0, 1)]
    assert ('may contain data' in caplog.text) is warns


_INVALID_BEAMS = {
    'text': 'x y',
    'zero denominator': '1/0 0',
    'two slashes': '1/2/3 0',
    }


@parametrize(beam=_INVALID_BEAMS.values(), ids=_INVALID_BEAMS)
def test_read_ivbeams_invalid_beam(beam, tmp_path, caplog):
    """Check that an invalid beam raises naming its physical line."""
    ivbeams = tmp_path / 'IVBEAMS'
    ivbeams.write_text(f'header\n\n! comment\n1 0\n\n# more\n{beam}\n',
                       encoding='utf-8')
    with pytest.raises(beams.IVBeamsError,
                       match='Invalid beam in IVBEAMS line 7'):
        beams.readIVBEAMS(ivbeams)
    assert 'IVBEAMS line 7' in caplog.text


def test_read_ivbeams_line_number_in_warning(tmp_path, caplog):
    """Check that the one-element warning names the physical line."""
    ivbeams = tmp_path / 'IVBEAMS'
    ivbeams.write_text('header\n\n! comment\n1 0\n\n# more\n1\n',
                       encoding='utf-8')
    with caplog.at_level(logging.WARNING):
        beams_read = beams.readIVBEAMS(ivbeams)
    assert [b.hk for b in beams_read] == [(1, 0)]
    assert 'Line 7' in caplog.text


def test_read_ivbeams_duplicates(tmp_path):
    """Check that a beam given more than once is read only once."""
    ivbeams = tmp_path / 'IVBEAMS'
    ivbeams.write_text('header\n1 0\n0 1\n1.0 0.0\n2/2 0\n',
                       encoding='utf-8')
    assert [b.hk for b in beams.readIVBEAMS(ivbeams)] == [(1, 0), (0, 1)]


def test_read_ivbeams_keeps_order(tmp_path):
    """Check that the beams are returned in the order of the file."""
    ivbeams = tmp_path / 'IVBEAMS'
    ivbeams.write_text('h\n1 1\n1 0\n', encoding='utf-8')
    assert [b.hk for b in beams.readIVBEAMS(ivbeams)] == [(1, 1), (1, 0)]
