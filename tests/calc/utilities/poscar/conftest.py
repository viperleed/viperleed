"""Test configuration for tests/calc/utilities/poscar.

Fixtures
--------
make_slab_from_positions
    Build a single-element slab from prescribed fractional coordinates.
poscar_stream
    Mimic users piping a POSCAR file to sys.stdin.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-03-20'
__license__ = 'GPLv3+'

import io

from pytest_cases import fixture

from viperleed.calc.files import poscar


@fixture
def make_slab_from_positions():
    """Return a factory for slabs with explicitly specified geometry."""

    def _make(
        element, positions, c_vector=(0, 0, 10), *,
        a_vector=(2, 0, 0), b_vector=(0, 2, 0)
    ):
        # Use the POSCAR reader so atom numbering and Cartesian origins
        # are initialized as they are for the command-line utilities.
        cell_lines = '\n'.join(
            ' '.join(map(str, vector))
            for vector in (a_vector, b_vector, c_vector)
            )
        coordinates = '\n'.join(' '.join(map(str, pos)) for pos in positions)
        contents = (
            'Manufactured slab\n'
            '1.0\n'
            f'{cell_lines}\n'
            f'{element}\n'
            f'{len(positions)}\n'
            'Direct\n'
            f'{coordinates}\n'
            )
        return poscar.read(io.StringIO(contents))

    return _make


@fixture
def poscar_stream(mocker, poscars_path):
    """Replace sys.stdin with a readable stream read from a POSCAR file."""
    def _patch(poscar_name):
        poscar_file = poscars_path/poscar_name
        return mocker.patch('sys.stdin', io.StringIO(poscar_file.read_text()))
    return _patch
