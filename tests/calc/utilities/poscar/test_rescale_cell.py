"""Tests for the viperleed poscar rescale_cell utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

import io

import numpy as np
from pytest_cases import parametrize

from viperleed.calc.files import poscar
from viperleed.utilities.poscar.rescale_cell import RescaleCellCLI

from .helpers import (
    assert_allclose,
    poscar_contents,
    with_bulk_properties,
)


class TestRescaleCellCLI:
    """Tests for the command-line interface of rescale_cell."""

    @parametrize(
        scaling=(
            (1.25,),
            (1.1, 0.9, 1.3),
            (-1, -1.5, 1),
            (1, 1, -1),
        ),
        ids=str,
    )
    @with_bulk_properties
    def test_existing_poscar(self, test_case, scaling, poscars_path, run_cli):
        """Scale unit-cell vectors, and keep fractional positions."""
        *_, info = test_case
        input_file = poscars_path / info.poscar.name
        original = poscar.read(input_file)
        scaled = poscar.read(
            run_cli(RescaleCellCLI, *scaling, '-i', input_file)
        )
        assert scaled.poscar_scaling == original.poscar_scaling
        assert scaled.n_per_elem == original.n_per_elem
        # The unit-cell vectors are columns
        assert_allclose(scaled.ucell, original.ucell * scaling)
        assert_allclose(
            [atom.pos for atom in scaled], [atom.pos for atom in original]
        )

    @parametrize(
        'scaling,message',
        (
            (('nan',), 'Must be nonzero and finite'),
            (('inf',), 'Must be nonzero and finite'),
            # Without '--', argparse takes -inf as an option
            (('--', '-inf'), 'Must be nonzero and finite'),
            (('0',), 'Must be nonzero and finite'),
            (('1', 'nan', '1'), 'Must be nonzero and finite'),
            (('1', '1', 'inf'), 'Must be nonzero and finite'),
            (('1', '0', '1'), 'Must be nonzero and finite'),
            (('invalid',), 'Must be a floating-point value'),
            (('1', '2'), 'requires 1 or 3 values'),
            (('1', '2', '3', '4'), 'requires 1 or 3 values'),
            (('-1',), 'must be positive'),
            (('1e-6',), 'zero length'),
        ),
    )
    def test_invalid_scaling(
        self, scaling, message, poscars_path, check_cli_error
    ):
        """Reject scaling factors that are malformed or not usable."""
        input_file = poscars_path / 'POSCAR_Ag(100)'
        check_cli_error(RescaleCellCLI, message, '-i', input_file, *scaling)

    @parametrize(
        'scaling,mode,position',
        (
            (2, 'Direct', (0.5, 0.5, 0.25)),
            (2.8837215, 'Direct', (0.5, 0.5, 0.25)),  # Over 6 decimals
            (1, 'Cartesian', (1, 1.5, 2.5)),
        ),
    )
    def test_poscar_formats(self, scaling, mode, position, mocker, capsys):
        """Read a scaling factor or Cartesian coordinates from stdin."""
        contents = poscar_contents(
            {'Ag': [position]}, b_vector=(0, 3, 0), scaling=scaling, mode=mode
        )
        mocker.patch('sys.stdin', io.StringIO(contents))
        assert RescaleCellCLI()(['1.5', '0.5', '2']) == 0
        scaled = poscar.read(io.StringIO(capsys.readouterr().out))
        assert scaled.n_per_elem == {'Ag': 1}
        assert_allclose(scaled.ucell, np.diag([3, 1.5, 20]) * scaling)
        assert_allclose([atom.pos for atom in scaled], [(0.5, 0.5, 0.25)])
