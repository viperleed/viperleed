"""Tests for the viperleed poscar get_bulk_repeat utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

import numpy as np
from numpy.testing import assert_allclose
import pytest
from pytest_cases import parametrize

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.layer_cuts import LayerCuts
from viperleed.calc.files import poscar
from viperleed.calc.lib.string_utils import read_vector
from viperleed.utilities.poscar.get_bulk_repeat import (
    DetectBulkCLI,
    ask_user_bulk_cut,
    ask_user_symmetry_eps,
    write_poscar_min,
)

from . import GEOMETRY_ATOL


def _reported_parameters(output):
    """Extract the three parameter assignments from the CLI output."""
    parameters = {}
    for line in output.splitlines():
        name, _, value = line.partition('=')
        if name.strip() in ('BULK_REPEAT', 'N_BULK_LAYERS', 'LAYER_CUTS'):
            parameters[name.strip()] = value.partition('!')[0].strip()
    return parameters


class TestBulkRepeatInput:
    """Check input accepted by the interactive bulk-repeat utility."""

    @parametrize(invalid_cut=('0', '-0.1', '1', 'nan', 'inf'))
    def test_bulk_cut_reprompts(self, invalid_cut, mocker):
        """The cut must be finite and strictly between zero and one."""
        mock_input = mocker.patch(
            'builtins.input', side_effect=[invalid_cut, '0.45']
        )

        assert ask_user_bulk_cut() == pytest.approx(0.45)
        assert mock_input.call_count == 2

    @parametrize(invalid_eps=('0', '-0.1', 'nan', 'inf', '-inf'))
    def test_symmetry_tolerance_reprompts(self, invalid_eps, mocker):
        """A symmetry tolerance must be positive and finite."""
        mock_input = mocker.patch(
            'builtins.input', side_effect=[invalid_eps, '0.01']
        )

        assert ask_user_symmetry_eps() == pytest.approx(0.01)
        assert mock_input.call_count == 2

    def test_default_symmetry_tolerance(self, mocker):
        """An empty response selects the documented default of 0.1 A."""
        mocker.patch('builtins.input', return_value='')
        assert ask_user_symmetry_eps() == pytest.approx(0.1)


def test_write_poscar_min_transforms_layer_cuts(
    make_simple_slab, tmp_path, monkeypatch, mocker, capsys
):
    """Express a layer cut in the cropped and rescaled unit cell."""
    slab = make_simple_slab('Ag', [(0.2, 0.3, z) for z in (0.3, 0.5, 0.7)])
    rpars = Rparams()
    rpars.BULK_REPEAT = np.array([0.0, 0.0, 2.0])
    original_positions = [atom.pos.copy() for atom in slab]
    original_ucell = slab.ucell.copy()
    monkeypatch.chdir(tmp_path)
    mocker.patch('builtins.input', return_value='')

    # One 2 A bulk repeat below the cut at z=4 A sets the new origin
    # to z=2 A. The 8 A high cell therefore needs a cut at c=0.25.
    write_poscar_min(slab, rpars, cut=0.45, bulk_cuts=[0.4])

    minimal = poscar.read(tmp_path / 'POSCAR_min')
    assert minimal.n_per_elem == {'Ag': 3}
    assert_allclose(
        minimal.ucell, np.diag([2, 2, 8]), atol=GEOMETRY_ATOL, rtol=0
    )
    coordinates = [minimal.ucell @ atom.pos for atom in minimal]
    assert_allclose(
        sorted(coordinates, key=lambda pos: pos[2]),
        [(0.4, 0.6, 1), (0.4, 0.6, 3), (0.4, 0.6, 5)],
        atol=GEOMETRY_ATOL,
        rtol=0,
    )
    parameters = _reported_parameters(capsys.readouterr().out)
    cuts = LayerCuts.from_string(parameters['LAYER_CUTS'])
    assert int(parameters['N_BULK_LAYERS']) == 1
    assert_allclose(
        [token.value for token in cuts], [0.25], atol=GEOMETRY_ATOL, rtol=0
    )
    assert_allclose(slab.ucell, original_ucell, atol=GEOMETRY_ATOL, rtol=0)
    assert_allclose(
        [atom.pos for atom in slab],
        original_positions,
        atol=GEOMETRY_ATOL,
        rtol=0,
    )


class TestDetectBulkCLI:
    """Exercise bulk detection, cropping, and reported parameters."""

    def test_minimal_bulk_repeat(
        self, make_simple_slab, tmp_path, monkeypatch, mocker, capsys
    ):
        """Retain one repeated bulk layer and both surface layers."""
        # A 20 A cell with four bulk layers at z=2, 4, 6, 8 A, and
        # two surface layers at z=11 and 13 A. The bulk repeat is 2 A.
        slab = make_simple_slab(
            'Ag',
            [(0.2, 0.3, z) for z in (0.1, 0.2, 0.3, 0.4, 0.55, 0.65)],
            (0, 0, 20),
        )
        monkeypatch.chdir(tmp_path)
        poscar.write(slab, filename='POSCAR')
        mocker.patch('builtins.input', side_effect=['', '0.45', '0.01', ''])

        exit_code = DetectBulkCLI()([])

        assert exit_code == 0
        bulk = poscar.read(tmp_path / 'POSCAR_bulk')
        assert bulk.n_per_elem == {'Ag': 1}
        assert_allclose(
            bulk.ucell, np.diag([2, 2, 2]), atol=GEOMETRY_ATOL, rtol=0
        )
        minimal = poscar.read(tmp_path / 'POSCAR_min')
        assert minimal.n_per_elem == {'Ag': 3}
        # Cut halfway between the topmost bulk and bottommost surface
        # atom, at 9.5 A. The new origin is one repeat lower, at 7.5 A.
        assert_allclose(
            minimal.ucell, np.diag([2, 2, 12.5]), atol=GEOMETRY_ATOL, rtol=0
        )
        coordinates = [minimal.ucell @ atom.pos for atom in minimal]
        assert_allclose(
            sorted(coordinates, key=lambda pos: pos[2]),
            [(0.4, 0.6, 0.5), (0.4, 0.6, 3.5), (0.4, 0.6, 5.5)],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )
        parameters = _reported_parameters(capsys.readouterr().out)
        assert_allclose(
            read_vector(parameters['BULK_REPEAT']),
            [0, 0, 2],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )
        assert int(parameters['N_BULK_LAYERS']) == 1
        cuts = LayerCuts.from_string(parameters['LAYER_CUTS'])
        # In the new cell the boundary is at z=2 A, hence c=2/12.5.
        assert_allclose(
            [token.value for token in cuts], [0.16], atol=GEOMETRY_ATOL, rtol=0
        )

    def test_no_bulk_repeat(
        self, make_simple_slab, tmp_path, monkeypatch, mocker, capsys
    ):
        """One bulk layer is insufficient for detecting a repeat."""
        slab = make_simple_slab(
            'Ag', [(0.2, 0.3, z) for z in (0.2, 0.6, 0.7)], (0, 0, 20)
        )
        monkeypatch.chdir(tmp_path)
        poscar.write(slab, filename='POSCAR')
        mocker.patch('builtins.input', side_effect=['', '0.4', '0.01'])

        exit_code = DetectBulkCLI()([])

        assert exit_code == 0
        assert 'No repeat vector was found' in capsys.readouterr().out
        assert not (tmp_path / 'POSCAR_bulk').exists()
        assert not (tmp_path / 'POSCAR_min').exists()
