"""Tests for the viperleed poscar get_bulk_repeat utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

from collections import Counter

import numpy as np
from numpy.testing import assert_allclose
import pytest
from pytest_cases import parametrize, parametrize_with_cases

from tests.calc.poscar_slabs import CasePOSCARSlabs
from tests.calc.tags import CaseTag as Tag
from tests.helpers import POSCAR_PATH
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


def _assert_equivalent_repeat(repeat, expected, ab_cell, atol):
    """Check that repeat equals expected up to a 2D lattice vector.

    Repeat vectors that differ by a vector of the bulk in-plane
    lattice (the columns of ab_cell) describe the same bulk, so the
    utility may report any of them.
    """
    difference = np.asarray(repeat) - np.asarray(expected)
    lattice_vector = ab_cell @ np.round(
        np.linalg.solve(ab_cell, difference[:2])
    )
    assert_allclose(difference[:2], lattice_vector, atol=atol, rtol=0)
    assert_allclose(difference[2], 0, atol=atol, rtol=0)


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
    write_poscar_min(slab, rpars, cut=0.45)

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

    @parametrize_with_cases(
        'test_case', cases=CasePOSCARSlabs, has_tag=Tag.BULK_PROPERTIES
    )
    def test_existing_poscar(
        self, test_case, tmp_path, monkeypatch, mocker, capsys
    ):
        """Check the reference bulk properties of repository POSCARs."""
        _, rpars, info = test_case
        bulk_info = info.bulk_properties
        input_file = POSCAR_PATH / info.poscar.name
        original = poscar.read(input_file)
        monkeypatch.chdir(tmp_path)
        # Decline an extra layer cut for narrow gaps, consistently with
        # the reference cases' default 1.2 A cutoff.
        mocker.patch(
            'builtins.input',
            side_effect=[
                str(input_file),
                str(bulk_info.bulk_like_below),
                str(float(rpars.SYMMETRY_EPS)),
                'n',
                '',
            ],
        )

        assert DetectBulkCLI()([]) == 0

        bulk = poscar.read(tmp_path / 'POSCAR_bulk')
        minimal = poscar.read(tmp_path / 'POSCAR_min')
        parameters = _reported_parameters(capsys.readouterr().out)
        repeat = read_vector(parameters['BULK_REPEAT'])
        cuts = LayerCuts.from_string(parameters['LAYER_CUTS'])
        n_bulk_layers = int(parameters['N_BULK_LAYERS'])

        # Use the same tolerance as the slab bulk-repeat tests for
        # comparison with the known repeat of each real structure.
        _assert_equivalent_repeat(
            bulk.c_vector,
            bulk_info.bulk_repeat,
            bulk.ab_cell,
            atol=float(0.2 * rpars.SYMMETRY_EPS),
        )
        assert bulk.n_atoms == bulk_info.n_bulk_atoms
        # PARAMETERS writes repeat-vector components to five decimals.
        assert_allclose(
            repeat, bulk.c_vector, atol=5e-6 + GEOMETRY_ATOL, rtol=0
        )

        assert n_bulk_layers == len(cuts) == len(bulk_info.bulk_cuts)
        cropped_rpars = Rparams()
        cropped_rpars.LAYER_CUTS = cuts
        cropped_rpars.N_BULK_LAYERS = n_bulk_layers
        minimal.create_layers(cropped_rpars)
        assert len(minimal.bulk_layers) == n_bulk_layers
        assert minimal.n_layers == n_bulk_layers + 1

        # The surface POSCAR may contain several primitive bulk cells
        # in-plane, e.g. two cells in the magnetite case.
        expected_bulk = {
            el: count * info.poscar.n_cells
            for el, count in bulk.n_per_elem.items()
        }
        expected_surface = Counter(
            atom.el
            for atom in original
            if atom.pos[2] > bulk_info.bulk_like_below
        )
        assert dict(Counter(atom.el for atom in minimal.bulk_atoms)) == (
            expected_bulk
        )
        assert minimal.n_per_elem == Counter(expected_bulk) + expected_surface

        # Cropping must preserve the in-plane lattice and translate all
        # retained atoms rigidly in Cartesian space.
        assert_allclose(
            minimal.ab_cell, original.ab_cell, atol=GEOMETRY_ATOL, rtol=0
        )
        origin = 1 - minimal.c_vector[2] / original.c_vector[2]
        retained = [atom for atom in original if atom.pos[2] > origin]
        assert [atom.el for atom in minimal] == [atom.el for atom in retained]
        assert_allclose(
            [minimal.ucell @ atom.pos for atom in minimal],
            [
                original.ucell @ atom.pos - origin * original.c_vector
                for atom in retained
            ],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )
        top_cut = max(token.value for token in cuts)
        assert_allclose(
            top_cut * minimal.c_vector[2],
            bulk.c_vector[2],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )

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

    def test_keep_two_bulk_layers_with_large_surface_gap(
        self, make_simple_slab, tmp_path, monkeypatch, mocker, capsys
    ):
        """Retain a complete repeat when the surface gap is wide."""
        # A 3 A repeat containing two bulk layers, at z=2, 3, 5, 6,
        # 8, 9 A. The surface atoms at 13 and 15 A leave a 4 A gap.
        slab = make_simple_slab(
            'Ag',
            [
                (0.2, 0.3, z)
                for z in (0.1, 0.15, 0.25, 0.3, 0.4, 0.45, 0.65, 0.75)
            ],
            (0, 0, 20),
        )
        monkeypatch.chdir(tmp_path)
        poscar.write(slab, filename='POSCAR')
        mocker.patch(
            'builtins.input', side_effect=['', '0.5', '0.01', 'y', '']
        )

        exit_code = DetectBulkCLI()([])

        assert exit_code == 0
        bulk = poscar.read(tmp_path / 'POSCAR_bulk')
        assert bulk.n_per_elem == {'Ag': 2}
        assert_allclose(
            bulk.ucell, np.diag([2, 2, 3]), atol=GEOMETRY_ATOL, rtol=0
        )
        minimal = poscar.read(tmp_path / 'POSCAR_min')
        assert minimal.n_per_elem == {'Ag': 4}
        # In the retained repeat the interior cut separates the two
        # bulk layers halfway between their original z=8 and 9 A.
        coordinates = sorted(
            (minimal.ucell @ atom.pos for atom in minimal),
            key=lambda pos: pos[2],
        )
        assert_allclose(
            np.diff(np.asarray(coordinates), axis=0),
            [(0, 0, 1), (0, 0, 4), (0, 0, 2)],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )
        parameters = _reported_parameters(capsys.readouterr().out)
        assert int(parameters['N_BULK_LAYERS']) == 2
        cuts = LayerCuts.from_string(parameters['LAYER_CUTS'])
        cut_heights = sorted(
            token.value * minimal.c_vector[2] for token in cuts
        )
        assert_allclose(
            cut_heights[0],
            (coordinates[0][2] + coordinates[1][2]) / 2,
            atol=GEOMETRY_ATOL,
            rtol=0,
        )
        assert_allclose(cut_heights[1], 3, atol=GEOMETRY_ATOL, rtol=0)
        assert coordinates[1][2] < cut_heights[1] < coordinates[2][2]

    @parametrize(
        'poscar_name,cut,n_bulk',
        (
            # 2 atoms per primitive bulk cell; 8 cells in plane. Do not
            # compare with POSCAR_bulk: detect_bulk gives 3 atoms at 0.2
            ('POSCAR_diamond', 0.2, 16),
            ('POSCAR_diamond', 0.25, 16),
            ('POSCAR_diamond', 0.5, 16),
            ('POSCAR_Cu2O_111', 0.19, 6),
            ('POSCAR_Cu2O_111', 0.21, 6),
            ('POSCAR_Cu2O_111', 0.25, 6),
        ),
    )
    def test_cut_in_any_gap(
        self, poscar_name, cut, n_bulk, tmp_path, monkeypatch, mocker, capsys
    ):  # pylint: disable=too-many-arguments
        """Keep one full repeat wherever the user cuts the bulk."""
        original = poscar.read(POSCAR_PATH / poscar_name)
        monkeypatch.chdir(tmp_path)
        mocker.patch(
            'builtins.input',
            side_effect=[str(POSCAR_PATH / poscar_name), str(cut), '', '', ''],
        )

        assert DetectBulkCLI()([]) == 0

        parameters = _reported_parameters(capsys.readouterr().out)
        minimal = poscar.read(tmp_path / 'POSCAR_min')
        n_surface = sum(atom.pos[2] > cut for atom in original)
        rpars = Rparams()
        rpars.LAYER_CUTS = LayerCuts.from_string(parameters['LAYER_CUTS'])
        rpars.N_BULK_LAYERS = int(parameters['N_BULK_LAYERS'])
        minimal.create_layers(rpars)
        assert minimal.n_layers == len(rpars.LAYER_CUTS) + 1  # None empty
        assert len(minimal.bulk_layers) == rpars.N_BULK_LAYERS
        assert len(minimal.bulk_atoms) == n_bulk
        assert minimal.n_atoms == n_bulk + n_surface

    @parametrize(
        'heights,cut,reply,expected',
        (
            # Repeat of 5 A, with gaps of 1.5, 1.5, and 2 A. Cut in the
            # widest gap available. Two gaps of 1.5 A: use either one
            ((1, 2.5, 4, 6, 7.5, 9, 11, 12.5, 14), 10, '', ([1, 2], [2, 1])),
            # The user cuts at 1.5 A: use the gap of 2 A
            ((1, 2.5, 4, 6, 7.5, 9, 11, 12.5, 14, 16), 13.25, '', ([2, 1],)),
            # Repeat of 3.5 A, with gaps of 1.5, 0.9, and 1.1 A. The
            # utility asks whether to cut at 1.1 A
            ((1, 2.5, 3.4, 4.5, 6, 6.9, 8, 9.5, 10.4), 8.75, 'y', ([1, 2],)),
            ((1, 2.5, 3.4, 4.5, 6, 6.9, 8, 9.5, 10.4), 8.75, 'n', ([3],)),
        ),
        ids=('widest', 'same-as-inner', 'accept', 'decline'),
    )
    def test_inner_cut(
        self, heights, cut, reply, expected, make_simple_slab, tmp_path,
        monkeypatch, mocker, capsys
    ):  # pylint: disable=too-many-arguments
        """Top and inner cuts are in different gaps of the repeat."""
        slab = make_simple_slab(
            'Ag', [(0.2, 0.3, z / 20) for z in heights], (0, 0, 20)
        )
        monkeypatch.chdir(tmp_path)
        poscar.write(slab, filename='POSCAR')
        replies = ['', str(cut / 20), '0.01', *reply, '']
        mocker.patch('builtins.input', side_effect=replies)

        assert DetectBulkCLI()([]) == 0

        parameters = _reported_parameters(capsys.readouterr().out)
        rpars = Rparams()
        rpars.LAYER_CUTS = LayerCuts.from_string(parameters['LAYER_CUTS'])
        rpars.N_BULK_LAYERS = int(parameters['N_BULK_LAYERS'])
        minimal = poscar.read(tmp_path / 'POSCAR_min')
        minimal.create_layers(rpars)
        # Layers are sorted from top to bottom
        n_atoms = [layer.n_atoms for layer in minimal.bulk_layers]
        assert n_atoms in expected
        assert minimal.n_layers == len(n_atoms) + 1
        assert minimal.n_atoms == sum(n_atoms) + sum(z > cut for z in heights)
