"""Tests for the viperleed poscar enforce_symmetry utility.

These tests check the command-line utility: how it reads its input,
passes tolerances and the requested plane group to the symmetry
machinery of viperleed.calc, and writes its output or reports errors.
The symmetry detection and symmetrization themselves are the job of
viperleed.calc.symmetry, and are tested there. The expected output is
therefore the result of calling that machinery directly, as calc does
for the SYMMETRY_EPS and SYMMETRY_FIX parameters.
"""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-22'
__license__ = 'GPLv3+'

import numpy as np
from pytest_cases import fixture, parametrize

from viperleed.calc import symmetry
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.symmetry_eps import SymmetryEps
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.base import EPS_DEFAULT
from viperleed.utilities.poscar.enforce_symmetry import SymmetrizeSlabCLI

from .helpers import assert_allclose

# Largest random in-plane displacement per Cartesian component (A).
# Rattling makes symmetrization move atoms, so that the comparison
# with the reference is not trivially satisfied by an unchanged slab.
_RATTLE_XY = 0.02


def _rattle(input_file, output_file, rng):
    """Write a copy of `input_file` with atoms shifted in plane."""
    slab = poscar.read(input_file)
    for atom in slab:
        shift = np.zeros(3)
        shift[:2] = rng.uniform(-_RATTLE_XY, _RATTLE_XY, 2)
        atom.cartpos = atom.cartpos + shift
    slab.update_fractional_from_cartesian()
    poscar.write(slab, output_file, comments='none')
    return output_file


def _read(path):
    """Return the lines of a POSCAR after the free-text first line."""
    return path.read_text(encoding='utf-8').splitlines()[1:]


def _write_reference(input_file, output_file, plane_group):
    """Symmetrize `input_file` as calc does for SYMMETRY_FIX."""
    slab = poscar.read(input_file)
    rpars = Rparams()
    rpars.SYMMETRY_EPS = SymmetryEps(EPS_DEFAULT)
    rpars.SYMMETRY_FIX = plane_group
    slab.full_update(rpars)
    symmetry.findSymmetry(slab, rpars)
    symmetry.enforceSymmetry(slab, rpars)
    poscar.write(slab, output_file, comments='none')


class TestAcuteCell:
    """Tests for a cell that findSymmetry changes to an obtuse one.

    The new unit vectors are a' = -b and b' = a. Thus the direction
    [1 1] becomes [-1 1], and [1 -1] becomes [1 1].
    """

    @fixture(name='write_acute')
    def fixture_write_acute(self, write_poscar):
        """Return a function that writes a slab of Ag at (0, 0) and O."""

        def _write(oxygen_xy):
            angle = np.radians(70)
            return write_poscar(
                {'Ag': [(0, 0, 0.5)], 'O': [(*oxygen_xy, 0.6)]},
                (0, 0, 20),
                a_vector=(3, 0, 0),
                b_vector=(3 * np.cos(angle), 3 * np.sin(angle), 0),
            )

        return _write

    def test_mirror_along_direction(self, write_acute, run_cli):
        """The mirror that is kept is the one along the direction."""
        # O is 0.05 A away from the centre of the cell, along [1 1].
        # This is within the default tolerance, so the group is cmm.
        # Only a mirror along [1 1] allows this displacement.
        oxygen_xy = (0.51, 0.51)
        input_file = write_acute(oxygen_xy)
        output_file = run_cli(
            SymmetrizeSlabCLI, '-g', 'cm[1 1]', '-i', input_file
        )

        slab = poscar.read(output_file)
        silver, oxygen = (slab.ab_cell @ atom.pos[:2] for atom in slab)
        # The output has another cell, but the same Cartesian frame
        ab_cell = poscar.read(input_file).ab_cell
        distance = np.linalg.solve(ab_cell, oxygen - silver) % 1
        assert_allclose(distance, oxygen_xy, atol=1e-10)

    def test_parameters_file_not_written(
        self, write_acute, run_cli, tmp_path, monkeypatch
    ):
        """The utility does not write to the current directory."""
        monkeypatch.chdir(tmp_path)
        input_file = write_acute((0.3, 0.3))
        run_cli(SymmetrizeSlabCLI, '-g', 'cm[1 1]', '-i', input_file)
        assert not (tmp_path / 'PARAMETERS').exists()

    def test_wrong_direction(self, write_acute, check_cli_error):
        """Reject the detected group with the other direction."""
        input_file = write_acute((0.3, 0.3))  # Only mirror: [1 1]
        message = 'detected for the slab, cm[1 1].'
        args = ('-g', 'cm[1 -1]', '-i', input_file)
        check_cli_error(SymmetrizeSlabCLI, message, *args)


class TestEnforceSymmetryCLI:
    """Tests for the command-line arguments and the output."""

    @parametrize(
        'args,message',
        (
            (['-g', 'pm'], 'Invalid planegroup'),  # Without direction
            (['-e', '0'], 'Must be positive'),
            (['--symmetry-eps-z', '0'], 'Must be positive'),
        ),
    )
    def test_invalid_arguments(
        self, args, message, poscars_path, check_cli_error
    ):
        """Reject malformed plane groups and tolerances."""
        input_file = poscars_path / 'POSCAR_Ag(100)'
        check_cli_error(SymmetrizeSlabCLI, message, *args, '-i', input_file)

    @parametrize(
        'poscar_name,group',
        (
            ('POSCAR_Ag(100)', 'p6m'),  # Not a subgroup of p4m
            ('POSCAR_Ir(100)-(2x1)-O', 'cm[1 1]'),  # Same, for pmm
            ('POSCAR_diamond', 'pm[0 1]'),  # Found pm[1 0]: other mirror
            ('POSCAR_36C_cm', 'cm[1 -1]'),  # [1 2], but in the calc cell
            ('POSCAR_36C_p6m', 'cmm'),  # Needs a direction
            ('POSCAR_Fe3O4_SCV', 'cmm[1 2]'),  # Found cmm: no direction
        ),
    )
    def test_invalid_reduction(
        self, poscar_name, group, poscars_path, check_cli_error
    ):
        """Reject groups that are not a reduction of the detected one."""
        message = f'Cannot enforce plane group {group}'
        args = ('-g', group, '-i', poscars_path / poscar_name)
        check_cli_error(SymmetrizeSlabCLI, message, *args)

    @parametrize(
        'poscar_name,group',
        (
            ('POSCAR_Ir(100)-(2x1)-O', None),  # pmm
            ('POSCAR_Ir(100)-(2x1)-O', 'p2'),
            ('POSCAR_Ir(100)-(2x1)-O', 'pm[0 1]'),
            ('POSCAR_36C_cm', 'cm[1 2]'),  # The detected group
            ('POSCAR_36C_p6m', 'cmm[1 2]'),
        ),
    )
    def test_matches_calc(
        self, poscar_name, group, poscars_path, tmp_path, draws, run_cli
    ):  # pylint: disable=too-many-arguments
        """The output is what calc gives with the same SYMMETRY_FIX."""
        rattled = _rattle(
            poscars_path / poscar_name, tmp_path / 'POSCAR_in', draws[0].rng
        )
        expected_file = tmp_path / 'POSCAR_expected'
        _write_reference(rattled, expected_file, group or '')

        group_args = ['-g', group] if group else []
        output_file = run_cli(SymmetrizeSlabCLI, *group_args, '-i', rattled)
        assert _read(output_file) == _read(expected_file)

    def test_p1_keeps_unit_cell(self, write_poscar, run_cli):
        """Without symmetry, a cell that could be reduced is kept."""
        input_file = write_poscar(
            {'Ag': [(0, 0, 0.5)]}, a_vector=(4, 0, 0), b_vector=(-4, 5.5, 0)
        )
        output_file = run_cli(SymmetrizeSlabCLI, '-g', 'p1', '-i', input_file)
        ab_cell = poscar.read(output_file).ab_cell
        assert_allclose(ab_cell.T, [(4, 0), (-4, 5.5)], atol=1e-10)

    @parametrize(
        'args,expected',
        (
            (['-e', '0.001'], (0.001, 0.001)),
            (['-e', '0.05', '--symmetry-eps-z', '0.02'], (0.05, 0.02)),
        ),
    )
    def test_tolerances(self, args, expected, poscars_path, run_cli, mocker):
        """Pass the tolerances to calc, as SYMMETRY_EPS does."""
        find = mocker.spy(symmetry, 'findSymmetry')
        input_file = poscars_path / 'POSCAR_Ag(100)'

        run_cli(SymmetrizeSlabCLI, *args, '-i', input_file)

        # call_args.args needs Python >= 3.8; index for Python 3.7.
        (_, rpars), _ = find.call_args
        eps = rpars.SYMMETRY_EPS
        assert (float(eps), eps.z) == expected
