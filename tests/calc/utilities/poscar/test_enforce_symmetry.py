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
import pytest
from pytest_cases import fixture, parametrize, parametrize_with_cases

from tests.calc import poscar_slabs
from tests.calc.poscar_slabs import CasePOSCARSlabs
from tests.calc.tags import CaseTag as Tag
from tests.helpers import POSCAR_PATH
from viperleed.calc import symmetry
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.symmetry_eps import SymmetryEps
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.base import EPS_DEFAULT
from viperleed.utilities.poscar.enforce_symmetry import SymmetrizeSlabCLI
from viperleed.utilities.poscar.find_symmetry import FindSymmetryCLI

# Largest random in-plane displacement per Cartesian component (A).
# Rattling makes symmetrization move atoms, so that the comparison
# with the reference is not trivially satisfied by an unchanged slab.
_RATTLE_XY = 0.02

# Cases with an independently known group (as in test_find_symmetry)
with_known_group = parametrize_with_cases(
    'test_case',
    cases=(
        CasePOSCARSlabs.case_poscar,
        CasePOSCARSlabs.case_poscar_al2o3_nial111,
        CasePOSCARSlabs.case_poscar_tio2_supercell,
    ),
)

# Select the infoless cases to test each regular POSCAR file once,
# without the specialized cases that reuse or modify those same inputs.
all_poscars = parametrize_with_cases(
    'test_case', cases=poscar_slabs, has_tag=Tag.NO_INFO
)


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


def _reference(
    input_file, output_file, eps=EPS_DEFAULT, eps_z=None, plane_group=None
):
    """Symmetrize `input_file` with viperleed.calc; write `output_file`.

    This is what calc does with SYMMETRY_EPS = eps eps_z and, if
    given, SYMMETRY_FIX = plane_group. Return the symmetrized slab.
    """
    slab = poscar.read(input_file)
    rpars = Rparams()
    rpars.SYMMETRY_EPS = SymmetryEps(eps, eps_z)
    if plane_group:
        rpars.SYMMETRY_FIX = plane_group
    slab.full_update(rpars)
    symmetry.findSymmetry(slab, rpars)
    symmetry.enforceSymmetry(slab, rpars)
    poscar.write(slab, output_file, comments='none')
    return slab


def _run_cli(args, output_file):
    """Run enforce_symmetry, writing to `output_file`."""
    assert SymmetrizeSlabCLI()([*args, '-o', str(output_file)]) == 0


def _write_two_atoms(path, angle, oxygen_xy):
    """Write a slab with |a| = |b| = 3 A, Ag at the origin, and an O."""
    cos, sin = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    path.write_text(
        f'Acute cell\n1.0\n3 0 0\n{3 * cos:.16f} {3 * sin:.16f} 0\n0 0 20\n'
        'Ag O\n1 1\nDirect\n0 0 0.5\n'
        f'{oxygen_xy[0]} {oxygen_xy[1]} 0.6\n',
        encoding='utf-8',
    )
    return path


def _run_cli_error(args, output_file):
    """Run enforce_symmetry expecting a usage error and no output."""
    with pytest.raises(SystemExit) as exc:
        SymmetrizeSlabCLI()([*args, '-o', str(output_file)])
    assert exc.value.code == 2
    assert not output_file.exists()


def _plane_group(poscar_file, capsys):
    """Return the plane group that find_symmetry reports for a file."""
    capsys.readouterr()
    FindSymmetryCLI()(['-i', str(poscar_file)])
    return capsys.readouterr().out.strip().splitlines()[-1]


def _read(path):
    """Return the lines of a POSCAR after the free-text first line."""
    return path.read_text(encoding='utf-8').splitlines()[1:]


@all_poscars
def test_matches_calc(test_case, tmp_path, draws):
    """The output is what viperleed.calc gives for the same input."""
    *_, info = test_case
    rattled = _rattle(
        POSCAR_PATH / info.poscar.name, tmp_path / 'POSCAR_in', draws[0].rng
    )
    output_file = tmp_path / 'POSCAR_out'
    expected_file = tmp_path / 'POSCAR_expected'
    _reference(rattled, expected_file)

    _run_cli(['-i', str(rattled)], output_file)

    assert _read(output_file) == _read(expected_file)


@with_known_group
def test_known_group(test_case, tmp_path, capsys):
    """The output has the plane group known for the input."""
    *_, info = test_case
    output_file = tmp_path / 'POSCAR_out'

    _run_cli(['-i', str(POSCAR_PATH / info.poscar.name)], output_file)

    assert _plane_group(output_file, capsys) == info.symmetry.hermann


@parametrize(
    'args,tolerances,changes_result',
    (
        (['-e', '0.001'], (0.001, None), True),  # In2O3 is p1 at this eps
        (
            ['--symmetry-eps', '0.05', '--symmetry-eps-z', '0.02'],
            (0.05, 0.02),
            False,
        ),
    ),
)
def test_tolerances(args, tolerances, changes_result, tmp_path, mocker):
    """Pass the tolerances to viperleed.calc, as SYMMETRY_EPS does."""
    eps, eps_z = tolerances
    input_file = POSCAR_PATH / 'POSCAR_In2O3_(111)'
    output_file = tmp_path / 'POSCAR_out'
    expected_file = tmp_path / 'POSCAR_expected'
    default_file = tmp_path / 'POSCAR_default'
    _reference(input_file, expected_file, eps=eps, eps_z=eps_z)
    _reference(input_file, default_file)
    find = mocker.patch.object(
        symmetry, 'findSymmetry', wraps=symmetry.findSymmetry
    )

    _run_cli([*args, '-i', str(input_file)], output_file)

    # call_args.args needs Python >= 3.8; index for Python 3.7.
    (_, rpars), _ = find.call_args
    used_eps = rpars.SYMMETRY_EPS
    assert (float(used_eps), used_eps.z) == (eps, eps_z or eps)
    assert _read(output_file) == _read(expected_file)
    assert (_read(output_file) != _read(default_file)) == changes_result


_SUBGROUPS = {  # POSCAR, (detected group, requested subgroups)
    'POSCAR_Ir(100)-(2x1)-O': ('pmm', ('p2', 'pm[1 0]', 'pm[0 1]', 'p1')),
    'POSCAR_Fe3O4_SCV': ('cmm', ('cm[1 1]', 'p2', 'p1')),
    'POSCAR_Cu2O_111': ('p3m1', ('p3', 'p1')),
    'POSCAR_36C_p6m': ('p6m', ('p6', 'p3m1', 'p31m', 'p3', 'p2')),
    'POSCAR_Fe2O3_012_1x1_not_optimized': ('pg[0 1]', ('p1',)),
}


@parametrize(
    'poscar_name,group',
    [
        (name, group)
        for name, (_, groups) in _SUBGROUPS.items()
        for group in groups
    ],
)
def test_subgroup(poscar_name, group, tmp_path, capsys, draws):
    """Enforce a requested subgroup as calc does for SYMMETRY_FIX."""
    input_file = POSCAR_PATH / poscar_name
    assert _plane_group(input_file, capsys) == _SUBGROUPS[poscar_name][0]
    rattled = _rattle(input_file, tmp_path / 'POSCAR_in', draws[0].rng)
    output_file = tmp_path / 'POSCAR_out'
    expected_file = tmp_path / 'POSCAR_expected'
    expected = _reference(rattled, expected_file, plane_group=group)
    assert expected.planegroup == group.split('[')[0]  # calc accepts it

    _run_cli(['-g', group, '-i', str(rattled)], output_file)

    assert _read(output_file) == _read(expected_file)


@parametrize(
    'poscar_name,group',
    (
        ('POSCAR_Ag(100)', 'p6m'),  # Not a subgroup of p4m
        ('POSCAR_Ag(100)', 'p3'),
        ('POSCAR_Ag(100)', 'pm[1 1]'),  # No mirror along [1 1] in pm
        ('POSCAR_Cu2O_111', 'p4m'),  # Not a subgroup of p3m1
        ('POSCAR_Ir(100)-(2x1)-O', 'cm[1 1]'),  # Not a subgroup of pmm
        ('POSCAR_Ir(100)-(2x1)-O', 'p4m'),  # Higher than pmm
        ('POSCAR_diamond', 'pm[0 1]'),  # Found pm[1 0]: other mirror
        ('POSCAR_36C_cm', 'cm[1 1]'),  # Found cm[1 2]: other mirror
        ('POSCAR_36C_cm', 'cm[1 -1]'),  # [1 2] in the rotated cell
    ),
)
def test_invalid_subgroup(poscar_name, group, tmp_path):
    """Reject plane groups that are not subgroups of the found one."""
    _run_cli_error(
        ['-g', group, '-i', str(POSCAR_PATH / poscar_name)],
        tmp_path / 'POSCAR_out',
    )


@parametrize(
    'args',
    (
        ['-g', 'pm'],  # Mirror without direction
        ['-g', 'p5'],
        ['-g', ''],
        ['-e', '0'],
        ['-e', '-0.1'],
        ['-e', 'nan'],
        ['-e', 'inf'],
        ['--symmetry-eps-z', '0'],
    ),
)
def test_invalid_arguments(args, tmp_path):
    """Reject malformed plane groups and tolerances."""
    _run_cli_error(
        [*args, '-i', str(POSCAR_PATH / 'POSCAR_Ag(100)')],
        tmp_path / 'POSCAR_out',
    )


class TestDirectionInAcuteCell:
    """Directions refer to the input cell, also if calc changes it.

    findSymmetry turns acute cells into obtuse ones, with new unit
    vectors a' = -b and b' = a. Thus [1 1] becomes [-1 1], and [1 -1]
    becomes [1 1].
    """

    @fixture(autouse=True)
    def fixture_run_in_tmp(self, tmp_path, monkeypatch):
        """Run in a temporary directory, where files may be created."""
        monkeypatch.chdir(tmp_path)

    def test_detected_direction(self, tmp_path, capsys):
        """Accept the detected group with its direction in the input."""
        # O is on the long diagonal: the only mirror is along [1 1]
        input_file = _write_two_atoms(tmp_path / 'POSCAR_in', 70, (0.3, 0.3))
        output_file = tmp_path / 'POSCAR_out'

        _run_cli(['-g', 'cm[1 1]', '-i', str(input_file)], output_file)

        assert _plane_group(output_file, capsys).startswith('cm[')

    def test_wrong_direction(self, tmp_path, capsys):
        """Reject the detected group with the other direction."""
        input_file = _write_two_atoms(tmp_path / 'POSCAR_in', 70, (0.3, 0.3))
        _run_cli_error(
            ['-g', 'cm[1 -1]', '-i', str(input_file)], tmp_path / 'POSCAR_out'
        )
        assert 'direction' in capsys.readouterr().err

    @parametrize(
        'group,kept', (('cm[1 1]', True), ('cm[1 -1]', False), ('cmm', False))
    )
    def test_reduction(self, group, kept, tmp_path):
        """The mirror that is kept is the one along the direction."""
        # O is 0.05 A away from the centre of the cell, along [1 1].
        # This is within the default tolerance, so the group is cmm.
        # Only a mirror along [1 1] allows this displacement.
        displacement = 0.01
        oxygen_xy = (0.5 + displacement,) * 2
        input_file = _write_two_atoms(tmp_path / 'POSCAR_in', 70, oxygen_xy)
        ab_cell = poscar.read(input_file).ab_cell
        output_file = tmp_path / 'POSCAR_out'

        _run_cli(['-g', group, '-i', str(input_file)], output_file)

        slab = poscar.read(output_file)
        silver, oxygen = (slab.ab_cell @ atom.pos[:2] for atom in slab)
        # The output may have another cell, but the same Cartesian frame
        distance = np.linalg.solve(ab_cell, oxygen - silver) % 1
        expected = oxygen_xy if kept else (0.5, 0.5)
        np.testing.assert_allclose(distance, expected, atol=1e-10, rtol=0)

    @parametrize(group=('cm[1 1]', 'cm[1 0]', 'cmm[1 -1]'))
    @parametrize(existing=(None, 'SYMMETRY_FIX = p1 ! By the user\n'))
    def test_parameters_file_untouched(self, group, existing, tmp_path):
        """The utility neither creates nor edits a PARAMETERS file."""
        input_file = _write_two_atoms(tmp_path / 'POSCAR_in', 60, (0, 0))
        parameters = tmp_path / 'PARAMETERS'
        if existing:
            parameters.write_text(existing, encoding='utf-8')

        _run_cli(['-g', group, '-i', str(input_file)], tmp_path / 'POSCAR_out')

        if existing:
            assert parameters.read_text(encoding='utf-8') == existing
        else:
            assert not parameters.exists()


def test_detected_group_with_direction(tmp_path, capsys, draws):
    """Accept the detected group when requested with its direction."""
    # This cell is hexagonal, and symmetric but for the in-plane part
    # of the c vector, along [1 2]. Thus, this is the only mirror. calc
    # rotates the cell by 120 deg: the mirror is then along [1 -1].
    rattled = _rattle(
        POSCAR_PATH / 'POSCAR_36C_cm', tmp_path / 'POSCAR_in', draws[0].rng
    )
    output_file = tmp_path / 'POSCAR_out'

    _run_cli(['-g', 'cm[1 2]', '-i', str(rattled)], output_file)

    assert _plane_group(output_file, capsys) == 'cm[ 1 -1]'


def test_missing_direction_message(tmp_path, capsys):
    """Tell the user that a valid subgroup lacks its direction."""
    _run_cli_error(
        ['-g', 'cmm', '-i', str(POSCAR_PATH / 'POSCAR_36C_p6m')],
        tmp_path / 'POSCAR_out',
    )
    assert 'direction' in capsys.readouterr().err
