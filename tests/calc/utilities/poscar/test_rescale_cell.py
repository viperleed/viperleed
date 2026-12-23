"""Tests for the viperleed poscar rescale_cell utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

import io

import numpy as np
from numpy.testing import assert_allclose
import pytest
from pytest_cases import parametrize, parametrize_with_cases

from tests.calc.poscar_slabs import CasePOSCARSlabs
from tests.calc.tags import CaseTag as Tag
from tests.helpers import POSCAR_PATH
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.rescale_cell import RescaleCellCLI

from . import GEOMETRY_ATOL


@parametrize(
    scaling=(
        (1,),
        (1.25,),
        (1.1, 0.9, 1.3),
        (1.1, 1, 1),
        (1, 0.9, 1),
        (1, 1, 1.3),
    ),
    ids=('identity', 'isotropic', 'anisotropic', 'a-only', 'b-only', 'c-only'),
)
@parametrize_with_cases(
    'test_case', cases=CasePOSCARSlabs, has_tag=Tag.BULK_PROPERTIES
)
def test_rescale_existing_poscar(test_case, scaling, tmp_path):
    """Apply the requested scaling to reference-cell vectors."""
    _, _, info = test_case
    input_file = POSCAR_PATH / info.poscar.name
    original = poscar.read(input_file)
    output_file = tmp_path / 'POSCAR_scaled'

    assert (
        RescaleCellCLI()(
            [*map(str, scaling), '-i', str(input_file), '-o', str(output_file)]
        )
        == 0
    )

    scaled = poscar.read(output_file)
    factors = np.broadcast_to(scaling, (3,))
    # Lattice vectors are columns; each is scaled by its own factor.
    expected_ucell = original.ucell * factors
    original_frac = np.array([atom.pos for atom in original])
    assert scaled.n_atoms == info.poscar.n_atoms
    assert scaled.n_per_elem == original.n_per_elem
    assert [atom.el for atom in scaled] == [atom.el for atom in original]
    assert_allclose(scaled.ucell, expected_ucell, atol=GEOMETRY_ATOL, rtol=0)
    assert_allclose(
        scaled.poscar_scaling,
        original.poscar_scaling,
        atol=GEOMETRY_ATOL,
        rtol=0,
    )
    assert_allclose(
        [atom.pos for atom in scaled],
        original_frac,
        atol=GEOMETRY_ATOL,
        rtol=0,
    )
    assert_allclose(
        [scaled.ucell @ atom.pos for atom in scaled],
        original_frac @ expected_ucell.T,
        atol=GEOMETRY_ATOL,
        rtol=0,
    )
    # Ratios of cell volumes accumulate float64 round-off from two
    # determinants; the relative tolerance is appropriate here.
    volume_ratio = np.linalg.det(scaled.ucell) / np.linalg.det(original.ucell)
    assert volume_ratio == pytest.approx(np.prod(factors), rel=1e-12)


def test_rescale_tilted_cell(make_simple_slab):
    """Anisotropic scaling of basis vectors preserves shear geometry."""
    slab = make_simple_slab(
        'Ag',
        [(0.25, 0.25, 0.5), (0.5, 0.2, 0.3)],
        c_vector=(1, 0.5, 10),
        a_vector=(2, 0, 0),
        b_vector=(1, 3, 0),
    )
    cli = RescaleCellCLI()

    scaled = cli.process_slab(slab, cli.parse_cli_args(['2', '3', '0.5']))

    expected_ucell = np.array([[4, 3, 0.5], [0, 9, 0.25], [0, 0, 5]])
    assert_allclose(scaled.ucell, expected_ucell, atol=GEOMETRY_ATOL, rtol=0)
    assert scaled.n_per_elem == {'Ag': 2}
    assert_allclose(
        [atom.pos for atom in scaled],
        [(0.25, 0.25, 0.5), (0.5, 0.2, 0.3)],
        atol=GEOMETRY_ATOL,
        rtol=0,
    )
    assert_allclose(
        [scaled.ucell @ atom.pos for atom in scaled],
        [(2, 2.375, 2.5), (2.75, 1.875, 1.5)],
        atol=GEOMETRY_ATOL,
        rtol=0,
    )


@parametrize(
    scaling=(
        ('nan',),
        ('inf',),
        ('-inf',),
        ('1', 'nan', '1'),
        ('1', '1', 'inf'),
    )
)
def test_reject_nonfinite_scaling(scaling):
    """Reject non-finite factors before transforming the cell."""
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI().parse_cli_args(list(scaling))
    assert exc.value.code == 2


@parametrize(scaling=(('1', '2'), ('1', '2', '3', '4'), ('invalid',)))
def test_reject_invalid_scaling_arguments(scaling):
    """Accept only one or three numeric scale factors."""
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI().parse_cli_args(list(scaling))
    assert exc.value.code == 2


@parametrize(
    scaling=(
        ('-1',),
        ('-1', '1', '1'),
        ('1', '-1', '1'),
        ('1', '1', '-1'),
        ('-1', '-1', '1'),
    )
)
def test_reject_negative_scaling(scaling):
    """Scaling must preserve the direction of each lattice vector."""
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI().parse_cli_args(list(scaling))
    assert exc.value.code == 2


@parametrize(
    scaling=(('0',), ('1', '0', '1'), ('1e308',), ('1e-5',), ('1e-6',))
)
def test_invalid_resulting_cell(scaling, tmp_path):
    """Fail cleanly if scaling would produce an unusable unit cell."""
    output_file = tmp_path / 'POSCAR_scaled'
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI()(
            [
                *scaling,
                '-i',
                str(POSCAR_PATH / 'POSCAR_Ag(100)'),
                '-o',
                str(output_file),
            ]
        )
    assert exc.value.code == 2
    assert not output_file.exists()


@parametrize_with_cases(
    'test_case', cases=CasePOSCARSlabs, has_tag=Tag.BULK_PROPERTIES
)
def test_sequential_and_inverse_scaling(test_case, tmp_path):
    """Composition and inverse scaling recover the expected geometry."""
    _, _, info = test_case
    input_file = POSCAR_PATH / info.poscar.name
    first = np.array([1.25, 0.8, 2])
    second = np.array([0.9, 1.5, 0.75])

    def scale(source, factors, name):
        output = tmp_path / name
        assert (
            RescaleCellCLI()(
                [
                    *map(str, factors),
                    '-i',
                    str(source),
                    '-o',
                    str(output),
                ]
            )
            == 0
        )
        return output

    once = scale(input_file, first, 'POSCAR_once')
    twice = scale(once, second, 'POSCAR_twice')
    combined = scale(input_file, first * second, 'POSCAR_combined')
    restored = scale(twice, 1 / (first * second), 'POSCAR_restored')

    for actual_file, expected_file in (
        (twice, combined),
        (restored, input_file),
    ):
        actual = poscar.read(actual_file)
        expected = poscar.read(expected_file)
        assert actual.n_per_elem == expected.n_per_elem
        assert [atom.el for atom in actual] == [atom.el for atom in expected]
        assert_allclose(
            actual.ucell, expected.ucell, atol=GEOMETRY_ATOL, rtol=0
        )
        assert_allclose(
            [atom.pos for atom in actual],
            [atom.pos for atom in expected],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )
        assert_allclose(
            [actual.ucell @ atom.pos for atom in actual],
            [expected.ucell @ atom.pos for atom in expected],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )


@parametrize(
    'scale,mode,coordinates',
    [('2', 'Direct', '0.5 0.5 0.25'), ('1', 'Cartesian', '1 1.5 2.5')],
)
def test_rescale_poscar_input(scale, mode, coordinates, monkeypatch, capsys):
    """Scale supported direct and Cartesian input through the CLI."""
    contents = (
        f'Analytic slab\n{scale}\n2 0 0\n0 3 0\n0 0 10\nAg\n1\n'
        f'{mode}\n{coordinates}\n'
    )
    monkeypatch.setattr('sys.stdin', io.StringIO(contents))
    assert RescaleCellCLI()(['1.5', '0.5', '2']) == 0

    scaled = poscar.read(io.StringIO(capsys.readouterr().out))
    assert scaled.n_per_elem == {'Ag': 1}
    expected_cell = np.diag([3, 1.5, 20]) * float(scale)
    assert_allclose(scaled.ucell, expected_cell, atol=GEOMETRY_ATOL, rtol=0)
    position = next(iter(scaled)).pos
    assert_allclose(position, [0.5, 0.5, 0.25], atol=GEOMETRY_ATOL, rtol=0)
    assert_allclose(
        scaled.ucell @ position,
        expected_cell @ [0.5, 0.5, 0.25],
        atol=GEOMETRY_ATOL,
        rtol=0,
    )


def test_precise_poscar_scaling(tmp_path):
    """Reject a POSCAR scale that the writer would round."""
    input_file = tmp_path / 'POSCAR_input'
    output_file = tmp_path / 'POSCAR_scaled'
    input_file.write_text(
        'Analytic slab\n1.23456789\n2 0 0\n0 3 0\n0 0 10\n'
        'Ag\n1\nDirect\n0.5 0.5 0.25\n'
    )
    # The POSCAR writer keeps six decimals of the scaling factor, which
    # would change this cell by ~1e-6 A. Refuse rather than write it.
    # Expect success once the writer keeps the full scaling factor.
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI()(['1', '-i', str(input_file), '-o', str(output_file)])
    assert exc.value.code == 2
    assert not output_file.exists()


def test_unrepresentable_written_cell(tmp_path):
    """Reject overflow when writing vectors with the retained scale."""
    input_file = tmp_path / 'POSCAR_input'
    output_file = tmp_path / 'POSCAR_scaled'
    input_file.write_text(
        'Analytic slab\n1e-308\n1e308 0 0\n0 1e308 0\n0 0 1e308\n'
        'Ag\n1\nDirect\n0.5 0.5 0.25\n'
    )
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI()(['2', '-i', str(input_file), '-o', str(output_file)])
    assert exc.value.code == 2
    assert not output_file.exists()


def test_singular_after_output_roundtrip(tmp_path):
    """Reject a cell that becomes singular when read back."""
    input_file = tmp_path / 'POSCAR_input'
    output_file = tmp_path / 'POSCAR_scaled'
    input_file.write_text(
        'Analytic slab\n0.14455\n0.1 0 0\n0 3 0\n0 0 10\n'
        'Ag\n1\nDirect\n0.5 0.5 0.25\n'
    )
    # Scaling the first vector to 1e-4 A rounds it just below the reader
    # threshold when divided by the POSCAR factor and multiplied back.
    reader = poscar.POSCARStreamReader(io.StringIO())
    factor = reader.ucell_eps / (0.1 * 0.14455)
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI()(
            [
                str(factor),
                '1',
                '1',
                '-i',
                str(input_file),
                '-o',
                str(output_file),
            ]
        )
    assert exc.value.code == 2
    assert not output_file.exists()


def test_orientation_after_output_roundtrip(tmp_path):
    """Reject a change of handedness caused by reader normalization."""
    input_file = tmp_path / 'POSCAR_input'
    output_file = tmp_path / 'POSCAR_scaled'
    input_file.write_text(
        'Analytic slab\n1\n0.1 1 0\n1 20 0\n0 0 10\n'
        'Ag\n1\nDirect\n0.5 0.5 0.25\n'
    )
    # The in-plane determinant is positive before scaling. The reader
    # would zero a_x after scaling a, reversing the determinant sign.
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI()(
            [
                '0.0009',
                '1',
                '1',
                '-i',
                str(input_file),
                '-o',
                str(output_file),
            ]
        )
    assert exc.value.code == 2
    assert not output_file.exists()


def test_geometry_loss_after_output_roundtrip(tmp_path):
    """Reject loss of a shear component in an otherwise valid cell."""
    input_file = tmp_path / 'POSCAR_input'
    output_file = tmp_path / 'POSCAR_scaled'
    input_file.write_text(
        'Analytic slab\n1\n2 0 0\n0.0002 2 0\n0 0 10\n'
        'Ag\n1\nDirect\n0.5 0.5 0.25\n'
    )
    # Scaling b by 1/4 leaves a nonsingular cell, but the default
    # reader would discard the resulting 5e-5 Angstrom shear component.
    with pytest.raises(SystemExit) as exc:
        RescaleCellCLI()(
            [
                '1',
                '0.25',
                '1',
                '-i',
                str(input_file),
                '-o',
                str(output_file),
            ]
        )
    assert exc.value.code == 2
    assert not output_file.exists()
