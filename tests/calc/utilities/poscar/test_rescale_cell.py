"""Tests for the viperleed poscar rescale_cell utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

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
    scaling=((1.25,), (1.1, 0.9, 1.3)), ids=('isotropic', 'anisotropic')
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


def test_singular_scaling_does_not_write_output(tmp_path):
    """A zero scale factor must never produce a singular POSCAR."""
    output_file = tmp_path / 'POSCAR_scaled'
    with pytest.raises((SystemExit, ValueError)):
        RescaleCellCLI()(
            [
                '0',
                '-i',
                str(POSCAR_PATH / 'POSCAR_Ag(100)'),
                '-o',
                str(output_file),
            ]
        )
    assert not output_file.exists()
