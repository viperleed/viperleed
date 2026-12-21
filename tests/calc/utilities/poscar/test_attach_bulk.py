"""Tests for the viperleed poscar attach_bulk utility."""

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
from tests.helpers import POSCAR_PATH
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.attach_bulk import AttachBulkCLI, _attach_bulk

from . import GEOMETRY_ATOL


class TestAttachBulk:
    """Test geometry, atom numbering, and ownership after attachment."""

    @parametrize(
        'bulk_c_vector,slab_atom_num',
        [((0, 0, 2), 1), ((1, 0, 2), 2)],
        ids=('orthogonal', 'tilted'),
    )
    def test_attach_bulk_preserves_geometry(
        self, make_simple_slab, bulk_c_vector, slab_atom_num
    ):
        """Stack the cells while preserving their atomic geometry."""
        slab = make_simple_slab('Ag', [(0.2, 0.3, 0.6)])
        bulk = make_simple_slab('Ag', [(0.2, 0.3, 0.4)], bulk_c_vector)
        expected_ucell = slab.ucell.copy()
        expected_ucell[:, 2] += bulk.c_vector
        # Bulk stays at the bottom of the combined unit cell. Translate
        # the surface slab rigidly by the full bulk repeat vector.
        expected_coordinates = [
            bulk.ucell @ bulk.atlist[0].pos,
            slab.ucell @ slab.atlist[0].pos + bulk.c_vector,
        ]
        # A non-contiguous number is valid, e.g. after deleting an atom.
        # Use it in the tilted case to test the geometry independently
        # of the duplicate-number failure in the orthogonal case.
        slab.atlist[0].num = slab_atom_num
        slab.atlist.update_atoms_map()

        combined = _attach_bulk(slab, bulk)

        assert combined.n_per_elem == {'Ag': 2}
        assert combined.n_atoms == 2
        assert len({atom.num for atom in combined}) == 2
        assert all(combined.atlist.get(atom.num) is atom for atom in combined)
        assert all(atom.slab is combined for atom in combined)
        assert_allclose(
            combined.ucell, expected_ucell, atol=GEOMETRY_ATOL, rtol=0
        )
        coordinates = [combined.ucell @ atom.pos for atom in combined]
        coordinates = sorted(coordinates, key=lambda pos: pos[2])
        assert_allclose(
            coordinates, expected_coordinates, atol=GEOMETRY_ATOL, rtol=0
        )
        assert_allclose(
            sorted(atom.cartpos[2] for atom in combined),
            [0, coordinates[1][2] - coordinates[0][2]],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )

    def test_attach_bulk_preserves_inputs(self, make_simple_slab):
        """Attaching bulk must leave both input slabs unchanged."""
        slab = make_simple_slab('Ag', [(0.2, 0.3, 0.6)])
        bulk = make_simple_slab('O', [(0.7, 0.3, 0.4)], (0, 0, 2))
        # A slab that has had an atom removed may have non-contiguous
        # atom numbers. Start with disjoint numbers to exercise copying
        # independently of the overlapping-number case above.
        slab.atlist[0].num = 2
        slab.atlist.update_atoms_map()
        bulk_atom = bulk.atlist[0]
        original_pos = bulk_atom.pos.copy()
        original_cartpos = bulk_atom.cartpos.copy()
        slab_atom = slab.atlist[0]
        original_slab_cell = slab.ucell.copy()
        original_slab_pos = slab_atom.pos.copy()

        combined = _attach_bulk(slab, bulk)

        assert bulk.n_per_elem == {'O': 1}
        assert bulk_atom.num == 1
        assert bulk_atom.slab is bulk
        assert_allclose(
            bulk_atom.pos, original_pos, atol=GEOMETRY_ATOL, rtol=0
        )
        assert_allclose(
            bulk_atom.cartpos, original_cartpos, atol=GEOMETRY_ATOL, rtol=0
        )
        assert slab.n_per_elem == {'Ag': 1}
        assert slab.atlist[0] is slab_atom
        assert slab_atom.num == 2
        assert slab_atom.slab is slab
        assert_allclose(
            slab.ucell, original_slab_cell, atol=GEOMETRY_ATOL, rtol=0
        )
        assert_allclose(
            slab_atom.pos, original_slab_pos, atol=GEOMETRY_ATOL, rtol=0
        )
        assert combined is not slab
        assert combined.n_per_elem == {'Ag': 1, 'O': 1}
        for original in (slab_atom, bulk_atom):
            attached = next(
                atom for atom in combined if atom.el == original.el
            )
            assert attached is not original
            assert not np.shares_memory(attached.pos, original.pos)

    def test_inconsistent_in_plane_cell(self, make_simple_slab):
        """Reject incompatible lattices before changing the slab."""
        slab = make_simple_slab('Ag', [(0.2, 0.3, 0.6)])
        bulk = make_simple_slab('Ag', [(0.2, 0.3, 0.4)], a_vector=(2.01, 0, 0))
        original_cell = slab.ucell.copy()
        original_pos = slab.atlist[0].pos.copy()

        with pytest.raises(ValueError, match='not equal in a and b'):
            _attach_bulk(slab, bulk)

        assert_allclose(slab.ucell, original_cell, atol=GEOMETRY_ATOL, rtol=0)
        assert_allclose(
            slab.atlist[0].pos, original_pos, atol=GEOMETRY_ATOL, rtol=0
        )

    @parametrize(
        bulk_c_vector=((0, 0, -10), (0, 0, -2), (1, 0, -2)),
        ids=('singular', 'antiparallel', 'tilted'),
    )
    def test_bulk_c_on_other_side_of_ab_plane(
        self, make_simple_slab, bulk_c_vector
    ):
        """Reject bulk c vectors that could cancel the slab c vector."""
        # With slab c = (0, 0, 10) and bulk c = (0, 0, -10), the summed
        # cell would be singular. Any bulk c below the a-b plane would
        # flip the stacking, so reject them all before computing.
        slab = make_simple_slab('Ag', [(0.2, 0.3, 0.6)])
        bulk = make_simple_slab('Ag', [(0.2, 0.3, 0.4)], bulk_c_vector)

        with pytest.raises(ValueError, match='same side of the a-b plane'):
            _attach_bulk(slab, bulk)


@parametrize_with_cases(
    'test_case',
    cases=(
        CasePOSCARSlabs.case_poscar_ag100,
        CasePOSCARSlabs.case_bulk_repeat_poscar,
        CasePOSCARSlabs.case_poscar_tio2_small,
    ),
)
def test_attach_existing_bulk(test_case, tmp_path):
    """Stack one detected bulk repeat below a reference slab."""
    _, case_rpars, info = test_case
    slab = poscar.read(POSCAR_PATH / info.poscar.name)
    rpars = Rparams()
    rpars.SYMMETRY_EPS = case_rpars.SYMMETRY_EPS
    rpars.BULK_LIKE_BELOW = info.bulk_properties.bulk_like_below
    slab.detect_bulk(rpars)
    bulk = slab.bulkslab

    # Programmatic callers may already have sorted the atoms by z. Keep
    # the declared POSCAR element order when attaching to such a slab.
    expected_elements = tuple(dict.fromkeys((*slab.elements, *bulk.elements)))
    slab.sort_by_z(bottom_to_top=False)

    expected_ucell = slab.ucell.copy()
    expected_ucell[:, 2] += bulk.c_vector
    surface_atoms = [
        (atom.el, slab.ucell @ atom.pos + bulk.c_vector) for atom in slab
    ]
    bulk_atoms = [(atom.el, bulk.ucell @ atom.pos) for atom in bulk]
    expected_atoms = surface_atoms + bulk_atoms
    expected_counts = Counter(el for el, _ in expected_atoms)
    original_bulk_cell = bulk.ucell.copy()
    original_bulk_positions = [atom.pos.copy() for atom in bulk]
    original_bulk_numbers = [atom.num for atom in bulk]

    combined = _attach_bulk(slab, bulk)

    assert combined.n_per_elem == expected_counts
    assert combined.elements == expected_elements
    assert (
        combined.n_atoms
        == info.poscar.n_atoms + info.bulk_properties.n_bulk_atoms
    )
    assert_allclose(
        combined.ucell, expected_ucell, atol=GEOMETRY_ATOL, rtol=0
    )
    merged_file = tmp_path / 'CONTCAR'
    poscar.write(combined, filename=merged_file)
    # Check the written lattice before the reader's usual zeroing of
    # small vector components (the Cu2O repeat has a tiny x component).
    with poscar.POSCARFileReader(merged_file, ucell_eps=0) as reader:
        written = reader.read()
    assert written.n_per_elem == expected_counts
    assert written.elements == expected_elements
    assert_allclose(written.ucell, expected_ucell, atol=GEOMETRY_ATOL, rtol=0)
    for element in expected_counts:
        expected = [pos for el, pos in expected_atoms if el == element]
        actual = [
            combined.ucell @ atom.pos
            for atom in combined
            if atom.el == element
        ]
        assert_allclose(actual, expected, atol=GEOMETRY_ATOL, rtol=0)
        # Reading the POSCAR folds atoms into the base cell in a and b.
        # The written geometry may differ by a periodic translation.
        written_cart = np.array(
            [
                written.ucell @ atom.pos
                for atom in written
                if atom.el == element
            ]
        )
        delta = np.linalg.solve(written.ucell, (written_cart - expected).T).T
        delta[:, :2] -= np.rint(delta[:, :2])
        assert_allclose(delta @ written.ucell.T, 0, atol=GEOMETRY_ATOL, rtol=0)
    assert {atom.num for atom in combined} == set(
        range(1, combined.n_atoms + 1)
    )
    assert all(combined.atlist.get(atom.num) is atom for atom in combined)
    assert all(atom.slab is combined for atom in combined)
    assert not combined.layers
    assert not combined.sublayers
    assert not combined.sitelist
    assert combined.bulkslab is None
    assert all(atom.layer is None for atom in combined)
    assert_allclose(bulk.ucell, original_bulk_cell, atol=GEOMETRY_ATOL, rtol=0)
    assert_allclose(
        [atom.pos for atom in bulk],
        original_bulk_positions,
        atol=GEOMETRY_ATOL,
        rtol=0,
    )
    assert [atom.num for atom in bulk] == original_bulk_numbers


def test_attach_bulk_cli_writes_combined_poscar(
    make_simple_slab, tmp_path, monkeypatch, mocker
):
    """Attach an oxygen bulk cell to a silver surface via the CLI."""
    slab = make_simple_slab('Ag', [(0.2, 0.3, 0.6)])
    bulk = make_simple_slab('O', [(0.7, 0.3, 0.4)], (0, 0, 2))
    monkeypatch.chdir(tmp_path)
    poscar.write(slab, filename='POSCAR_slab')
    poscar.write(bulk, filename='POSCAR_bulk')
    mocker.patch('builtins.input', side_effect=['POSCAR_slab', 'POSCAR_bulk'])
    # Keep pytest's root logger intact during the in-process CLI call.
    module = 'viperleed.utilities.poscar.attach_bulk'
    mocker.patch(f'{module}._set_up_logger')
    mocker.patch(f'{module}.close_all_handlers')

    exit_code = AttachBulkCLI()([])

    assert exit_code == 0
    combined = poscar.read('CONTCAR')
    assert combined.n_per_elem == {'Ag': 1, 'O': 1}
    assert_allclose(
        combined.ucell, np.diag([2, 2, 12]), atol=GEOMETRY_ATOL, rtol=0
    )
    coordinates = {atom.el: combined.ucell @ atom.pos for atom in combined}
    assert_allclose(
        coordinates['Ag'], (0.4, 0.6, 8), atol=GEOMETRY_ATOL, rtol=0
    )
    assert_allclose(
        coordinates['O'], (1.4, 0.6, 0.8), atol=GEOMETRY_ATOL, rtol=0
    )


def test_attach_bulk_cli_reports_write_failure(make_simple_slab, mocker):
    """A failed POSCAR write must result in an error status."""
    slab = make_simple_slab('Ag', [(0.2, 0.3, 0.6)])
    bulk = make_simple_slab('Ag', [(0.2, 0.3, 0.4)], (0, 0, 2))
    module = 'viperleed.utilities.poscar.attach_bulk'
    mocker.patch(f'{module}._set_up_logger')
    mocker.patch(f'{module}.close_all_handlers')
    mocker.patch(
        f'{module}._read_both_poscars_from_user_input',
        return_value=(slab, bulk),
    )
    # Isolate output error handling from the geometry computation.
    mocker.patch(f'{module}._attach_bulk')
    mocker.patch(f'{module}.poscar.write', side_effect=OSError)

    assert AttachBulkCLI()([]) == 2


def test_attach_bulk_cli_rejects_mismatched_cells(
    make_simple_slab, tmp_path, monkeypatch, mocker
):
    """Inconsistent cells must fail without writing a POSCAR."""
    slab = make_simple_slab('Ag', [(0.2, 0.3, 0.6)])
    bulk = make_simple_slab('Ag', [(0.2, 0.3, 0.4)], a_vector=(2.01, 0, 0))
    monkeypatch.chdir(tmp_path)
    poscar.write(slab, filename='POSCAR_slab')
    poscar.write(bulk, filename='POSCAR_bulk')
    mocker.patch('builtins.input', side_effect=['POSCAR_slab', 'POSCAR_bulk'])
    module = 'viperleed.utilities.poscar.attach_bulk'
    mocker.patch(f'{module}._set_up_logger')
    mocker.patch(f'{module}.close_all_handlers')

    assert AttachBulkCLI()([]) == 2
    assert not (tmp_path / 'CONTCAR').exists()
