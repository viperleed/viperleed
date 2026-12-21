"""Tests for the viperleed poscar attach_bulk utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

import numpy as np
from numpy.testing import assert_allclose
from pytest_cases import parametrize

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

        _attach_bulk(slab, bulk)

        assert slab.n_per_elem == {'Ag': 2}
        assert slab.n_atoms == 2
        assert len({atom.num for atom in slab}) == 2
        assert all(slab.atlist.get(atom.num) is atom for atom in slab)
        assert all(atom.slab is slab for atom in slab)
        assert_allclose(slab.ucell, expected_ucell, atol=GEOMETRY_ATOL, rtol=0)
        coordinates = [slab.ucell @ atom.pos for atom in slab]
        coordinates = sorted(coordinates, key=lambda pos: pos[2])
        assert_allclose(
            coordinates, expected_coordinates, atol=GEOMETRY_ATOL, rtol=0
        )

    def test_attach_bulk_preserves_bulk_input(self, make_simple_slab):
        """Attaching bulk must preserve the input bulk coordinates."""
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

        _attach_bulk(slab, bulk)

        assert bulk.n_per_elem == {'O': 1}
        assert bulk_atom.num == 1
        assert bulk_atom.slab is bulk
        assert_allclose(
            bulk_atom.pos, original_pos, atol=GEOMETRY_ATOL, rtol=0
        )
        assert_allclose(
            bulk_atom.cartpos, original_cartpos, atol=GEOMETRY_ATOL, rtol=0
        )
        assert slab.n_per_elem == {'Ag': 1, 'O': 1}
        attached_atom = next(atom for atom in slab if atom.el == 'O')
        assert attached_atom is not bulk_atom
        assert not np.shares_memory(attached_atom.pos, bulk_atom.pos)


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
