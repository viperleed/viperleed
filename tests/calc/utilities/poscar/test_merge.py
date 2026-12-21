"""Tests for the viperleed poscar merge utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

import numpy as np
from numpy.testing import assert_allclose
import pytest

from viperleed.calc.files import poscar
from viperleed.utilities.poscar.merge import MergePoscarsCLI, merge_slabs

from . import GEOMETRY_ATOL


class TestMergeSlabs:
    """Test collision detection and atomic geometry."""

    def test_no_collision_at_different_heights(self, make_simple_slab):
        """Atoms at z=2 and z=8 A are separated by 6 A."""
        low = make_simple_slab('Ag', [(0.2, 0.3, 0.2)])
        high = make_simple_slab('Ag', [(0.2, 0.3, 0.8)])

        merged = merge_slabs([low, high], eps=0.1)

        # Compute Cartesian coordinates in the common unit-cell frame,
        # independent of each slab's surface-relative atom.cartpos.
        coordinates = [merged.ucell @ atom.pos for atom in merged]
        coordinates = sorted(coordinates, key=lambda pos: pos[2])
        assert merged.n_per_elem == {'Ag': 2}
        assert_allclose(
            merged.ucell, np.diag([2, 2, 10]), atol=GEOMETRY_ATOL, rtol=0
        )
        assert_allclose(
            coordinates,
            [(0.4, 0.6, 2), (0.4, 0.6, 8)],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )

    def test_collision_at_different_depths(self, make_simple_slab):
        """Coincident atoms may have different slab-relative depths."""
        low = make_simple_slab('Ag', [(0.2, 0.3, 0.2), (0.2, 0.3, 0.4)])
        high = make_simple_slab('Ag', [(0.2, 0.3, 0.2), (0.7, 0.3, 0.8)])

        # The bottom atoms coincide at (0.4, 0.6, 2) A, although the
        # top atoms are at different heights and in-plane positions.
        with pytest.raises(RuntimeError, match='Distance between atoms'):
            merge_slabs([low, high], eps=0.1)

    def test_merge_different_elements(self, make_simple_slab):
        """An element absent from the first slab must be retained."""
        silver = make_simple_slab('Ag', [(0.2, 0.3, 0.2)])
        oxygen = make_simple_slab('O', [(0.7, 0.3, 0.8)])

        merged = merge_slabs([silver, oxygen], eps=0.1)

        assert merged.n_per_elem == {'Ag': 1, 'O': 1}
        assert merged.n_atoms == 2
        assert {atom.num for atom in merged} == {1, 2}
        coordinates = {atom.el: merged.ucell @ atom.pos for atom in merged}
        assert_allclose(
            coordinates['Ag'], (0.4, 0.6, 2), atol=GEOMETRY_ATOL, rtol=0
        )
        assert_allclose(
            coordinates['O'], (1.4, 0.6, 8), atol=GEOMETRY_ATOL, rtol=0
        )

    def test_merge_preserves_inputs(self, make_simple_slab):
        """Merging must preserve the input atoms."""
        first = make_simple_slab('Ag', [(0.2, 0.3, 0.2)])
        second = make_simple_slab('Ag', [(0.7, 0.3, 0.8)])
        original_atoms = [first.atlist[0], second.atlist[0]]
        original_positions = [atom.pos.copy() for atom in original_atoms]
        original_cartpos = [atom.cartpos.copy() for atom in original_atoms]

        merged = merge_slabs([first, second], eps=0.1)

        for slab, atom, pos, cartpos in zip(
            (first, second),
            original_atoms,
            original_positions,
            original_cartpos,
        ):
            assert atom.num == 1
            assert slab.atlist.get(1) is atom
            assert atom.slab is slab
            assert_allclose(atom.pos, pos, atol=GEOMETRY_ATOL, rtol=0)
            assert_allclose(atom.cartpos, cartpos, atol=GEOMETRY_ATOL, rtol=0)
        assert all(atom.slab is merged for atom in merged)
        assert all(
            atom is not original
            for atom in merged
            for original in original_atoms
        )


def test_merge_cli_preserves_geometry(make_simple_slab, tmp_path):
    """The CLI must write a valid mixed-element POSCAR."""
    silver = make_simple_slab('Ag', [(0.2, 0.3, 0.2)])
    oxygen = make_simple_slab('O', [(0.7, 0.3, 0.8)])
    silver_file = tmp_path / 'POSCAR_Ag'
    oxygen_file = tmp_path / 'POSCAR_O'
    output_file = tmp_path / 'POSCAR_merged'
    poscar.write(silver, filename=silver_file)
    poscar.write(oxygen, filename=oxygen_file)

    exit_code = MergePoscarsCLI()(
        [
            str(silver_file),
            str(oxygen_file),
            '-o',
            str(output_file),
        ]
    )

    assert exit_code == 0
    merged = poscar.read(output_file)
    assert merged.n_per_elem == {'Ag': 1, 'O': 1}
    coordinates = {atom.el: merged.ucell @ atom.pos for atom in merged}
    assert_allclose(
        coordinates['Ag'], (0.4, 0.6, 2), atol=GEOMETRY_ATOL, rtol=0
    )
    assert_allclose(
        coordinates['O'], (1.4, 0.6, 8), atol=GEOMETRY_ATOL, rtol=0
    )
