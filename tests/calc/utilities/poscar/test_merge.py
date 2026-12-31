"""Tests for the viperleed poscar merge utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

from copy import deepcopy

import numpy as np
import pytest
from pytest_cases import fixture, parametrize

from viperleed.calc.classes.slab import AtomsTooCloseError
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.delete_above import DeleteAboveCLI
from viperleed.utilities.poscar.delete_below import DeleteBelowCLI
from viperleed.utilities.poscar.merge import MergePoscarsCLI, merge_slabs

from .helpers import (
    assert_allclose,
    cartesian_positions,
    make_slab,
    with_bulk_properties,
)


def _split_bulk_and_surface(slab, info):
    """Return the parts of slab below and above the bulk cut."""
    cut = str(info.bulk_properties.bulk_like_below)
    return [
        cli.process_slab(slab, cli.parse_cli_args([cut]))
        for cli in (DeleteAboveCLI(), DeleteBelowCLI())
    ]


class TestMergePoscarsCLI:
    """Tests for the command-line interface of merge."""

    @fixture(name='write')
    def fixture_write(self, write_poscar):
        """Return a function that writes one-atom POSCAR files."""

        def _write(*atoms_and_heights):
            return [
                write_poscar({'Ag': [pos]}, (0, 0, height), name=f'POSCAR_{i}')
                for i, (pos, height) in enumerate(atoms_and_heights)
            ]

        return _write

    @parametrize(
        heights=((10, 10, 10.05), (10, 10.0008, 9.9995), (1000, 1000.005)),
        ids=('last-differs', 'only-later-pair-differs', 'absolute-tolerance'),
    )
    def test_all_cells_compared(self, heights, write, check_cli_error):
        """Every pair of cells must agree within the tolerance."""
        positions = ((0.2, 0.3, 0.2), (0.2, 0.3, 0.5), (0.2, 0.3, 0.8))
        files = write(*zip(positions, heights))
        check_cli_error(MergePoscarsCLI, 'same unit cell', *files)

    def test_collision(self, write, check_cli_error):
        """A collision gives an error message, and no output file."""
        # The atoms are 0.08 A apart: closer than the default 0.1 A
        files = write(((0.2, 0.3, 0.5), 10), ((0.24, 0.3, 0.5), 10))
        check_cli_error(MergePoscarsCLI, 'closer than 0.1 angstrom', *files)

    def test_eps_cell(self, write, run_cli):
        """Merge cells that differ by less than --eps-cell."""
        files = write(((0.2, 0.3, 0.2), 10), ((0.2, 0.3, 0.8), 10.05))
        output_file = run_cli(MergePoscarsCLI, *files, '--eps-cell', 0.1)
        merged = poscar.read(output_file)
        assert_allclose(merged.ucell, np.diag([2, 2, 10]))
        assert_allclose(
            cartesian_positions(merged), [(0.4, 0.6, 2), (0.4, 0.6, 8)]
        )

    def test_eps_collision(self, write, run_cli):
        """The same atoms can be merged with a smaller tolerance."""
        files = write(((0.2, 0.3, 0.5), 10), ((0.24, 0.3, 0.5), 10))
        output_file = run_cli(MergePoscarsCLI, *files, '--eps-collision', 0.05)
        assert poscar.read(output_file).n_atoms == 2


class TestMergeSlabs:
    """Tests for the merge_slabs function."""

    @parametrize(
        positions=(
            (((0.2, 0.3, 0.2),), ((0.7, 0.3, 0.8),), ((0.7, 0.3, 0.8),)),
            (((0.2, 0.3, 0.2), (0.21, 0.3, 0.2)), ((0.7, 0.3, 0.8),)),
            # Bottom atoms coincide, top ones are at different heights
            (
                ((0.2, 0.3, 0.2), (0.2, 0.3, 0.4)),
                ((0.2, 0.3, 0.2), (0.7, 0.3, 0.8)),
            ),
            (((0.99, 0.99, 0.5),), ((0.01, 0.01, 0.5),)),
        ),
        ids=('later-slabs', 'one-slab', 'different-depths', 'periodic'),
    )
    def test_collision(self, positions):
        """Detect atoms that are less than 0.06 A apart."""
        slabs = [make_slab({'Ag': pos}) for pos in positions]
        with pytest.raises(AtomsTooCloseError):
            merge_slabs(slabs, eps=0.06)

    def test_collision_check_disabled(self):
        """Allow coincident atoms if collision checking is disabled."""
        first = make_slab({'Ag': [(0.2, 0.3, 0.2)]})
        second = make_slab({'O': [(0.2, 0.3, 0.2)]})

        merged = merge_slabs([first, second], check_collisions=False)

        assert merged.n_per_elem == {'Ag': 1, 'O': 1}
        assert {atom.num for atom in merged} == {1, 2}

    def test_collision_in_output_cell(self):
        """Check positions in the cell that the merged slab will use."""
        first = make_slab({'Ag': [(0.2, 0.3, 0.5)]})
        second = make_slab({'Ag': [(0.2, 0.3, 0.5)]}, (0, 0, 10.001))

        # The input cells may differ slightly, but the merged cell will
        # have both atoms at exactly the same fractional coordinates.
        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second], eps=0.0001)

    def test_collision_tolerance_boundary(self):
        """A pair exactly at the tolerance is a collision."""
        first = make_slab({'Ag': [(0, 0.3, 0.5)]})
        second = make_slab({'Ag': [(0.0625, 0.3, 0.5)]})

        assert merge_slabs([first, second], eps=0.124).n_atoms == 2
        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second], eps=0.125)

    def test_derived_information_discarded(self, ag100):
        """The merged slab must not retain invalid layers or sites."""
        slab, _, info = ag100
        bulk, surface = _split_bulk_and_surface(slab, info)
        assert bulk.layers and bulk.sitelist
        assert surface.layers and surface.sitelist
        merged = merge_slabs([bulk, surface])
        assert not merged.layers
        assert not merged.sublayers
        assert not merged.sitelist
        assert merged.bulkslab is None
        assert all(atom.layer is None and atom.site is None for atom in merged)

    @with_bulk_properties
    def test_existing_poscar(self, test_case):
        """Put the bulk and the surface of a slab back together."""
        slab, _, info = test_case
        # Merging should not change the order of elements, also if the
        # atoms are not sorted by element
        slab.sort_by_z(bottom_to_top=False)
        bulk, surface = _split_bulk_and_surface(slab, info)
        merged = merge_slabs([surface, bulk])
        slab.sort_by_element()
        assert merged.elements == slab.elements
        assert merged.n_per_elem == slab.n_per_elem
        assert [atom.el for atom in merged] == [atom.el for atom in slab]
        assert_allclose(merged.ucell, slab.ucell)
        assert_allclose(cartesian_positions(merged), cartesian_positions(slab))

    def test_inputs_unchanged(self):
        """Changing the merged slab does not affect the input ones."""
        slabs = [
            make_slab({'Ag': [position]})
            for position in ((0.2, 0.3, 0.2), (0.7, 0.3, 0.8))
        ]
        copies = deepcopy(slabs)
        merged = merge_slabs(slabs, eps=0.1)
        for atom in merged:
            assert atom.slab is merged
            atom.pos += 0.1
        for slab, original in zip(slabs, copies):
            atom, original_atom = slab.atlist[0], original.atlist[0]
            assert atom.num == original_atom.num
            assert atom.slab is slab
            assert_allclose(atom.pos, original_atom.pos)
            assert_allclose(atom.cartpos, original_atom.cartpos)

    @parametrize(eps=(float('nan'), float('inf'), 0, -0.1))
    def test_invalid_collision_tolerance(self, eps):
        """Image search requires a positive, finite tolerance."""
        slab = make_slab({'Ag': [(0.2, 0.3, 0.2)]})
        with pytest.raises(ValueError, match='positive and finite'):
            merge_slabs([slab, slab], eps=eps)

    def test_no_out_of_plane_periodicity(self):
        """The two sides of the surface cell must remain distinct."""
        first = make_slab({'Ag': [(0.2, 0.3, 0.01)]})
        second = make_slab({'Ag': [(0.2, 0.3, 0.99)]})

        merged = merge_slabs([first, second], eps=0.3)

        assert merged.n_per_elem == {'Ag': 2}
        # Heights are relative to the topmost atom of both slabs
        assert_allclose(merged.topat_ori_z, 9.9)
        assert_allclose([atom.cartpos[2] for atom in merged], [9.8, 0])

    def test_periodic_collision_in_skew_cell(self):
        """The closest periodic image may lie beyond adjacent cells."""
        # A non-reduced basis: the second atom is at +0.5b relative
        # to the first. Its image shifted by -2a is only ~0.255 A away.
        first = make_slab({'Ag': [(0.2, 0.2, 0.5)]}, b_vector=(8.1, 0.5, 0))
        second = make_slab({'Ag': [(0.2, 0.7, 0.5)]}, b_vector=(8.1, 0.5, 0))

        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second], eps=0.3)
