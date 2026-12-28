"""Tests for the viperleed poscar merge utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

import numpy as np
from numpy.testing import assert_allclose
import pytest
from pytest_cases import fixture, parametrize, parametrize_with_cases

from tests.calc.poscar_slabs import CasePOSCARSlabs
from tests.calc.tags import CaseTag as Tag
from tests.helpers import POSCAR_PATH
from viperleed.calc.classes.slab import AtomsTooCloseError
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.delete_above import DeleteAboveCLI
from viperleed.utilities.poscar.delete_below import DeleteBelowCLI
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
        # The returned Slab also needs a consistent surface-relative
        # Cartesian origin, as used internally by ViPErLEED.
        assert_allclose(merged.topat_ori_z, 8, atol=GEOMETRY_ATOL, rtol=0)
        assert_allclose(
            sorted(atom.cartpos[2] for atom in merged),
            [0, 6],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )

    def test_collision_at_different_depths(self, make_simple_slab):
        """Coincident atoms may have different slab-relative depths."""
        low = make_simple_slab('Ag', [(0.2, 0.3, 0.2), (0.2, 0.3, 0.4)])
        high = make_simple_slab('Ag', [(0.2, 0.3, 0.2), (0.7, 0.3, 0.8)])

        # The bottom atoms coincide at (0.4, 0.6, 2) A, although the
        # top atoms are at different heights and in-plane positions.
        with pytest.raises(AtomsTooCloseError):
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
        assert all(
            not np.shares_memory(atom.pos, original.pos)
            for atom in merged
            for original in original_atoms
        )

    def test_merge_can_disable_collision_check(self, make_simple_slab):
        """Allow coincident atoms if collision checking is disabled."""
        first = make_simple_slab('Ag', [(0.2, 0.3, 0.2)])
        second = make_simple_slab('Ag', [(0.2, 0.3, 0.2)])

        merged = merge_slabs([first, second], check_collisions=False)

        assert merged.n_per_elem == {'Ag': 2}
        assert {atom.num for atom in merged} == {1, 2}

    def test_collision_in_output_cell(self, make_simple_slab):
        """Check positions in the cell that the merged slab will use."""
        first = make_simple_slab('Ag', [(0.2, 0.3, 0.5)])
        second = make_simple_slab('Ag', [(0.2, 0.3, 0.5)], (0, 0, 10.001))

        # The input cells may differ slightly, but the merged cell will
        # have both atoms at exactly the same fractional coordinates.
        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second], eps=0.0001)

    def test_collision_between_later_slabs(self, make_simple_slab):
        """Check collisions between every pair of input slabs."""
        first = make_simple_slab('Ag', [(0.2, 0.3, 0.2)])
        second = make_simple_slab('O', [(0.7, 0.3, 0.8)])
        third = make_simple_slab('Ag', [(0.7, 0.3, 0.8)])

        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second, third], eps=0.1)

    @parametrize(
        'first_pos,second_pos',
        [
            ((0.99, 0.3, 0.5), (0.01, 0.3, 0.5)),
            ((0.3, 0.99, 0.5), (0.3, 0.01, 0.5)),
            ((0.99, 0.99, 0.5), (0.01, 0.01, 0.5)),
            ((-0.01, 0.3, 0.5), (0.99, 0.3, 0.5)),
        ],
        ids=('a-edge', 'b-edge', 'corner', 'outside-cell'),
    )
    def test_in_plane_periodic_collision(
        self, make_simple_slab, first_pos, second_pos
    ):
        """Atoms can overlap through an edge or corner of the cell."""
        first = make_simple_slab('Ag', [first_pos])
        second = make_simple_slab('Ag', [second_pos])

        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second], eps=0.06)

    def test_periodic_collision_in_skew_cell(self, make_simple_slab):
        """The closest periodic image may lie beyond adjacent cells."""
        # A non-reduced basis: the second atom is at +0.5b relative
        # to the first. Its image shifted by -2a is only ~0.255 A away.
        first = make_simple_slab(
            'Ag', [(0.2, 0.2, 0.5)], b_vector=(8.1, 0.5, 0)
        )
        second = make_simple_slab(
            'Ag', [(0.2, 0.7, 0.5)], b_vector=(8.1, 0.5, 0)
        )

        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second], eps=0.3)

    def test_no_out_of_plane_periodicity(self, make_simple_slab):
        """The two sides of the surface cell must remain distinct."""
        first = make_simple_slab('Ag', [(0.2, 0.3, 0.01)])
        second = make_simple_slab('Ag', [(0.2, 0.3, 0.99)])

        merged = merge_slabs([first, second], eps=0.3)

        assert merged.n_per_elem == {'Ag': 2}

    def test_collision_tolerance_boundary(self, make_simple_slab):
        """A pair exactly at the tolerance is a collision."""
        first = make_simple_slab('Ag', [(0, 0.3, 0.5)])
        second = make_simple_slab('Ag', [(0.0625, 0.3, 0.5)])

        assert merge_slabs([first, second], eps=0.124).n_atoms == 2
        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second], eps=0.125)

    def test_collision_within_one_slab(self, make_simple_slab):
        """Also atoms of the same input slab must not be too close."""
        first = make_simple_slab('Ag', [(0.2, 0.3, 0.2), (0.21, 0.3, 0.2)])
        second = make_simple_slab('Ag', [(0.7, 0.3, 0.8)])

        with pytest.raises(AtomsTooCloseError):
            merge_slabs([first, second], eps=0.1)

    @parametrize(eps=(float('nan'), float('inf'), 0, -0.1))
    def test_invalid_collision_tolerance(self, make_simple_slab, eps):
        """Image search requires a positive, finite tolerance."""
        first = make_simple_slab('Ag', [(0.2, 0.3, 0.2)])
        second = make_simple_slab('Ag', [(0.7, 0.3, 0.8)])

        with pytest.raises(ValueError, match='positive and finite'):
            merge_slabs([first, second], eps=eps)


def test_merge_discards_derived_structure_information(ag100):
    """The merged slab must not retain now-invalid layers or sites."""
    slab, _, info = ag100
    cut = str(info.bulk_properties.bulk_like_below)
    above_cli = DeleteAboveCLI()
    below_cli = DeleteBelowCLI()
    bulk = above_cli.process_slab(slab, above_cli.parse_cli_args([cut]))
    surface = below_cli.process_slab(slab, below_cli.parse_cli_args([cut]))

    merged = merge_slabs([bulk, surface])

    assert bulk.layers
    assert surface.layers
    assert bulk.sitelist
    assert surface.sitelist
    assert merged.n_per_elem == slab.n_per_elem
    assert not merged.layers
    assert not merged.sublayers
    assert not merged.sitelist
    assert merged.bulkslab is None
    assert all(atom.layer is None and atom.site is None for atom in merged)


@parametrize_with_cases(
    'test_case', cases=CasePOSCARSlabs.case_poscar_tio2_small
)
def test_merge_keeps_declared_element_order(test_case):
    """Keep the input element order for z-sorted mixed-element slabs."""
    slab, _, info = test_case
    expected_elements = slab.elements
    slab.sort_by_z(bottom_to_top=False)
    cut = str(info.bulk_properties.bulk_like_below)
    above_cli = DeleteAboveCLI()
    below_cli = DeleteBelowCLI()
    bulk = above_cli.process_slab(slab, above_cli.parse_cli_args([cut]))
    surface = below_cli.process_slab(slab, below_cli.parse_cli_args([cut]))

    merged = merge_slabs([surface, bulk])

    assert merged.elements == expected_elements
    assert merged.n_per_elem == slab.n_per_elem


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


@parametrize_with_cases(
    'test_case', cases=CasePOSCARSlabs, has_tag=Tag.BULK_PROPERTIES
)
def test_merge_existing_poscar(test_case, tmp_path):
    """Reassemble the bulk and surface parts of reference slabs."""
    _, _, info = test_case
    original = poscar.read(POSCAR_PATH / info.poscar.name)
    bulk_cut = info.bulk_properties.bulk_like_below
    # Cut between atoms, even if an atom lies exactly at the supplied
    # position. DeleteAbove and DeleteBelow then give disjoint slabs.
    top_bulk = max(atom.pos[2] for atom in original if atom.pos[2] <= bulk_cut)
    bottom_surface = min(
        atom.pos[2] for atom in original if atom.pos[2] > bulk_cut
    )
    cut = str((top_bulk + bottom_surface) / 2)
    source_file = POSCAR_PATH / info.poscar.name
    bulk_file = tmp_path / 'POSCAR_bulk_part'
    surface_file = tmp_path / 'POSCAR_surface_part'
    merged_file = tmp_path / 'POSCAR_merged'
    assert (
        DeleteAboveCLI()([cut, '-i', str(source_file), '-o', str(bulk_file)])
        == 0
    )
    assert (
        DeleteBelowCLI()(
            [cut, '-i', str(source_file), '-o', str(surface_file)]
        )
        == 0
    )

    assert (
        MergePoscarsCLI()(
            [str(bulk_file), str(surface_file), '-o', str(merged_file)]
        )
        == 0
    )

    merged = poscar.read(merged_file)
    assert merged.n_per_elem == original.n_per_elem
    assert merged.n_atoms == info.poscar.n_atoms
    assert_allclose(merged.ucell, original.ucell, atol=GEOMETRY_ATOL, rtol=0)
    for element in original.elements:
        original_positions = sorted(
            tuple(atom.pos) for atom in original if atom.el == element
        )
        merged_positions = sorted(
            tuple(atom.pos) for atom in merged if atom.el == element
        )
        assert_allclose(
            np.asarray(merged_positions) @ merged.ucell.T,
            np.asarray(original_positions) @ original.ucell.T,
            atol=GEOMETRY_ATOL,
            rtol=0,
        )


def test_merge_cli_rejects_cell_outside_absolute_tolerance(
    make_simple_slab, tmp_path
):
    """A large cell must not gain an extra relative cell tolerance."""
    first = make_simple_slab('Ag', [(0.2, 0.3, 0.2)], (0, 0, 1000))
    second = make_simple_slab('Ag', [(0.7, 0.3, 0.8)], (0, 0, 1000.005))
    first_file = tmp_path / 'POSCAR_first'
    second_file = tmp_path / 'POSCAR_second'
    poscar.write(first, filename=first_file)
    poscar.write(second, filename=second_file)

    with pytest.raises(SystemExit) as exc:
        MergePoscarsCLI()(
            [str(first_file), str(second_file), '--eps-cell', '0.001']
        )
    assert exc.value.code == 2


class TestMergeCLIOptions:
    """Check the tolerances given on the command line."""

    @fixture(name='write')
    def fixture_write(self, make_simple_slab, tmp_path):
        """Return a function that writes one-atom POSCAR files."""

        def _write(*atoms_and_heights):
            files = []
            for i, (pos, height) in enumerate(atoms_and_heights):
                slab = make_simple_slab('Ag', [pos], (0, 0, height))
                files.append(str(tmp_path / f'POSCAR_{i}'))
                poscar.write(slab, filename=files[-1])
            return files

        return _write

    def _run_error(self, args, output_file, capsys):
        """Run merge expecting a usage error; return its message."""
        with pytest.raises(SystemExit) as exc:
            MergePoscarsCLI()([*args, '-o', str(output_file)])
        assert exc.value.code == 2
        assert not output_file.exists()
        return capsys.readouterr().err

    def test_collision(self, write, tmp_path, capsys):
        """A collision gives an error message, and no output file."""
        # The atoms are 0.08 A apart: closer than the default 0.1 A
        files = write(((0.2, 0.3, 0.5), 10), ((0.24, 0.3, 0.5), 10))
        error = self._run_error(files, tmp_path / 'POSCAR_merged', capsys)
        assert 'closer than 0.1 angstrom' in error

    def test_eps_collision(self, write, tmp_path):
        """The same atoms can be merged with a smaller tolerance."""
        files = write(((0.2, 0.3, 0.5), 10), ((0.24, 0.3, 0.5), 10))
        output_file = tmp_path / 'POSCAR_merged'
        args = [*files, '--eps-collision', '0.05', '-o', str(output_file)]
        assert MergePoscarsCLI()(args) == 0
        assert poscar.read(output_file).n_atoms == 2

    def test_eps_cell(self, write, tmp_path):
        """Merge cells that differ by less than --eps-cell."""
        files = write(((0.2, 0.3, 0.2), 10), ((0.2, 0.3, 0.8), 10.05))
        output_file = tmp_path / 'POSCAR_merged'
        args = [*files, '--eps-cell', '0.1', '-o', str(output_file)]
        assert MergePoscarsCLI()(args) == 0
        assert_allclose(
            poscar.read(output_file).ucell,
            np.diag([2, 2, 10]),
            atol=GEOMETRY_ATOL,
            rtol=0,
        )

    @parametrize(
        heights=((10, 10, 10.05), (10, 10.0008, 9.9995)),
        ids=('last-differs', 'only-later-pair-differs'),
    )
    def test_all_cells_compared(self, heights, write, tmp_path, capsys):
        """Every pair of cells must agree within the tolerance."""
        positions = ((0.2, 0.3, 0.2), (0.2, 0.3, 0.5), (0.2, 0.3, 0.8))
        files = write(*zip(positions, heights))
        error = self._run_error(files, tmp_path / 'POSCAR_merged', capsys)
        assert 'same unit cell' in error
