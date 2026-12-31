"""Tests for the viperleed poscar reorder_elements utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-22'
__license__ = 'GPLv3+'

from pytest_cases import fixture, parametrize

from viperleed.calc.files import poscar
from viperleed.utilities.poscar.reorder_elements import ReorderElementsCLI

from .helpers import assert_allclose, infoless


class TestReorderElementsCLI:
    """Tests for the command-line interface of reorder_elements."""

    # Three species whose atomic-number, alphabetical and file orders
    # all differ. Atoms of the same element are not sorted by z.
    atoms = {
        'Ti': [(0, 0, 0.4), (0.5, 0.5, 0.2)],
        'Sr': [(0.5, 0, 0.3), (0, 0.5, 0.1)],
        'O': [(0.5, 0.5, 0.45), (0, 0, 0.25), (0.5, 0, 0.35)],
    }

    @fixture(name='input_file')
    def fixture_input_file(self, write_poscar):
        """Return the path to a POSCAR with three species."""
        return write_poscar(self.atoms)

    @staticmethod
    def check_reordered(input_file, output_file, expected_elements):
        """Check that only the order of the elements has changed."""
        original = poscar.read(input_file)
        written = poscar.read(output_file)
        assert written.elements == tuple(expected_elements)
        assert written.n_per_elem == original.n_per_elem
        assert_allclose(written.ucell, original.ucell)
        for element in original.elements:
            # Also the atoms of one element must be in the same order
            assert_allclose(
                [atom.pos for atom in written if atom.el == element],
                [atom.pos for atom in original if atom.el == element],
            )

    @infoless
    def test_existing_poscar(self, test_slab, poscars_path, run_cli):
        """Reverse the order of the elements in a POSCAR file."""
        slab, *_, info = test_slab
        input_file = poscars_path / info.poscar.name
        expected = slab.elements[::-1]
        output_file = run_cli(
            ReorderElementsCLI, '-c', ','.join(expected), '-i', input_file
        )
        self.check_reordered(input_file, output_file, expected)

    @parametrize(
        'args,message',
        (
            (['-c', 'Sr,O'], 'Missing elements in custom order: Ti'),
            (['-c', ''], 'Missing elements in custom order: O,Sr,Ti'),
            (['-c', ','], 'Missing elements in custom order: O,Sr,Ti'),
            (['-c', 'O,Sr,Ti,O'], 'Repeated elements in custom order: O'),
            (['-d', '-a'], 'not allowed with argument -d'),
            (['-a', '-c', 'O,Sr,Ti'], 'not allowed with argument -a'),
            (['--ascending', '-d'], 'not allowed with argument --ascending'),
        ),
    )
    def test_invalid_arguments(
        self, args, message, input_file, check_cli_error
    ):
        """Reject incomplete custom orders, and more than one order."""
        check_cli_error(ReorderElementsCLI, message, *args, '-i', input_file)

    @parametrize(
        'args,expected',
        (
            ([], ['O', 'Ti', 'Sr']),
            (['--ascending'], ['O', 'Ti', 'Sr']),
            (['-d'], ['Sr', 'Ti', 'O']),
            (['-a'], ['O', 'Sr', 'Ti']),
            (['-c', 'Sr,O,Ti'], ['Sr', 'O', 'Ti']),
            (['--custom', ' sr , o,TI'], ['Sr', 'O', 'Ti']),  # Spaces, case
            (['-c', 'Fe,O,Sr,H,Ti'], ['O', 'Sr', 'Ti']),  # Extra elements
        ),
    )
    def test_order(self, args, expected, input_file, run_cli):
        """Sort the elements as requested."""
        output_file = run_cli(ReorderElementsCLI, *args, '-i', input_file)
        self.check_reordered(input_file, output_file, expected)

    def test_placeholder_alphabetical(self, poscars_path, run_cli):
        """Labels that are not elements can be sorted by name."""
        input_file = poscars_path / 'POSCAR_LSMO_001_A_site'
        output_file = run_cli(ReorderElementsCLI, '-a', '-i', input_file)
        self.check_reordered(input_file, output_file, ['A', 'Mn', 'O'])

    @parametrize(args=([], ['--ascending'], ['--descending']), ids=str)
    def test_placeholder_atomic_number(
        self, args, poscars_path, check_cli_error
    ):
        """Labels that are not elements have no atomic number."""
        input_file = poscars_path / 'POSCAR_LSMO_001_A_site'
        message = 'Use --alphabetical or --custom'
        check_cli_error(ReorderElementsCLI, message, *args, '-i', input_file)
