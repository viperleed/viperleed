"""Tests for the viperleed poscar vasp_relax utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

from pytest_cases import parametrize

from viperleed.calc.files import poscar
from viperleed.utilities.poscar.vasp_relax import (
    MIN_VACUUM_GAP,
    PrepareForVASPRelaxCLI,
)

from .helpers import assert_allclose, with_bulk_properties

_with_directions = parametrize(
    'args,relaxed',
    (([], 'F F T'), (['--all_directions'], 'T T T')),
    ids=('c-only', 'all-directions'),
)


class TestVASPRelaxCLI:
    """Tests for the command-line interface of vasp_relax."""

    @staticmethod
    def check_output(input_file, output_file, expected_flags):
        """Check the flags, and that the structure is the same."""
        original = poscar.read(input_file)
        written = poscar.read(output_file)
        assert written.n_per_elem == original.n_per_elem
        assert_allclose(written.ucell, original.ucell)
        assert_allclose(
            [atom.pos for atom in written], [atom.pos for atom in original]
        )
        # The reader ignores the flags
        lines = output_file.read_text(encoding='utf-8').splitlines()
        assert lines[7] == 'Selective dynamics'
        assert lines[8].startswith('Direct')
        flags = [' '.join(line.split()[3:6]) for line in lines[9:]]
        assert flags == expected_flags

    @_with_directions
    def test_cutoff(self, args, relaxed, write_poscar, run_cli):
        """Fix atoms at or below the cutoff, also outside the cell."""
        # The c vector is tilted: only the fractional coordinate along c
        # decides whether an atom is fixed.
        atoms = {
            'Ag': [
                (0.1, 0.1, -0.02),  # Below the unit cell
                (0.2, 0.2, 0.5),  # At the cutoff
                (0.3, 0.3, 1.02),  # Above the unit cell
            ],
            'O': [(0.4, 0.4, 0.75)],
        }
        input_file = write_poscar(atoms, (1, 0, 10))
        output_file = run_cli(
            PrepareForVASPRelaxCLI, 0.5, *args, '-i', input_file
        )
        expected_flags = ['F F F', 'F F F', relaxed, relaxed]
        self.check_output(input_file, output_file, expected_flags)

    @_with_directions
    @with_bulk_properties
    def test_existing_poscar(
        self, test_case, args, relaxed, poscars_path, run_cli
    ):  # pylint: disable=too-many-arguments
        """Fix the bulk atoms of a slab read from file."""
        *_, info = test_case
        input_file = poscars_path / info.poscar.name
        above_c = info.bulk_properties.bulk_like_below
        output_file = run_cli(
            PrepareForVASPRelaxCLI, above_c, *args, '-i', input_file
        )
        expected_flags = [
            'F F F' if atom.pos[2] <= above_c else relaxed
            for atom in poscar.read(input_file)
        ]
        assert set(expected_flags) == {'F F F', relaxed}
        self.check_output(input_file, output_file, expected_flags)

    @parametrize(
        'above_c,message',
        (
            *((value, 'Must be between zero and one')
              for value in ('0', '1', '-0.1', '1.5', 'nan', 'inf')),
            ('abc', 'Must be a floating-point value'),
        ),
    )
    def test_invalid_above_c(
        self, above_c, message, poscars_path, check_cli_error
    ):
        """Reject cutoffs that are not between zero and one."""
        input_file = poscars_path / 'POSCAR_Ag(100)'
        check_cli_error(
            PrepareForVASPRelaxCLI, message, above_c, '-i', input_file
        )

    @parametrize(
        'vacuum,warns',
        ((MIN_VACUUM_GAP - 2.5, True), (MIN_VACUUM_GAP + 0.5, False)),
        ids=('thin', 'enough'),
    )
    def test_vacuum_warning(
        self, vacuum, warns, write_poscar, run_cli, caplog
    ):  # pylint: disable=too-many-arguments
        """Warn only if the vacuum gap is below MIN_VACUUM_GAP."""
        height = 5 + vacuum  # The atoms span 5 A along z
        atoms = {'Ag': [(0, 0, 0), (0.5, 0.5, 5 / height)]}
        input_file = write_poscar(atoms, (0, 0, height))
        run_cli(PrepareForVASPRelaxCLI, 0.1, '-i', input_file)
        assert (f'is {vacuum:.2f}A, i.e., less than' in caplog.text) == warns
