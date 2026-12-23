"""Tests for the viperleed poscar vasp_relax utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

from dataclasses import dataclass
import logging

import numpy as np
from numpy.testing import assert_allclose
import pytest
from pytest_cases import parametrize, parametrize_with_cases

from tests.calc.poscar_slabs import CasePOSCARSlabs
from tests.calc.tags import CaseTag as Tag
from tests.helpers import POSCAR_PATH
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.vasp_relax import (
    MIN_VACUUM_GAP,
    PrepareForVASPRelaxCLI,
)

from . import GEOMETRY_ATOL

_MODULE = 'viperleed.utilities.poscar.vasp_relax'


@dataclass
class _ParsedPOSCAR:
    """Contents of a POSCAR, parsed independently of viperleed."""

    cell: np.ndarray  # Cartesian cell, one vector per row
    elements: list
    counts: list
    selective_dynamics: bool
    positions: np.ndarray  # Fractional, one atom per row
    flags: list  # Three-character strings, e.g., 'FFT'

    @property
    def species(self):
        """Return the chemical species of each atom, in file order."""
        return [
            el for el, n in zip(self.elements, self.counts) for _ in range(n)
        ]


def _parse_poscar(text):
    """Return a _ParsedPOSCAR for VASP-5 `text` with a single scale.

    This follows https://www.vasp.at/wiki/POSCAR. Per-atom
    flags are parsed only if selective dynamics is enabled.
    Extra columns (e.g., ViPErLEED annotations) are ignored.
    """
    lines = text.splitlines()
    scale = float(lines[1].split()[0])
    assert scale > 0, 'Volume and per-axis scaling are not handled here'
    cell = scale * np.array(
        [[float(v) for v in lines[i].split()[:3]] for i in (2, 3, 4)]
    )
    elements = lines[5].split()
    counts = [int(n) for n in lines[6].split()]
    selective_dynamics = lines[7].strip()[:1] in 'sS'
    mode_line = lines[8] if selective_dynamics else lines[7]
    first_atom = 9 if selective_dynamics else 8
    assert mode_line.strip()[:1] not in 'cCkK', 'Expected Direct'
    atom_lines = lines[first_atom : first_atom + sum(counts)]
    assert len(atom_lines) == sum(counts)
    positions = np.array(
        [[float(v) for v in line.split()[:3]] for line in atom_lines]
    )
    flags = []
    if selective_dynamics:
        for line in atom_lines:
            atom_flags = line.split()[3:6]
            assert all(flag in ('T', 'F') for flag in atom_flags), line
            flags.append(''.join(atom_flags))
    return _ParsedPOSCAR(
        cell, elements, counts, selective_dynamics, positions, flags
    )


def _run_cli(args, output_file):
    """Run vasp_relax, writing to `output_file`; return its contents."""
    assert PrepareForVASPRelaxCLI()([*args, '-o', str(output_file)]) == 0
    return output_file.read_text(encoding='utf-8')


def _expected_flags(positions, above_c, all_directions):
    """Return the flags expected for each fractional position."""
    relaxed = 'TTT' if all_directions else 'FFT'
    return ['FFF' if pos[2] <= above_c else relaxed for pos in positions]


def _write_manufactured(path, positions, c_vector=(1, 0, 10)):
    """Write a two-species POSCAR with a tilted c vector to `path`."""
    c_line = ' '.join(str(v) for v in c_vector)
    path.write_text(
        'Manufactured slab\n1.0\n2 0 0\n0 2 0\n'
        f'{c_line}\n'
        f'Ag O\n{len(positions) - 1} 1\nDirect\n'
        + ''.join(' '.join(str(v) for v in pos) + '\n' for pos in positions),
        encoding='utf-8',
    )


@parametrize_with_cases(
    'test_case', cases=CasePOSCARSlabs, has_tag=Tag.BULK_PROPERTIES
)
@parametrize(all_directions=(False, True), ids=('c-only', 'all-directions'))
def test_reference_poscar(test_case, all_directions, tmp_path):
    """Flag atoms above the bulk cut; keep the structure unchanged."""
    _, _, info = test_case
    input_file = POSCAR_PATH / info.poscar.name
    above_c = info.bulk_properties.bulk_like_below
    original = _parse_poscar(input_file.read_text(encoding='utf-8'))
    args = [str(above_c), '-i', str(input_file)]
    if all_directions:
        args.append('--all_directions')

    written = _parse_poscar(_run_cli(args, tmp_path / 'POSCAR_vasp'))

    assert written.selective_dynamics
    assert written.elements == original.elements
    assert written.counts == original.counts
    assert sum(written.counts) == info.poscar.n_atoms
    assert_allclose(written.cell, original.cell, atol=GEOMETRY_ATOL, rtol=0)
    # The reference files list each species contiguously, so the
    # output must keep the atom order, pairing positions and flags.
    assert_allclose(
        written.positions, original.positions, atol=GEOMETRY_ATOL, rtol=0
    )
    assert written.flags == _expected_flags(
        original.positions, above_c, all_directions
    )
    # Both fixed and relaxed atoms are present for a bulk cut.
    assert 'FFF' in written.flags
    assert len(set(written.flags)) == 2


@parametrize_with_cases(
    'test_case', cases=CasePOSCARSlabs, has_tag=Tag.BULK_PROPERTIES
)
def test_output_readable_by_viperleed(test_case, tmp_path):
    """The VASP POSCAR must read back with the original geometry."""
    _, _, info = test_case
    input_file = POSCAR_PATH / info.poscar.name
    output_file = tmp_path / 'POSCAR_vasp'
    _run_cli(['0.5', '-i', str(input_file)], output_file)

    original = poscar.read(input_file)
    written = poscar.read(output_file)

    assert written.n_per_elem == original.n_per_elem
    assert_allclose(written.ucell, original.ucell, atol=GEOMETRY_ATOL, rtol=0)
    for element in original.elements:
        assert_allclose(
            [atom.pos for atom in written if atom.el == element],
            [atom.pos for atom in original if atom.el == element],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )


@parametrize(all_directions=(False, True), ids=('c-only', 'all-directions'))
def test_cutoff_and_unwrapped_positions(all_directions, tmp_path):
    """Fix atoms at or below the cutoff, also outside [0, 1)."""
    # The c vector is tilted: VASP flags refer to the lattice vectors,
    # so only the c fraction decides whether an atom is fixed.
    positions = [
        (0.1, 0.1, -0.02),  # Below the cell bottom: fixed
        (0.2, 0.2, 0.5),  # Exactly at the cutoff: fixed
        (0.3, 0.3, 1.02),  # Above the cell top: relaxed
        (0.4, 0.4, 0.75),  # The O atom, above the cutoff: relaxed
    ]
    input_file = tmp_path / 'POSCAR_input'
    _write_manufactured(input_file, positions)
    args = ['0.5', '-i', str(input_file)]
    if all_directions:
        args.append('--all_directions')

    written = _parse_poscar(_run_cli(args, tmp_path / 'POSCAR_vasp'))

    relaxed = 'TTT' if all_directions else 'FFT'
    assert written.species == ['Ag', 'Ag', 'Ag', 'O']
    assert written.flags == ['FFF', 'FFF', relaxed, relaxed]
    assert_allclose(written.positions, positions, atol=GEOMETRY_ATOL, rtol=0)
    assert_allclose(
        written.cell,
        [(2, 0, 0), (0, 2, 0), (1, 0, 10)],
        atol=GEOMETRY_ATOL,
        rtol=0,
    )


@parametrize(
    'c_height,warns',
    [(MIN_VACUUM_GAP + 2.5, True), (MIN_VACUUM_GAP + 5.5, False)],
    ids=('thin-vacuum', 'enough-vacuum'),
)
def test_vacuum_warning(c_height, warns, tmp_path, caplog):
    """Warn only if the vacuum gap is below MIN_VACUUM_GAP."""
    # The atoms span 5 A along z, so the gap is c_height - 5 A.
    positions = [(0, 0, 0), (0.5, 0.5, 5 / c_height)]
    input_file = tmp_path / 'POSCAR_input'
    _write_manufactured(input_file, positions, c_vector=(0, 0, c_height))
    caplog.set_level(logging.WARNING, logger=_MODULE)

    _run_cli(['0.1', '-i', str(input_file)], tmp_path / 'POSCAR_vasp')

    warnings = [
        record
        for record in caplog.records
        if record.name == _MODULE
        and record.levelno == logging.WARNING
        and 'Vacuum gap' in record.getMessage()
    ]
    assert bool(warnings) == warns
    if warns:
        assert f'{c_height - 5:.2f}A' in warnings[0].getMessage()


@parametrize(above_c=('0', '1', '-0.1', '1.5', 'nan', 'inf', 'abc'))
def test_invalid_above_c(above_c, tmp_path):
    """Reject cutoffs outside (0, 1) without writing output."""
    output_file = tmp_path / 'POSCAR_vasp'
    with pytest.raises(SystemExit) as exc:
        PrepareForVASPRelaxCLI()(
            [
                above_c,
                '-i',
                str(POSCAR_PATH / 'POSCAR_Ag(100)'),
                '-o',
                str(output_file),
            ]
        )
    assert exc.value.code == 2
    assert not output_file.exists()
