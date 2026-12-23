"""Tests for the viperleed poscar reorder_elements utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-22'
__license__ = 'GPLv3+'

import numpy as np
from numpy.testing import assert_allclose
import pytest
from pytest_cases import parametrize, parametrize_with_cases

from tests.calc.poscar_slabs import CasePOSCARSlabs
from tests.calc.tags import CaseTag as Tag
from tests.helpers import POSCAR_PATH
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.reorder_elements import ReorderElementsCLI

from . import GEOMETRY_ATOL

# Atomic numbers of the chemical elements in the test POSCARs,
# independent of viperleed's periodic table. Labels that are not
# listed (e.g., 'A' and 'Me') are placeholders for ELEMENT_MIX.
_ATOMIC_NUMBERS = {
    'H': 1,
    'C': 6,
    'O': 8,
    'Mg': 12,
    'Al': 13,
    'Si': 14,
    'Ti': 22,
    'Mn': 25,
    'Fe': 26,
    'Ni': 28,
    'Cu': 29,
    'Sr': 38,
    'Ru': 44,
    'Ag': 47,
    'In': 49,
    'Sb': 51,
    'Te': 52,
    'Ir': 77,
}

_FLAGS = {
    'ascending': [],
    'descending': ['--descending'],
    'alphabetical': ['--alphabetical'],
}


def _expected_order(labels, mode):
    """Return the order of `labels` that `mode` should produce."""
    if mode == 'ascending':
        return sorted(labels, key=_ATOMIC_NUMBERS.__getitem__)
    if mode == 'descending':
        return sorted(labels, key=_ATOMIC_NUMBERS.__getitem__, reverse=True)
    if mode == 'alphabetical':
        return sorted(labels, key=str.lower)
    raise ValueError(mode)


def _run_cli(args, output_file):
    """Run reorder_elements, writing to `output_file`."""
    assert ReorderElementsCLI()([*args, '-o', str(output_file)]) == 0


def _run_cli_error(args, output_file):
    """Run reorder_elements expecting a usage error and no output."""
    with pytest.raises(SystemExit) as exc:
        ReorderElementsCLI()([*args, '-o', str(output_file)])
    assert exc.value.code == 2
    assert not output_file.exists()


def _written_blocks(output_file):
    """Return the element and count lines of a written POSCAR."""
    lines = output_file.read_text(encoding='utf-8').splitlines()
    return lines[5].split(), [int(n) for n in lines[6].split()]


def _positions_per_element(slab):
    """Return the fractional positions of each element, in order."""
    return {
        el: np.array([atom.pos for atom in slab if atom.el == el])
        for el in slab.elements
    }


def _assert_same_atoms(written, original):
    """Check that each element block has the same atoms, in order."""
    assert_allclose(written.ucell, original.ucell, atol=GEOMETRY_ATOL, rtol=0)
    assert dict(written.n_per_elem) == dict(original.n_per_elem)
    written_pos = _positions_per_element(written)
    for element, positions in _positions_per_element(original).items():
        assert_allclose(
            written_pos[element],
            positions,
            atol=GEOMETRY_ATOL,
            rtol=0,
            err_msg=f'Atoms of {element} differ',
        )


@parametrize_with_cases(
    'test_case', cases=CasePOSCARSlabs, has_tag=Tag.NO_INFO
)
@parametrize(mode=(*_FLAGS, 'custom-reversed'))
def test_reference_poscar(test_case, mode, tmp_path, capsys):
    """Reorder the element blocks; keep every block's atoms in order."""
    *_, info = test_case
    input_file = POSCAR_PATH / info.poscar.name
    original = poscar.read(input_file)
    labels = list(original.elements)
    output_file = tmp_path / 'POSCAR_out'
    if mode == 'custom-reversed':
        args = ['--custom', ','.join(reversed(labels))]
        expected = labels[::-1]
    else:
        args = _FLAGS[mode]
        placeholders = [el for el in labels if el not in _ATOMIC_NUMBERS]
        if mode != 'alphabetical' and placeholders:
            # No atomic number: a clear error, not a traceback
            _run_cli_error([*args, '-i', str(input_file)], output_file)
            assert placeholders[0] in capsys.readouterr().err
            return
        expected = _expected_order(labels, mode)

    _run_cli([*args, '-i', str(input_file)], output_file)

    written_labels, written_counts = _written_blocks(output_file)
    assert written_labels == expected
    assert written_counts == [original.n_per_elem[el] for el in expected]
    _assert_same_atoms(poscar.read(output_file), original)


# Three species whose atomic-number, alphabetical and file orders
# all differ. Atoms within a block are deliberately not z-sorted.
_MANUFACTURED = (
    'Manufactured slab\n1.0\n3 0 0\n0 3 0\n1 0 20\n'
    'Ti Sr O\n2 2 3\nDirect\n'
    '0.0 0.0 0.40\n0.5 0.5 0.20\n'  # Ti
    '0.5 0.0 0.30\n0.0 0.5 0.10\n'  # Sr
    '0.5 0.5 0.45\n0.0 0.0 0.25\n0.5 0.0 0.35\n'  # O
)


@pytest.fixture(name='manufactured')
def fixture_manufactured(tmp_path):
    """Return the path to the manufactured three-species POSCAR."""
    path = tmp_path / 'POSCAR_in'
    path.write_text(_MANUFACTURED, encoding='utf-8')
    return path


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
    ids=(
        'default',
        'ascending',
        'descending',
        'alphabetical',
        'custom',
        'custom-normalized',
        'custom-extra',
    ),
)
def test_manufactured_order(manufactured, args, expected, tmp_path):
    """Write exactly the expected blocks with each block's own atoms."""
    output_file = tmp_path / 'POSCAR_out'
    _run_cli([*args, '-i', str(manufactured)], output_file)

    counts = {'Ti': 2, 'Sr': 2, 'O': 3}
    assert _written_blocks(output_file) == (
        expected,
        [counts[el] for el in expected],
    )
    _assert_same_atoms(poscar.read(output_file), poscar.read(manufactured))


@parametrize(
    'custom',
    ('Sr,O', '', ',', 'O,Sr,Ti,O'),
    ids=('missing', 'empty', 'only-comma', 'duplicate'),
)
def test_invalid_custom_order(manufactured, custom, tmp_path):
    """Reject custom orders that miss or repeat elements."""
    _run_cli_error(
        ['--custom', custom, '-i', str(manufactured)], tmp_path / 'POSCAR_out'
    )


@parametrize(
    'args',
    (['-d', '-a'], ['-a', '-c', 'O,Sr,Ti'], ['--ascending', '--descending']),
    ids=('d-a', 'a-c', 'asc-desc'),
)
def test_exclusive_orderings(manufactured, args, tmp_path):
    """Only one ordering option may be given."""
    _run_cli_error([*args, '-i', str(manufactured)], tmp_path / 'POSCAR_out')
