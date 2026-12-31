"""Tests for the viperleed poscar attach_bulk utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

from collections import Counter
from copy import deepcopy
from pathlib import Path

import numpy as np
import pytest
from pytest_cases import fixture, parametrize, parametrize_with_cases

from tests.calc.poscar_slabs import CasePOSCARSlabs
from tests.calc.tags import CaseTag as Tag
from viperleed.calc.files import poscar
from viperleed.utilities.poscar.attach_bulk import AttachBulkCLI, _attach_bulk

from .helpers import assert_allclose, cartesian_positions

_MODULE = 'viperleed.utilities.poscar.attach_bulk'


@fixture(name='make_slab_and_bulk')
def factory_make_slab_and_bulk(make_slab_from_positions):
    """Return a factory for a one-atom Ag slab and one-atom O bulk."""

    def _make(bulk_c_vector=(0, 0, 2), **bulk_ab_vectors):
        slab = make_slab_from_positions('Ag', [(0.2, 0.3, 0.6)])
        bulk = make_slab_from_positions(
            'O', [(0.7, 0.3, 0.4)], bulk_c_vector, **bulk_ab_vectors
        )
        return slab, bulk

    return _make


class TestAttachBulk:
    """Tests for the _attach_bulk function."""

    @parametrize(
        bulk_c_vector=((0, 0, -10), (0, 0, -2), (1, 0, -2)),
        ids=('singular', 'antiparallel', 'tilted'),
    )
    def test_bulk_c_on_other_side_of_ab_plane(
        self, bulk_c_vector, make_slab_and_bulk
    ):
        """Reject bulk c vectors that could cancel the slab c vector."""
        # The slab has c = (0, 0, 10). The sum of the c vectors would
        # be zero for (0, 0, -10). The others would flip the stacking.
        slab, bulk = make_slab_and_bulk(bulk_c_vector=bulk_c_vector)
        with pytest.raises(ValueError, match='same side of the a-b plane'):
            _attach_bulk(slab, bulk)

    @parametrize_with_cases(
        'slab,rpars,info', cases=CasePOSCARSlabs, has_tag=Tag.BULK_PROPERTIES
    )
    def test_existing_poscar(self, slab, rpars, info):
        """Attach one more bulk repeat to a slab read from file."""
        # The minimal bulk cell may be smaller than the one of the slab
        rpars.SUPERLATTICE = np.identity(2)
        bulk = slab.make_bulk_slab(rpars)
        # Sorting the atoms should not change the order of elements
        slab.sort_by_z(bottom_to_top=False)

        ucell = slab.ucell.copy()
        ucell[:, 2] += bulk.c_vector
        positions = np.concatenate((
            cartesian_positions(slab) + bulk.c_vector,
            cartesian_positions(bulk),
        ))
        elements = [atom.el for atom in (*slab, *bulk)]
        # Atoms are grouped by element, with the ones of the slab first
        order = sorted(
            range(len(elements)),
            key=lambda i: slab.elements.index(elements[i]),
        )
        expected_n_atoms = info.poscar.n_atoms + (
            info.bulk_properties.n_bulk_atoms * info.poscar.n_cells
        )

        combined = _attach_bulk(slab, bulk)
        assert combined.n_atoms == expected_n_atoms
        assert combined.elements == slab.elements
        assert combined.n_per_elem == Counter(elements)
        assert [atom.el for atom in combined] == [elements[i] for i in order]
        assert_allclose(combined.ucell, ucell)
        assert_allclose(cartesian_positions(combined), positions[order])

    @parametrize(x_shift=(0, 1), ids=('orthogonal', 'tilted'))
    def test_geometry(self, x_shift, make_slab_and_bulk):
        """The bulk stays in place, and the slab moves by the bulk c."""
        slab, bulk = make_slab_and_bulk(bulk_c_vector=(x_shift, 0, 2))
        combined = _attach_bulk(slab, bulk)
        # The c vector of the slab is (0, 0, 10)
        assert_allclose(
            combined.ucell.T, [(2, 0, 0), (0, 2, 0), (x_shift, 0, 12)]
        )
        assert [atom.el for atom in combined] == ['Ag', 'O']
        assert_allclose(
            cartesian_positions(combined),
            [(0.4 + x_shift, 0.6, 8), (1.4 + 0.4 * x_shift, 0.6, 0.8)],
        )

    def test_inputs_unchanged(self, make_slab_and_bulk):
        """Slab and bulk are not modified."""
        inputs = make_slab_and_bulk()
        copies = deepcopy(inputs)
        _attach_bulk(*inputs)
        for slab, original in zip(inputs, copies):
            atom, original_atom = slab.atlist[0], original.atlist[0]
            assert slab.n_per_elem == original.n_per_elem
            assert atom.num == original_atom.num
            assert atom.slab is slab
            assert_allclose(slab.ucell, original.ucell)
            assert_allclose(atom.pos, original_atom.pos)
            assert_allclose(atom.cartpos, original_atom.cartpos)

    # The in-plane vectors of the slab are (2, 0, 0) and (0, 2, 0)
    @parametrize(
        mismatched=({'a_vector': (2.01, 0, 0)}, {'b_vector': (0, 2.01, 0)}),
        ids=('a', 'b'),
    )
    def test_mismatched_cells(self, mismatched, make_slab_and_bulk):
        """Reject a bulk with a different in-plane unit cell."""
        slab, bulk = make_slab_and_bulk(**mismatched)
        with pytest.raises(ValueError, match='not equal in a and b'):
            _attach_bulk(slab, bulk)


class TestAttachBulkCLI:
    """Tests for the command-line interface of attach_bulk."""

    @fixture(autouse=True)
    def fixture_run_in_tmp_path(self, tmp_path, monkeypatch, mocker):
        """Run in tmp_path, and leave pytest's root logger alone."""
        monkeypatch.chdir(tmp_path)
        mocker.patch(f'{_MODULE}._set_up_logger')
        mocker.patch(f'{_MODULE}.close_all_handlers')

    @fixture(name='write_inputs')
    def fixture_write_inputs(self, make_slab_and_bulk):
        """Write POSCAR_slab and POSCAR_bulk to the test folder."""
        slab, bulk = make_slab_and_bulk()
        poscar.write(slab, filename='POSCAR_slab')
        poscar.write(bulk, filename='POSCAR_bulk')

    @pytest.mark.usefixtures('write_inputs')
    def test_asks_again(self, mocker, caplog, capsys):
        """Ask again if there is no file name, or no such file."""
        replies = ['', 'missing', 'POSCAR_slab', 'POSCAR_bulk']
        mocker.patch('builtins.input', side_effect=replies)
        assert AttachBulkCLI()([]) == 0
        assert 'Input failed' in capsys.readouterr().out
        assert 'missing not found' in caplog.text

    @pytest.mark.usefixtures('write_inputs')
    def test_invalid_poscar(self, mocker, caplog):
        """A file that is not a POSCAR is an error."""
        Path('invalid').write_text('not a POSCAR\n', encoding='utf-8')
        mocker.patch('builtins.input', side_effect=['POSCAR_slab', 'invalid'])
        assert AttachBulkCLI()([]) == 2
        assert 'Exception while reading POSCAR' in caplog.text
        assert not Path('CONTCAR').exists()

    def test_mismatched_cells(self, make_slab_and_bulk, mocker, caplog):
        """Slab and bulk that do not fit together are an error."""
        mocker.patch(
            f'{_MODULE}._read_both_poscars_from_user_input',
            return_value=make_slab_and_bulk(a_vector=(2.01, 0, 0)),
        )
        assert AttachBulkCLI()([]) == 2
        assert 'not equal in a and b' in caplog.text
        assert not Path('CONTCAR').exists()

    def test_write_failure(self, make_slab_and_bulk, mocker, caplog):
        """Failing to write the POSCAR is an error."""
        mocker.patch(
            f'{_MODULE}._read_both_poscars_from_user_input',
            return_value=make_slab_and_bulk(),
        )
        mocker.patch(f'{_MODULE}.poscar.write', side_effect=OSError)
        assert AttachBulkCLI()([]) == 2
        assert 'Exception while writing' in caplog.text

    @pytest.mark.usefixtures('write_inputs')
    def test_writes_combined_poscar(self, mocker):
        """Attach an oxygen bulk to a silver slab."""
        replies = ['POSCAR_slab', 'POSCAR_bulk']
        mocker.patch('builtins.input', side_effect=replies)
        assert AttachBulkCLI()([]) == 0
        combined = poscar.read('CONTCAR')
        assert combined.n_per_elem == {'Ag': 1, 'O': 1}
        assert_allclose(combined.ucell, np.diag([2, 2, 12]))
        assert_allclose(
            cartesian_positions(combined), [(0.4, 0.6, 8), (1.4, 0.6, 0.8)]
        )
