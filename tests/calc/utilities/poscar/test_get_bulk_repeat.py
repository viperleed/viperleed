"""Tests for the viperleed poscar get_bulk_repeat utility."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from numpy.testing import assert_allclose
import pytest
from pytest_cases import fixture, parametrize, parametrize_with_cases

from tests.calc.poscar_slabs import CasePOSCARSlabs
from tests.calc.tags import CaseTag as Tag
from tests.helpers import POSCAR_PATH
from viperleed.calc.files import parameters, poscar
from viperleed.utilities.poscar.base import combine_slabs
from viperleed.utilities.poscar.get_bulk_repeat import (
    DetectBulkCLI,
    ask_user_bulk_cut,
    ask_user_symmetry_eps,
)

from . import GEOMETRY_ATOL


class TestBulkRepeatInput:
    """Check input accepted by the interactive bulk-repeat utility."""

    def test_bulk_cut_reprompts(self, mocker):
        """The cut must be strictly between zero and one."""
        mocker.patch('builtins.input', side_effect=['0', '1', '0.45'])
        assert ask_user_bulk_cut() == pytest.approx(0.45)

    def test_symmetry_tolerance_reprompts(self, mocker):
        """A symmetry tolerance must be positive and finite."""
        mocker.patch('builtins.input', side_effect=['0', 'inf', '0.01'])
        assert ask_user_symmetry_eps() == pytest.approx(0.01)

    def test_default_symmetry_tolerance(self, mocker):
        """An empty response selects the documented default of 0.1 A."""
        mocker.patch('builtins.input', return_value='')
        assert ask_user_symmetry_eps() == pytest.approx(0.1)


def _read_minimal(output):
    """Return POSCAR_min, with layers, and the parameters in output."""
    reported = output.partition('Parameters found:')[2]
    Path('PARAMETERS').write_text(reported, encoding='utf-8')
    rpars = parameters.read()
    minimal = poscar.read('POSCAR_min')
    parameters.interpret(rpars, slab=minimal, silent=True)
    minimal.create_layers(rpars)
    return minimal, rpars


@fixture(name='run_utility')
def factory_run_utility(tmp_path, monkeypatch, mocker, capsys):
    """Return the output of the utility for a slab and user replies."""
    def _run(slab, *replies):
        monkeypatch.chdir(tmp_path)
        poscar.write(slab, filename='POSCAR')
        # Default file name first, 'exit with return' last
        mocker.patch('builtins.input', side_effect=['', *replies, ''])
        assert DetectBulkCLI()([]) == 0
        return capsys.readouterr().out
    return _run


@fixture(name='existing')
@parametrize_with_cases(
    'test_case', cases=CasePOSCARSlabs, has_tag=Tag.BULK_PROPERTIES
)
def fixture_existing(test_case, run_utility):
    """Return slabs and parameters for one repository POSCAR."""
    _, rpars, info = test_case
    original = poscar.read(POSCAR_PATH / info.poscar.name)
    # Decline an extra layer cut for narrow gaps, consistently with
    # the reference cases' default 1.2 A cutoff.
    output = run_utility(
        original,
        str(info.bulk_properties.bulk_like_below),
        str(float(rpars.SYMMETRY_EPS)),
        'n',
    )
    minimal, reported = _read_minimal(output)
    return SimpleNamespace(
        original=original,
        bulk=poscar.read('POSCAR_bulk'),
        minimal=minimal,
        reported=reported,
        info=info,
    )


class TestExistingPOSCAR:
    """Check POSCAR_min and its parameters for repository POSCARs.

    Finding the bulk repeat is tested in tests/calc/classes.
    """

    def test_bulk_repeat(self, existing):
        """The reported repeat is the c vector of POSCAR_bulk."""
        # PARAMETERS writes repeat-vector components to five decimals.
        assert_allclose(
            existing.reported.BULK_REPEAT,
            existing.bulk.c_vector,
            atol=5e-6 + GEOMETRY_ATOL,
            rtol=0,
        )

    def test_layers(self, existing):
        """The reported cuts give the known bulk layers, none empty."""
        minimal, reported = existing.minimal, existing.reported
        n_bulk = len(existing.info.bulk_properties.bulk_cuts)
        assert reported.N_BULK_LAYERS == len(reported.LAYER_CUTS) == n_bulk
        assert len(minimal.bulk_layers) == n_bulk
        assert minimal.n_layers == n_bulk + 1

    def test_atom_counts(self, existing):
        """POSCAR_min has one bulk repeat and the whole surface."""
        info, bulk = existing.info, existing.bulk
        cut = info.bulk_properties.bulk_like_below
        # The surface POSCAR may contain several primitive bulk cells
        # in-plane, e.g. two cells in the magnetite case.
        expected_bulk = Counter(
            {el: n * info.poscar.n_cells for el, n in bulk.n_per_elem.items()}
        )
        surface = Counter(
            atom.el for atom in existing.original if atom.pos[2] > cut
        )
        assert Counter(at.el for at in existing.minimal.bulk_atoms) == (
            expected_bulk
        )
        assert existing.minimal.n_per_elem == expected_bulk + surface

    def test_geometry(self, existing):
        """Cropping only translates the atoms that are kept."""
        original, minimal = existing.original, existing.minimal
        assert_allclose(
            minimal.ab_cell, original.ab_cell, atol=GEOMETRY_ATOL, rtol=0
        )
        origin = 1 - minimal.c_vector[2] / original.c_vector[2]
        retained = [atom for atom in original if atom.pos[2] > origin]
        assert [atom.el for atom in minimal] == [atom.el for atom in retained]
        assert_allclose(
            [minimal.ucell @ atom.pos for atom in minimal],
            [
                original.ucell @ atom.pos - origin * original.c_vector
                for atom in retained
            ],
            atol=GEOMETRY_ATOL,
            rtol=0,
        )


def test_minimal_bulk_repeat(make_simple_slab, run_utility):
    """Retain one repeated bulk layer and both surface layers."""
    # A 20 A cell with four bulk layers at z=2, 4, 6, 8 A, and
    # two surface layers at z=11 and 13 A. The bulk repeat is 2 A.
    slab = make_simple_slab(
        'Ag',
        [(0.2, 0.3, z) for z in (0.1, 0.2, 0.3, 0.4, 0.55, 0.65)],
        (0, 0, 20),
    )
    minimal, rpars = _read_minimal(run_utility(slab, '0.45', '0.01'))

    # Cut halfway between the topmost bulk and bottommost surface
    # atom, at 9.5 A. The new origin is one repeat lower, at 7.5 A.
    assert_allclose(
        minimal.ucell, np.diag([2, 2, 12.5]), atol=GEOMETRY_ATOL, rtol=0
    )
    assert_allclose(
        sorted(atom.pos[2] * 12.5 for atom in minimal),
        [0.5, 3.5, 5.5],
        atol=GEOMETRY_ATOL,
        rtol=0,
    )
    # In the new cell the boundary is at z=2 A, hence c=2/12.5.
    cuts = [token.value for token in rpars.LAYER_CUTS]
    assert_allclose(cuts, [0.16], atol=GEOMETRY_ATOL, rtol=0)


def test_no_bulk_repeat(make_simple_slab, run_utility):
    """One bulk layer is insufficient for detecting a repeat."""
    slab = make_simple_slab(
        'Ag', [(0.2, 0.3, z) for z in (0.2, 0.6, 0.7)], (0, 0, 20)
    )
    output = run_utility(slab, '0.4', '0.01')
    assert 'No repeat vector was found' in output
    assert not Path('POSCAR_bulk').exists()
    assert not Path('POSCAR_min').exists()


@parametrize(
    'poscar_name,cut,n_bulk',
    (
        # 2 atoms per primitive bulk cell; 8 cells in plane. Do not
        # compare with POSCAR_bulk: detect_bulk gives 3 atoms at 0.2
        ('POSCAR_diamond', 0.2, 16),
        ('POSCAR_diamond', 0.5, 16),
        ('POSCAR_Cu2O_111', 0.19, 6),
        ('POSCAR_Cu2O_111', 0.21, 6),
        ('POSCAR_Cu2O_111', 0.25, 6),
    ),
)
def test_cut_in_any_gap(poscar_name, cut, n_bulk, run_utility):
    """Keep one full repeat wherever the user cuts the bulk."""
    original = poscar.read(POSCAR_PATH / poscar_name)
    minimal, rpars = _read_minimal(run_utility(original, str(cut), '', ''))
    n_surface = sum(atom.pos[2] > cut for atom in original)
    assert minimal.n_layers == rpars.N_BULK_LAYERS + 1  # None empty
    assert len(minimal.bulk_atoms) == n_bulk
    assert minimal.n_atoms == n_bulk + n_surface


@parametrize(eps=('0.01', '0.1'))
def test_cut_in_rumpled_layer(eps, make_simple_slab, run_utility):
    """Keep one full repeat for a cut between nearly coplanar atoms."""
    # Seven MgO(001) layers, 2.1 A apart, with Mg 0.05 A above O. The
    # bulk repeat is one layer, shifted in plane by half a diagonal.
    # Cut between O and Mg in the fifth layer.
    layers = range(7)
    slab = combine_slabs([
        make_simple_slab(
            element,
            [((n + i) % 2 / 2, (n + i) % 2 / 2, (1 + 2.1 * n + dz) / 30)
             for n in layers],
            (0, 0, 30), a_vector=(3, 0, 0), b_vector=(0, 3, 0),
        )
        for i, (element, dz) in enumerate((('O', 0), ('Mg', 0.05)))
    ])
    output = run_utility(slab, str((1 + 2.1 * 4 + 0.025) / 30), eps)
    minimal, _ = _read_minimal(output)
    assert Counter(at.el for at in minimal.bulk_atoms) == {'O': 1, 'Mg': 1}
    assert minimal.n_per_elem == {'O': 3, 'Mg': 4}


@parametrize(
    'heights,cut,replies,expected',
    (
        # Repeat of 5 A, with gaps of 1.5, 1.5, and 2 A. Cut in the
        # widest gap available. Two gaps of 1.5 A: use either one
        ((1, 2.5, 4, 6, 7.5, 9, 11, 12.5, 14), 10, ('0.01',),
         ([1, 2], [2, 1])),
        # The user cuts at 1.5 A: use the gap of 2 A
        ((1, 2.5, 4, 6, 7.5, 9, 11, 12.5, 14, 16), 13.25, ('0.01',),
         ([2, 1],)),
        # Repeat of 3.5 A, with gaps of 1.5, 0.9, and 1.1 A. The
        # utility asks whether to cut at 1.1 A
        ((1, 2.5, 3.4, 4.5, 6, 6.9, 8, 9.5, 10.4), 8.75, ('0.01', 'y'),
         ([1, 2],)),
        ((1, 2.5, 3.4, 4.5, 6, 6.9, 8, 9.5, 10.4), 8.75, ('0.01', 'n'),
         ([3],)),
        # Repeat of 3 A, and a surface gap (4 A) wider than that
        ((2, 3, 5, 6, 8, 9, 13, 15), 10, ('0.01', 'y'), ([1, 1],)),
        # Repeat of 2.5 A, with gaps of 0.25, 1.15, and 1.1 A. The
        # utility asks about 1.15 A, also if atoms 0.25 A apart are
        # in the same sublayer
        ((1, 1.25, 2.4, 3.5, 3.75, 4.9, 6, 6.25, 7.4, 8.5), 7.95,
         ('0.3', 'n'), ([3],)),
    ),
    ids=('widest', 'same-as-inner', 'accept', 'decline',
         'wide-surface-gap', 'large-eps'),
)
def test_inner_cut(
    heights, cut, replies, expected, make_simple_slab, run_utility
):  # pylint: disable=too-many-arguments
    """Top and inner cuts are in different gaps of the repeat."""
    # Atoms in one repeat are at different positions in plane
    n_bulk = sum(expected[0])
    slab = make_simple_slab(
        'Ag',
        [(i % n_bulk / n_bulk, 0.3, z / 20) for i, z in enumerate(heights)],
        (0, 0, 20),
    )
    output = run_utility(slab, str(cut / 20), *replies)
    minimal, rpars = _read_minimal(output)
    # Layers are sorted from top to bottom
    n_atoms = [layer.n_atoms for layer in minimal.bulk_layers]
    assert n_atoms in expected
    assert minimal.n_layers == len(n_atoms) + 1
    assert minimal.n_atoms == sum(n_atoms) + sum(z > cut for z in heights)
    # The top cut is one repeat above the origin, and all cuts are in
    # the middle of a gap. The narrowest gap to cut here is 1 A
    c_height = minimal.c_vector[2]
    cuts = [token.value * c_height for token in rpars.LAYER_CUTS]
    assert max(cuts) == pytest.approx(rpars.BULK_REPEAT[2], abs=GEOMETRY_ATOL)
    heights = [atom.pos[2] * c_height for atom in minimal]
    distances = np.abs(np.subtract.outer(cuts, heights))
    assert distances.min() >= 0.5 - GEOMETRY_ATOL
