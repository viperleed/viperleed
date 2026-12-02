"""Tests for module base of viperleed.gui."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-02'
__license__ = 'GPLv3+'

from collections import defaultdict
from fractions import Fraction

import numpy as np
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.gui.base import get_equivalent_beams
from viperleed.gui.base import project_to_first_domain
from viperleed.gui.classes.planegroup import M21

_HEX_A = 2.7  # Lattice constant of the 1x1 hexagonal cases

# Structures whose hexagonal bulk cell, inv(SUPERLATTICE) @ surfBasis,
# or whose hexagonal surface cell is acute (60 deg). The LEED dicts of
# Ir(111)-(2sqrt3 x 2sqrt3)R30 and Al2O3/NiAl(111) are those calc
# builds from the POSCARs in the examples (getLEEDdict).
ACUTE = {
    'Ir(111)-2rt3, acute bulk': {
        'SUPERLATTICE': np.array([[-2, -2], [4, -2]]),
        'surfBasis': np.array([[8.1, -4.67653718], [0., 9.35307436]]),
        'surfGroup': 'p31m',
        'bulkGroup': 'p3m1',
        'bulk3Dsym': 'None',
        'eMax': 100.0,
        'beamIncidence': (0, 0),
        },
    'Al2O3/NiAl(111), acute bulk': {
        'SUPERLATTICE': np.array([[7, -9], [2, 7]]),
        'surfBasis': np.array([[40.56, -8.7814974], [-12.675, 39.5167383]]),
        'surfGroup': 'p3',
        'bulkGroup': 'p6m',
        'bulk3Dsym': 'None',
        'eMax': 100.0,
        'beamIncidence': (0, 0),
        },
    '1x1 p3m1, acute surface': {
        'SUPERLATTICE': np.eye(2, dtype=int),
        'surfBasis': np.array([[_HEX_A, 0], [_HEX_A/2, _HEX_A*3**0.5/2]]),
        'surfGroup': 'p3m1',
        'bulkGroup': 'p3m1',
        'bulk3Dsym': 'None',
        'eMax': 300.0,
        'beamIncidence': (0, 0),
        },
    }

# Integer matrices T that make the acute cells obtuse (b' = b - a),
# applied to the bulk cell (on the right of SUPERLATTICE) or to the
# surface cell (on the left of surfBasis).
_INV_T = np.array([[1, 0], [1, 1]])
_T = np.array([[1, 0], [-1, 1]])


def _rewrite_obtuse(name, leed):
    """Return leed written with obtuse cells, and the name mapping.

    Parameters
    ----------
    name : str
        One of the keys of ACUTE.
    leed : dict
        The LEED parameters of ACUTE[name].

    Returns
    -------
    obtuse : dict
        The same structure as leed, with obtuse bulk and surface cells.
    to_acute : numpy.ndarray
        Shape (2, 2). Beam indices hk' in the bulk basis of obtuse
        become hk' @ to_acute in the bulk basis of leed.
    """
    obtuse = dict(leed)
    if 'surface' in name:
        # Real-space cells B' = T B, beams hk = hk' @ inv(T).T
        obtuse['surfBasis'] = _T @ leed['surfBasis']
        return obtuse, _INV_T.T
    # SUPERLATTICE' = SUPERLATTICE @ inv(T): bulk B' = T B
    obtuse['SUPERLATTICE'] = leed['SUPERLATTICE'] @ _INV_T
    return obtuse, _INV_T.T


def _parse(beam_name):
    """Return a tuple of Fractions from a 'h, k' beam name."""
    return tuple(Fraction(index) for index in str(beam_name).split(','))


def _map(beam, matrix):
    """Return beam (Fractions) transformed with an integer matrix."""
    return tuple(sum(b * int(m) for b, m in zip(beam, column))
                 for column in np.asarray(matrix).T)


def _groups(leed, aperture, to_caller=None):
    """Return {group index: set of beams} from get_equivalent_beams."""
    groups = defaultdict(set)
    for name, index in get_equivalent_beams(dict(leed,
                                                 screenAperture=aperture)):
        beam = _parse(name)
        if to_caller is not None:
            beam = _map(beam, to_caller)
        groups[index].add(beam)
    return groups


def _partition(groups):
    """Return a set of (beams, sign of group index) from groups."""
    return {(frozenset(beams), int(np.sign(index)))
            for index, beams in groups.items()}


def _g_norm(leed, beam):
    """Return |g| of beam in the bulk reciprocal basis of leed."""
    bulk = np.linalg.inv(leed['SUPERLATTICE']) @ leed['surfBasis']
    recip = 2 * np.pi * np.linalg.inv(bulk).T
    return np.linalg.norm(np.array(beam, dtype=float) @ recip)


@fixture(name='acute_leed')
@parametrize(name=ACUTE)
def fixture_acute_leed(name):
    """Return the name and LEED parameters of a structure in ACUTE."""
    return name, ACUTE[name]


class TestGetEquivalentBeamsAcuteCells:
    """Tests for get_equivalent_beams with acute hexagonal cells."""

    def test_aperture_independent(self, acute_leed):
        """Check that the 110 partition is the restricted 180 one."""
        _, leed = acute_leed
        small = _partition(_groups(leed, 110))
        large = _partition(_groups(leed, 180))
        beams_small = set().union(*(beams for beams, _ in small))
        restricted = {(beams & beams_small, sign) for beams, sign in large}
        restricted = {(beams, sign) for beams, sign in restricted if beams}
        assert small == restricted

    def test_same_as_obtuse(self, acute_leed):
        """Check equal results for the same structure, obtuse cells."""
        name, leed = acute_leed
        obtuse, to_acute = _rewrite_obtuse(name, leed)
        groups = _groups(leed, 110)
        groups_obtuse = _groups(obtuse, 110, to_caller=to_acute)
        assert _partition(groups) == _partition(groups_obtuse)

    def test_single_g_per_group(self, acute_leed):
        """Check that all beams in each group have the same |g|."""
        _, leed = acute_leed
        for index, beams in _groups(leed, 110).items():
            norms = [_g_norm(leed, beam) for beam in beams]
            assert np.ptp(norms) < 1e-6, (index, sorted(beams))

    def test_groups_sorted_by_g(self, acute_leed):
        """Check that group indices increase with |g|."""
        _, leed = acute_leed
        groups = _groups(leed, 110)
        norms = [_g_norm(leed, next(iter(groups[index])))
                 for index in sorted(groups, key=abs)]
        assert np.all(np.diff(norms) > -1e-6)

    _ir_groups = {  # Beam: number of beams in its group
        (1, 0): 3,
        (1, 1): 3,
        (Fraction(1, 2), 0): 3,
        (1, Fraction(1, 2)): 6,
        }

    def test_ir111_2rt3(self):
        """Check the first-order groups of Ir(111)-2rt3, acute bulk."""
        groups = _groups(ACUTE['Ir(111)-2rt3, acute bulk'], 110)
        group_of = {beam: index
                    for index, beams in groups.items()
                    for beam in beams}
        for beam, n_beams in self._ir_groups.items():
            assert len(groups[group_of[beam]]) == n_beams, beam
        assert group_of[1, 0] != group_of[1, 1]
        assert groups[group_of[1, 0]] == {(1, 0), (0, 1), (-1, -1)}

    def test_acute_surface(self):
        """Check the first-order group of a 1x1 acute p3m1 surface."""
        groups = _groups(ACUTE['1x1 p3m1, acute surface'], 110)
        first_order = next(beams for beams in groups.values()
                           if (1, 0) in beams)
        assert first_order == {(1, 0), (0, 1), (-1, -1)}

    def test_names_not_changed(self, acute_leed):
        """Check that beam names are formatted as 'h, k'."""
        _, leed = acute_leed
        names = [name for name, _ in get_equivalent_beams(leed)]
        assert all(name == f'{h}, {k}'
                   for name, (h, k) in zip(names, map(_parse, names)))
        assert names[0] == '0, 0'


def test_superposed_structures():
    """Check two writings of the same structure, one acute surface."""
    leed = ACUTE['Ir(111)-2rt3, acute bulk']
    # b' = a + b makes the surface cell acute, the bulk is the same
    acute_surface = dict(leed,
                         surfBasis=_INV_T @ leed['surfBasis'],
                         SUPERLATTICE=_INV_T @ leed['SUPERLATTICE'])
    expected = _partition(_groups(leed, 110))
    for superposed in ((leed, acute_surface), (acute_surface, leed)):
        groups = defaultdict(set)
        for name, index in get_equivalent_beams(
                *(dict(params, screenAperture=110) for params in superposed)
                ):
            groups[index].add(_parse(name))
        assert _partition(groups) == expected


class TestProjectToFirstDomainAcuteCells:
    """Tests for project_to_first_domain with acute hexagonal cells."""

    def test_same_as_obtuse(self, acute_leed):
        """Check equivalent projections for the same structure, obtuse.

        Which beam of a group is kept depends on how the beams are
        named, so compare the groups of the projected beams.
        """
        name, leed = acute_leed
        obtuse, to_acute = _rewrite_obtuse(name, leed)
        beams_obtuse = [b for g in _groups(obtuse, 110).values() for b in g]
        beams_obtuse = sorted(beams_obtuse,
                              key=lambda b: _g_norm(obtuse, b))[:40]
        beams = [_map(beam, to_acute) for beam in beams_obtuse]
        projected = project_to_first_domain(beams, dict(leed))
        projected_obtuse = [
            _map(beam, to_acute)
            for beam in project_to_first_domain(beams_obtuse, dict(obtuse))
            ]
        group_of = {beam: frozenset(beams)
                    for beams in _groups(leed, 110).values()
                    for beam in beams}
        assert (sorted(group_of[tuple(b)] for b in projected)
                == sorted(group_of[b] for b in projected_obtuse))
        in_first_domain = (np.array(projected) @ leed['SUPERLATTICE'].T)
        assert all(i.denominator == 1 for i in in_first_domain.ravel())


class TestBulk3DSymAcuteBulk:
    """Tests for glide planes given for an acute bulk cell."""

    _leed = dict(ACUTE['Ir(111)-2rt3, acute bulk'], bulkGroup='p3')

    def test_glide_direction(self):
        """Check equal groups for a glide direction, obtuse bulk."""
        acute = dict(self._leed, bulk3Dsym='m([1, 1])')
        obtuse, to_acute = _rewrite_obtuse('bulk', acute)
        # Direction [i, j] in acute basis is [i + j, j] in obtuse one
        obtuse['bulk3Dsym'] = 'm([2, 1])'
        groups = _groups(acute, 110)
        groups_obtuse = _groups(obtuse, 110, to_caller=to_acute)
        assert _partition(groups) == _partition(groups_obtuse)
        assert len(groups[1]) == 6  # More than for bulk p3

    def test_glide_matrix(self):
        """Check equal groups for glide operations given as matrices."""
        obtuse, to_acute = _rewrite_obtuse('bulk', self._leed)
        obtuse['bulk3Dsym'] = [M21]
        # Operations act on column vectors of beam indices
        acute_op = to_acute.T @ M21 @ np.linalg.inv(to_acute.T)
        acute = dict(self._leed, bulk3Dsym=[acute_op.round().astype(int)])
        groups = _groups(acute, 110)
        groups_obtuse = _groups(obtuse, 110, to_caller=to_acute)
        assert _partition(groups) == _partition(groups_obtuse)
        assert _partition(groups) == _partition(
            _groups(dict(acute, bulk3Dsym='m([1, 1])'), 110)
            )
