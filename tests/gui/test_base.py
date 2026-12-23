"""Tests for module base of viperleed.gui."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-02'
__license__ = 'GPLv3+'

from collections import defaultdict
import re

import numpy as np
import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.gui.base import get_equivalent_beams
from viperleed.gui.base import project_to_first_domain
from viperleed.gui.classes.beamindex import BeamIndex
from viperleed.gui.classes.planegroup import M21

_HEX_A = 2.7  # Lattice constant of the 1x1 hexagonal cases
_G_TOLERANCE = 1e-6  # Absolute, for |g| in 1/Angstrom
_IR = 'Ir(111)-2rt3, acute bulk'
_SB_SI = 'Sb/Si(111) rect, acute bulk'
_ACUTE_SURFACE = '1x1 p3m1, acute surface'

# Structures whose hexagonal bulk cell, inv(SUPERLATTICE) @ surfBasis,
# or whose hexagonal surface cell is acute (60 deg). The LEED dicts of
# Ir(111)-(2sqrt3 x 2sqrt3)R30, Al2O3/NiAl(111) and Sb/Si(111) are
# those calc builds from the POSCARs in the examples (getLEEDdict).
# pylint: disable-next=R6101  # A dict of LEED parameters, as in base
ACUTE = {
    _IR: {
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
    _SB_SI: {
        'SUPERLATTICE': np.array([[-2, -2], [3, -3]]),
        'surfBasis': np.array([[13.39559269, 0.], [0., 11.60092545]]),
        'surfGroup': 'pm[1 0]',
        'bulkGroup': 'p3m1',
        'bulk3Dsym': 'None',
        'eMax': 100.0,
        'beamIncidence': (0, 0),
        },
    _ACUTE_SURFACE: {
        'SUPERLATTICE': np.eye(2, dtype=int),
        'surfBasis': np.array([[_HEX_A, 0], [_HEX_A/2, _HEX_A*3**0.5/2]]),
        'surfGroup': 'p3m1',
        'bulkGroup': 'p3m1',
        'bulk3Dsym': 'None',
        'eMax': 300.0,
        'beamIncidence': (0, 0),
        },
    }

# Integer matrix inv(T), where T makes the acute cells obtuse with
# b' = b - a: real-space cells B' = T B, directions d' = d @ inv(T),
# beam indices hk = hk' @ inv(T).T.
_INV_T = np.array([[1, 0], [1, 1]])

# Directional groups in the acute basis, and in the obtuse one
_OBTUSE_GROUPS = {
    'cm[1 0]': 'cm[1 0]',
    'cm[0 1]': 'cm[1 1]',
    'cm[1 1]': 'cm[2 1]',
    'cm[1 -1]': 'cm[0 1]',
    }

# Ir(111)-2rt3: beam, number of beams in its group
_IR_GROUP_SIZES = {
    (1, 0): 3,
    (1, 1): 3,
    (BeamIndex('1/2, 0')): 3,
    (BeamIndex('1, 1/2')): 6,
    }


def _is_acute(basis):
    """Return whether the angle between the basis vectors is acute."""
    first, second = basis
    return np.dot(first, second) > 0


def _rewrite_obtuse(leed):
    """Return leed written with obtuse cells, and the name mapping.

    Parameters
    ----------
    leed : dict
        LEED parameters with an acute surface or bulk cell. Group
        directions are not rewritten.

    Returns
    -------
    obtuse : dict
        The same structure as leed, with obtuse bulk and surface cells.
    to_acute : numpy.ndarray
        Shape (2, 2). Beam indices hk' in the bulk basis of obtuse
        become hk' @ to_acute in the bulk basis of leed.
    """
    surf_basis = leed['surfBasis']
    superlattice = leed['SUPERLATTICE']
    if _is_acute(surf_basis):  # Same bulk: SUPERLATTICE changes too
        to_obtuse = np.linalg.inv(_INV_T).round().astype(int)
        surf_basis = to_obtuse @ surf_basis
        superlattice = to_obtuse @ superlattice
    to_acute = np.eye(2, dtype=int)
    if _is_acute(np.linalg.inv(superlattice) @ surf_basis):
        superlattice = superlattice @ _INV_T
        to_acute = _INV_T.T
    obtuse = dict(leed, surfBasis=surf_basis, SUPERLATTICE=superlattice)
    return obtuse, to_acute


def _groups(*leeds, aperture=110, to_caller=None):
    """Return {group index: set of beams} from get_equivalent_beams."""
    groups = defaultdict(set)
    leeds = (dict(leed, screenAperture=aperture) for leed in leeds)
    for name, index in get_equivalent_beams(*leeds):
        beam = np.array(BeamIndex(name), dtype=object)
        if to_caller is not None:
            beam = beam @ to_caller
        groups[index].add(tuple(beam))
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


def _assert_same_as_obtuse(leed, obtuse, to_acute):
    """Check equal partitions, incl. extinction, for two writings."""
    groups = _groups(leed)
    groups_obtuse = _groups(obtuse, to_caller=to_acute)
    assert _partition(groups) == _partition(groups_obtuse)
    return groups


@fixture(name='acute_leed')
@parametrize(name=ACUTE)
def fixture_acute_leed(name):
    """Return LEED parameters of a structure in ACUTE."""
    return ACUTE[name]


class TestGetEquivalentBeamsAcuteCells:
    """Tests for get_equivalent_beams with acute hexagonal cells."""

    def test_aperture_independent(self, acute_leed):
        """Check that the 110 partition is the restricted 180 one."""
        small = _partition(_groups(acute_leed, aperture=110))
        large = _partition(_groups(acute_leed, aperture=180))
        beams_small = set().union(*(beams for beams, _ in small))
        restricted = {(beams & beams_small, sign) for beams, sign in large}
        restricted = {(beams, sign) for beams, sign in restricted if beams}
        assert small == restricted

    def test_same_as_obtuse(self, acute_leed):
        """Check equal results for the same structure, obtuse cells."""
        _assert_same_as_obtuse(acute_leed, *_rewrite_obtuse(acute_leed))

    @parametrize(surf_group=('pg[1 0]', 'pmg[1 0]', 'pgg'))
    def test_same_as_obtuse_glide(self, surf_group):
        """Check equal results, incl. extinct beams, for glides."""
        leed = dict(ACUTE[_SB_SI], surfGroup=surf_group)
        groups = _assert_same_as_obtuse(leed, *_rewrite_obtuse(leed))
        assert any(index < 0 for index in groups)

    @parametrize(group=_OBTUSE_GROUPS)
    def test_directional_bulk_group(self, group):
        """Check equal results for a bulk mirror, obtuse cells."""
        leed = dict(ACUTE[_IR], surfGroup='p1', bulkGroup=group)
        obtuse, to_acute = _rewrite_obtuse(leed)
        obtuse['bulkGroup'] = _OBTUSE_GROUPS[group]
        _assert_same_as_obtuse(leed, obtuse, to_acute)

    @parametrize(group=_OBTUSE_GROUPS)
    def test_directional_surface_group(self, group):
        """Check equal results for a surface mirror, obtuse cells."""
        leed = dict(ACUTE[_ACUTE_SURFACE], surfGroup=group, bulkGroup=group)
        obtuse, to_acute = _rewrite_obtuse(leed)
        obtuse['surfGroup'] = obtuse['bulkGroup'] = _OBTUSE_GROUPS[group]
        _assert_same_as_obtuse(leed, obtuse, to_acute)

    @parametrize('name,key,group', (
        (_IR, 'bulkGroup', 'pm[1 0]'),
        (_IR, 'bulkGroup', 'cm[1 2]'),
        (_ACUTE_SURFACE, 'surfGroup', 'pm[1 0]'),
        ))
    def test_invalid_group_named(self, name, key, group):
        """Check that an invalid group is reported as written."""
        leed = dict(ACUTE[name], **{key: group})
        with pytest.raises(ValueError, match=re.escape(group)):
            get_equivalent_beams(leed)

    def test_single_g_per_group(self, acute_leed):
        """Check that all beams in each group have the same |g|."""
        for index, beams in _groups(acute_leed).items():
            norms = [_g_norm(acute_leed, beam) for beam in beams]
            assert np.ptp(norms) < _G_TOLERANCE, (index, sorted(beams))

    def test_groups_sorted_by_g(self, acute_leed):
        """Check that group indices increase with |g|."""
        groups = _groups(acute_leed)
        norms = [_g_norm(acute_leed, next(iter(groups[index])))
                 for index in sorted(groups, key=abs)]
        assert np.all(np.diff(norms) > -_G_TOLERANCE)

    def test_ir111_2rt3(self):
        """Check the first-order groups of Ir(111)-2rt3, acute bulk."""
        groups = _groups(ACUTE[_IR])
        group_of = {beam: index
                    for index, beams in groups.items()
                    for beam in beams}
        for beam, n_beams in _IR_GROUP_SIZES.items():
            assert len(groups[group_of[beam]]) == n_beams, beam
        assert group_of[1, 0] != group_of[1, 1]
        assert groups[group_of[1, 0]] == {(1, 0), (0, 1), (-1, -1)}

    def test_order_in_group(self):
        """Check the documented order of beams within a group."""
        expected = ['1, 0', '0, 1', '-1, -1']
        beams = get_equivalent_beams(dict(ACUTE[_IR], screenAperture=110))
        group = next(index for name, index in beams if name == expected[0])
        names = [name for name, index in beams if index == group]
        assert names == expected

    def test_acute_surface(self):
        """Check the first-order group of a 1x1 acute p3m1 surface."""
        groups = _groups(ACUTE[_ACUTE_SURFACE])
        first_order = next(beams for beams in groups.values()
                           if (1, 0) in beams)
        assert first_order == {(1, 0), (0, 1), (-1, -1)}


def test_superposed_structures():
    """Check two writings of the same structure, one acute surface."""
    leed = ACUTE[_IR]
    # b' = a + b makes the surface cell acute, the bulk is the same
    acute_surface = dict(leed,
                         surfBasis=_INV_T @ leed['surfBasis'],
                         SUPERLATTICE=_INV_T @ leed['SUPERLATTICE'])
    expected = _partition(_groups(leed))
    assert _partition(_groups(leed, acute_surface)) == expected
    assert _partition(_groups(acute_surface, leed)) == expected


def test_superposed_acute_and_obtuse_bulk():
    """Check names in the basis of the first of two bulk writings."""
    acute = ACUTE[_IR]
    # The obtuse bulk cell (-b, a), as the acute one is made obtuse
    to_obtuse = np.array([[0, 1], [-1, 0]])  # inverse of that rotation
    obtuse = dict(acute, SUPERLATTICE=acute['SUPERLATTICE'] @ to_obtuse)
    assert (_partition(_groups(acute, obtuse))
            == _partition(_groups(acute)))
    assert (_partition(_groups(obtuse, acute))
            == _partition(_groups(obtuse)))


class TestProjectToFirstDomainAcuteCells:
    """Tests for project_to_first_domain with acute hexagonal cells."""

    def test_same_as_obtuse(self, acute_leed):
        """Check equivalent projections for the same structure, obtuse.

        Which beam of a group is kept depends on how the beams are
        named, so compare the groups of the projected beams.
        """
        obtuse, to_acute = _rewrite_obtuse(acute_leed)
        beams_obtuse = [b for g in _groups(obtuse).values() for b in g]
        beams_obtuse = sorted(beams_obtuse,
                              key=lambda b: _g_norm(obtuse, b))[:40]
        beams = [tuple(np.array(beam, dtype=object) @ to_acute)
                 for beam in beams_obtuse]
        projected = project_to_first_domain(beams, dict(acute_leed))
        projected_obtuse = [
            tuple(np.array(beam, dtype=object) @ to_acute)
            for beam in project_to_first_domain(beams_obtuse, dict(obtuse))
            ]
        group_of = {beam: frozenset(beams)
                    for beams in _groups(acute_leed).values()
                    for beam in beams}
        # Projection may keep several beams of a group (also for the
        # obtuse cells), and which depends on how beams are named
        assert ({group_of[tuple(b)] for b in projected}
                == {group_of[b] for b in projected_obtuse})
        in_first_domain = np.array(projected) @ acute_leed['SUPERLATTICE'].T
        assert all(i.denominator == 1 for i in in_first_domain.ravel())

    @parametrize(name=(_IR, _SB_SI))
    def test_each_beam(self, name):
        """Check that each beam is projected onto equivalent beams."""
        leed = ACUTE[name]
        groups = _groups(leed)
        group_of = {beam: index
                    for index, beams in groups.items()
                    for beam in beams}
        for beam in sorted(group_of, key=lambda b: abs(group_of[b]))[:40]:
            projected = project_to_first_domain([beam], dict(leed))
            assert projected, beam
            assert all(group_of[tuple(p)] == group_of[beam]
                       for p in projected), (beam, projected)


class TestBulk3DSymAcuteBulk:
    """Tests for glide planes given for an acute bulk cell."""

    @fixture(name='leed')
    def fixture_leed(self):
        """Return LEED parameters of an acute bulk with group p3."""
        return dict(ACUTE[_IR], bulkGroup='p3')

    def test_glide_direction(self, leed):
        """Check equal groups for a glide direction, obtuse bulk."""
        acute = dict(leed, bulk3Dsym='m([1, 1])')
        obtuse, to_acute = _rewrite_obtuse(acute)
        obtuse['bulk3Dsym'] = 'm([2, 1])'
        _assert_same_as_obtuse(acute, obtuse, to_acute)

    def test_glide_matrix(self, leed):
        """Check equal groups for glide operations given as matrices."""
        obtuse, to_acute = _rewrite_obtuse(leed)
        obtuse['bulk3Dsym'] = [M21]
        # Operations act on column vectors of beam indices
        acute_op = to_acute.T @ M21 @ np.linalg.inv(to_acute.T)
        acute = dict(leed, bulk3Dsym=[acute_op.round().astype(int)])
        groups = _assert_same_as_obtuse(acute, obtuse, to_acute)
        assert _partition(groups) == _partition(
            _groups(dict(acute, bulk3Dsym='m([1, 1])'))
            )
