"""Tests for the LMAX checks of Rparams.updateDerivedParams.

The i-th phase shift of each block is the one of angular momentum
L = i. These tests check that both the automatic LMAX from
PHASESHIFT_EPS and the warning about large phase shifts beyond a
user-given LMAX use this convention (see #203).
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-24'
__license__ = 'GPLv3+'

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.rparams.defaults import DEFAULTS
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.energy_range import TheoEnergies
from viperleed.calc.classes.rparams.special.l_max import LMax
from viperleed.calc.lib.leedbase import HARTREE_TO_EV
from viperleed.calc.lib.version import Version

N_VALUES = 21  # Up to L = 20, beyond the supported LMAX of 18
LARGE_PHASESHIFT = 0.5
# Largest L with a large phase shift at each phase-shift energy (eV)
L_LARGEST_AT_ENERGY = {50: 9, 100: 12, 150: 15}
WARNING = 'large phaseshift values being ignored'


def _phaseshifts_up_to(l_largest, energy=100):
    """Return phase shifts of two blocks, large up to `l_largest`."""
    site_ps = ([LARGE_PHASESHIFT] * (l_largest + 1)
               + [0.0] * (N_VALUES - l_largest - 1))
    small_ps = [0.0] * N_VALUES
    return [(energy / HARTREE_TO_EV, [small_ps, site_ps])]


def _phaseshifts_at_energies(l_largest_at_energy):
    """Return phase shifts at multiple energies (eV)."""
    return [
        _phaseshifts_up_to(l_largest, energy)[0]
        for energy, l_largest in l_largest_at_energy.items()
        ]


@fixture(name='rpars')
def fixture_rpars(tmp_path):
    """Return Rparams for updateDerivedParams, with phase shifts."""
    rpars = Rparams()
    rpars.TENSOR_INDEX = 1
    rpars.paths.tensorleed = tmp_path
    rpars.TL_VERSION = Version('2.0.0')
    rpars.V0_REAL = [1.0, 0.0, 0.0, 0.0]
    rpars.fileLoaded['PHASESHIFTS'] = True
    return rpars


@parametrize(l_largest=(7, 10))
def test_automatic_lmax(rpars, l_largest):
    """Check that LMAX is the largest L with a large phase shift."""
    rpars.phaseshifts = _phaseshifts_up_to(l_largest)
    # pylint: disable-next=protected-access
    assert rpars._infer_lmax_from_phaseshifts() == l_largest


@parametrize(l_largest=(18, 19, 20))
def test_automatic_lmax_clipped(rpars, l_largest):
    """Check that the automatic LMAX is at most 18."""
    rpars.phaseshifts = _phaseshifts_up_to(l_largest)
    # pylint: disable-next=protected-access
    assert rpars._infer_lmax_from_phaseshifts() == 18


@parametrize('l_largest,expect', ((3, (3, 6)),     # Below the minimum
                                  (6, (6, 6)),     # At the minimum
                                  (10, (6, 10)),
                                  (19, (6, 18))),  # Above the maximum
             ids=('L=3', 'L=6', 'L=10', 'L=19'))
def test_automatic_lmax_derived(rpars, l_largest, expect):
    """Check LMAX from updateDerivedParams when the user gives none."""
    rpars.phaseshifts = _phaseshifts_up_to(l_largest)
    rpars.updateDerivedParams()
    assert (rpars.LMAX.min, rpars.LMAX.max) == expect


@parametrize('l_largest,warns', ((8, False), (9, True)),
             ids=('L=LMAX', 'L=LMAX+1'))
def test_warn_large_phaseshift_ignored(rpars, l_largest, warns, caplog):
    """Check the warning for large phase shifts beyond a given LMAX."""
    rpars.LMAX = LMax(6, 8)
    rpars.phaseshifts = _phaseshifts_up_to(l_largest)
    rpars.updateDerivedParams()
    assert (WARNING in caplog.text) is warns
    if warns:
        assert 'L=9 at 100.00 eV' in caplog.text
        assert rpars.halt >= 1


def test_warn_largest_ignored_value(rpars, caplog):
    """Check that the warning reports the largest ignored value."""
    rpars.LMAX = LMax(6, 8)
    small_ps = [0.0] * N_VALUES
    first_ps, second_ps = small_ps.copy(), small_ps.copy()
    first_ps[9] = 0.3
    second_ps[10] = LARGE_PHASESHIFT
    rpars.phaseshifts = [(100 / HARTREE_TO_EV, [first_ps, second_ps])]
    rpars.updateDerivedParams()
    expect = f'highest value: {LARGE_PHASESHIFT} for L=10 at 100.00 eV'
    assert expect in caplog.text


@parametrize('theo_max,energy',
             ((75, 100),    # Between two energies: next one above
              (100, 150),   # On an energy: the one strictly above
              (20, 50),     # Below all energies: the first one
              (200, 150),   # Above all energies: the last one
              (None, 150),  # Not set: the last one
              ),
             ids=('between', 'on-energy', 'below-all', 'above-all', 'unset'))
def test_automatic_lmax_energy(rpars, theo_max, energy):
    """Check which phase-shift energy is used to find LMAX."""
    rpars.phaseshifts = _phaseshifts_at_energies(L_LARGEST_AT_ENERGY)
    if theo_max is not None:
        rpars.THEO_ENERGIES = TheoEnergies(20, theo_max, 3)
    # pylint: disable-next=protected-access
    assert rpars._infer_lmax_from_phaseshifts() == L_LARGEST_AT_ENERGY[energy]


@parametrize('lmax,theo_max,energy',
             ((13, 75, None),       # Up to L=12 at 100 eV: no warning
              (13, 200, '150.00'),  # Up to L=15 at 150 eV
              (8, 75, '100.00'),
              (8, 200, '150.00')),
             ids=('L13-between', 'L13-above-all',
                  'L8-between', 'L8-above-all'))
def test_warn_large_phaseshift_energy(rpars, lmax, theo_max, energy, caplog):
    """Check that the warning uses and names the right energy."""
    rpars.LMAX = LMax(6, lmax)
    rpars.phaseshifts = _phaseshifts_at_energies(L_LARGEST_AT_ENERGY)
    rpars.THEO_ENERGIES = TheoEnergies(20, theo_max, 3)
    rpars.updateDerivedParams()
    warns = energy is not None
    assert (WARNING in caplog.text) is warns
    assert (f'at {energy} eV' in caplog.text) is warns


@parametrize('value,warns',
             ((DEFAULTS['PHASESHIFT_EPS']['r'], False),
              (DEFAULTS['PHASESHIFT_EPS']['r'] + 0.01, True),
              (0.05, False)),
             ids=('at-threshold', 'above-threshold', 'below-threshold'))
def test_warn_threshold(rpars, value, warns, caplog):
    """Check that only phase shifts above 'rough' PHASESHIFT_EPS warn.

    A user PHASESHIFT_EPS much finer than the threshold does not
    change which values warn.
    """
    rpars.LMAX = LMax(6, 8)
    rpars.PHASESHIFT_EPS = 0.001
    site_ps = [0.0] * N_VALUES
    site_ps[9] = value
    rpars.phaseshifts = [(100 / HARTREE_TO_EV, [site_ps])]
    rpars.updateDerivedParams()
    assert (WARNING in caplog.text) is warns
