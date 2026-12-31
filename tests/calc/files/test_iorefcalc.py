"""Tests for module iorefcalc of viperleed.calc.files."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

from types import SimpleNamespace

import numpy as np
from pytest_cases import parametrize

from viperleed.calc.files.iorefcalc import refcalc_sizes

_IDEG = {
    'p1': 2,
    'p2': 2,
    'pmm': 2,
    'cmm': 2,
    'p3': 3,
    'p3m1': 3,
    'p31m': 3,
    'p4': 4,
    'p4m': 4,
    'p4g': 4,
    'p6': 3,
    'p6m': 3,
    }


def _stubs(planegroup):
    """Return stand-ins for a Slab and Rparams with a 1x3 superlattice."""
    slab = SimpleNamespace(planegroup=planegroup)
    rpars = SimpleNamespace(SUPERLATTICE=np.diag((1., 3.)),
                            phaseshifts=[None]*7)
    return slab, rpars


@parametrize('planegroup,ideg', _IDEG.items())
def test_refcalc_sizes(planegroup, ideg):
    """Check the sizes for each plane group."""
    sizes = refcalc_sizes(*_stubs(planegroup), beam_numbers=[1, 2, 5, 8])
    assert sizes == (ideg, 1, 3, 4, 7)


def test_refcalc_sizes_without_beams():
    """Check that npun is unknown without the beam numbers."""
    assert refcalc_sizes(*_stubs('p1')).npun is None
