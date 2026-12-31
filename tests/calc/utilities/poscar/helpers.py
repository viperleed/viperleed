"""Module helpers of viperleed.tests.calc.utilities.poscar.

Contains definitions shared by the tests of the POSCAR utilities.
"""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-31'
__license__ = 'GPLv3+'

import numpy as np

# For manufactured cells of order 10 A, allow for float64 round-off
# and rounding of POSCAR coordinates (16 decimal places).
GEOMETRY_ATOL = 1e-12


def assert_allclose(actual, expected, atol=GEOMETRY_ATOL, rtol=0, **kwargs):
    """Check that two arrays are equal, except for round-off."""
    np.testing.assert_allclose(
        actual, expected, atol=atol, rtol=rtol, **kwargs
    )


def cartesian_positions(slab):
    """Return the Cartesian positions of the atoms in slab, one per row.

    The coordinate frame is the one of the unit cell, unlike for
    atom.cartpos, where z is flipped.
    """
    return np.array([slab.ucell @ atom.pos for atom in slab])
