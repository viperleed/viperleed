"""Module helpers of viperleed.tests.calc.utilities.poscar.

Contains definitions shared by the tests of the POSCAR utilities.
"""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-31'
__license__ = 'GPLv3+'

import io

import numpy as np
from pytest_cases import parametrize_with_cases

from viperleed.calc.files import poscar

from ... import poscar_slabs
from ...tags import CaseTag as Tag

# For manufactured cells of order 10 A, allow for float64 round-off
# and rounding of POSCAR coordinates (16 decimal places).
GEOMETRY_ATOL = 1e-12

infoless = parametrize_with_cases('test_slab',
                                  cases=poscar_slabs,
                                  has_tag=Tag.NO_INFO)
with_bulk_properties = parametrize_with_cases('test_case',
                                              cases=poscar_slabs,
                                              has_tag=Tag.BULK_PROPERTIES)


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


def make_slab(*args, **kwargs):
    """Return a slab read from poscar_contents(*args, **kwargs)."""
    # Use the POSCAR reader so atom numbering and Cartesian origins
    # are initialized as they are for the command-line utilities.
    return poscar.read(io.StringIO(poscar_contents(*args, **kwargs)))


def poscar_contents(
    atoms, c_vector=(0, 0, 10), *, a_vector=(2, 0, 0), b_vector=(0, 2, 0),
    scaling=1, mode='Direct'
):
    """Return the text of a POSCAR file.

    Parameters
    ----------
    atoms : dict
        Keys are elements, values are sequences of atom coordinates.
    c_vector, a_vector, b_vector : Sequence, optional
        The unit-cell vectors.
    scaling : float, optional
        The scaling factor in the second line.
    mode : {'Direct', 'Cartesian'}, optional
        The type of the coordinates.

    Returns
    -------
    str
    """
    lines = (
        ('Manufactured slab',),
        (scaling,),
        a_vector,
        b_vector,
        c_vector,
        atoms,
        map(len, atoms.values()),
        (mode,),
        *(position for positions in atoms.values() for position in positions),
    )
    return ''.join(' '.join(map(str, line)) + '\n' for line in lines)
