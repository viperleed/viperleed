"""Module cases_bulk_stacking of viperleed.tests.calc.symmetry.

Defines pytest cases of hand-made bulk slabs made of stacked
hexagonal layers. Each case returns a bulk slab, the Rparams to
use for it, and a TestInfo with the expected in-cell plane group
(as found by a symmetry search with bulk=False), bulk plane group
(bulk=True), screw axes, and number of glide planes.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-07'
__license__ = 'GPLv3+'

import numpy as np

from viperleed.calc.classes.atom import Atom
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.slab import BulkSlab

from ..testinfo import TestInfo


_HEX_CELL = 2.5 * np.array(((1, 0), (-0.5, 3**0.5 / 2)))
_LAYER_DIST = 2.0
_A_SITE = (0, 0)
_B_SITE = (1/3, 2/3)
# In-plane component of c that makes the stacking ABC, in
# fractions of the primitive hexagonal cell
_ABC_SHIFT = np.array(_B_SITE)
_NI3AL_LAYER = (
    ('Al', (0, 0)),
    ('Ni', (0.5, 0)),
    ('Ni', (0, 0.5)),
    ('Ni', (0.5, 0.5)),
    )


class StackedBulk:
    """Builder of a hexagonal bulk slab from stacked layers."""

    def __init__(self, c_shift=(0, 0), n_cell=1):
        """Initialize an empty stack.

        Parameters
        ----------
        c_shift : Sequence, optional
            In-plane component of the c vector, in fractions
            of the primitive hexagonal cell. Default is (0, 0).
        n_cell : int, optional
            Size of the in-plane cell, in units of the primitive
            one. Default is 1.
        """
        self._c_shift = c_shift
        self._ab_cell = _HEX_CELL * n_cell
        self._layers = []

    def add_layer(self, *atoms):
        """Add a layer on top of the stack.

        Parameters
        ----------
        *atoms : tuple
            Each atom is an (element, fractional_ab) pair. The
            layers are spaced evenly, starting at height zero.

        Returns
        -------
        self : StackedBulk
        """
        self._layers.append(atoms)
        return self

    def build(self):
        """Return a BulkSlab and Rparams for the layers added."""
        c_vec = np.array([*np.dot(self._c_shift, _HEX_CELL),
                          _LAYER_DIST * len(self._layers)])
        slab = BulkSlab()
        slab.ucell = np.column_stack(
            ((*self._ab_cell[0], 0), (*self._ab_cell[1], 0), c_vec)
            )
        slab.ucell_ori = slab.ucell.copy()
        atoms = []
        for i_layer, layer in enumerate(self._layers):
            for element, frac_ab in layer:
                cart = (*np.dot(frac_ab, self._ab_cell),
                        i_layer * _LAYER_DIST)
                frac = np.linalg.solve(slab.ucell, cart)
                atoms.append(Atom(element, frac, len(atoms) + 1, slab))
        slab.atlist.extend(atoms)
        slab.update_element_count()
        rpars = Rparams()
        rpars.BULK_REPEAT = c_vec.copy()
        slab.full_update(rpars)
        return slab, rpars


def _with_info(slab_and_rpars, in_cell_group, bulk_group, screws, n_glides):
    """Return slab, rpars, and a TestInfo with the bulk group.

    Parameters
    ----------
    slab_and_rpars : tuple
        The BulkSlab and Rparams, as returned by StackedBulk.build.
    in_cell_group : str
        Plane group of the layers in one bulk cell, i.e., of a
        symmetry search without bulk=True.
    bulk_group : str
        Plane group of the 3D bulk, i.e., of a symmetry search
        with bulk=True. Stored as BulkInfo.plane_group only if
        it differs from in_cell_group.
    screws : Sequence
        Rotation orders of the bulk screw axes.
    n_glides : int
        Number of bulk glide planes.

    Returns
    -------
    slab : BulkSlab
    rpars : Rparams
    info : TestInfo
    """
    info = TestInfo()
    info.symmetry.hermann = in_cell_group
    info.bulk.set(screw_orders=set(screws), n_glide_planes=n_glides)
    if bulk_group != in_cell_group:
        info.bulk.plane_group = bulk_group
    return (*slab_and_rpars, info)


class CaseStackedBulks:
    """Hand-made bulk slabs of stacked hexagonal layers.

    The bulk plane group must account for the 3D stacking of
    the layers, i.e., for the in-plane component of the bulk
    repeat vector, not only for the layers in one bulk cell.
    """

    def case_fcc111(self):
        """One atom per layer, ABC (fcc(111)): doubled before search."""
        stack = StackedBulk(_ABC_SHIFT)
        stack.add_layer(('Ni', _A_SITE))
        return _with_info(stack.build(), 'p6m', 'p3m1', (), 0)

    def case_hcp0001(self):
        """AB (hcp(0001)), vertical c: two layers per cell."""
        stack = StackedBulk()
        stack.add_layer(('Ni', _A_SITE))
        stack.add_layer(('Ni', _B_SITE))
        return _with_info(stack.build(), 'p3m1', 'p3m1', (2,), 3)

    def case_ni3al111(self):
        """One 2x2 Ni3Al layer per cell, ABC (as Al2O3/NiAl(111))."""
        # ABC, plus one primitive vector: this moves the Al atom
        # of the next layer to another site of the 2x2 cell
        stack = StackedBulk(_ABC_SHIFT + (1, 0), n_cell=2)
        stack.add_layer(*_NI3AL_LAYER)
        return _with_info(stack.build(), 'p6m', 'p3m1', (), 0)

    def case_two_layers_abc(self):
        """Two layers on the same site per cell, ABC."""
        stack = StackedBulk(_ABC_SHIFT)
        stack.add_layer(('Ni', _A_SITE))
        stack.add_layer(('Al', _A_SITE))
        return _with_info(stack.build(), 'p6m', 'p3m1', (), 0)

    def case_three_layers_abc(self):
        """Three layers on the same site per cell, ABC."""
        stack = StackedBulk(_ABC_SHIFT)
        stack.add_layer(('Ni', _A_SITE))
        stack.add_layer(('Al', _A_SITE))
        stack.add_layer(('Ni', _A_SITE))
        return _with_info(stack.build(), 'p6m', 'p3m1', (), 0)
