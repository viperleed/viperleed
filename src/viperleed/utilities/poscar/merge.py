"""ViPErLEED utility: Merge POSCAR files."""

__authors__ = (
    'Alexandra Mia Imre (@alexmiame)',
    'Florian Kraushofer (@fkraushofer)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2024 ViPErLEED developers'
__created__ = '2023-08-03'
__license__ = 'GPLv3+'

from itertools import product
from math import ceil, isfinite

import numpy as np
from scipy.spatial import cKDTree

from viperleed.calc.classes.atom import Atom
from viperleed.calc.files import poscar
from viperleed.cli_base import minimum_length, positive_float
from viperleed.utilities.poscar.base import _PoscarStreamCLI


def merge_slabs(slabs, check_collisions=True, eps=1e-5):
    """Return a single slab containing all the atoms from slabs.

    Parameters
    ----------
    slabs : Sequence of Slab
        The slab objects to be merged.
    check_collisions : bool, optional
        Whether collisions between atoms in the slabs to be merged
        should be reported, including in-plane periodic replicas.
        Default is True.
    eps : float, optional
        Cartesian tolerance (in angstrom) on the distances between
        pairs of atoms to be considered colliding. Default is 1e-5.

    Returns
    -------
    merged_slab : Slab
        A single slab with all the atoms from `slabs`.

    Raises
    ------
    RuntimeError
        If check_collisions is True, and there are atoms closer
        than `eps` when merging `slabs`.
    ValueError
        If collision checking is enabled and `eps` is not positive and
        finite.

    Notes
    -----
    The output uses the unit cell of the first slab and preserves the
    fractional coordinates of all input atoms. Layer, site, symmetry,
    and displacement information must be recalculated for the combined
    structure.
    """
    if check_collisions and (not isfinite(eps) or eps <= 0):
        raise ValueError('Collision tolerance must be positive and finite.')

    first_slab = slabs[0]
    merged_slab = type(first_slab)()
    merged_slab.ucell = first_slab.ucell.copy()
    merged_slab.ucell_ori = merged_slab.ucell.copy()
    merged_slab.poscar_scaling = first_slab.poscar_scaling
    # Keep the declared element order of the input POSCARs,
    # independently of any sorting of their atom lists.
    merged_slab.n_per_elem = dict.fromkeys(
        (el for slab in slabs for el in slab.elements), 0
    )

    for slab in slabs:
        if check_collisions and merged_slab.n_atoms and slab.n_atoms:
            _check_collisions(merged_slab, slab, eps)
        for atom in slab:
            new_atom = Atom(
                atom.el, atom.pos.copy(), merged_slab.n_atoms + 1, merged_slab
            )
            merged_slab.atlist.append(new_atom)

    merged_slab.update_element_count()
    merged_slab.update_atom_numbers()
    merged_slab.update_cartesian_from_fractional()
    return merged_slab


def _check_collisions(merged_slab, slab, eps):
    """Check collisions including in-plane periodic images."""
    ucell = merged_slab.ucell

    def _cartesian(slab_to_check):
        # atom.cartpos has a different surface-relative origin in each
        # slab. Fold a and b only, in the common output-cell frame.
        fractional = np.array([atom.pos for atom in slab_to_check])
        fractional[:, :2] %= 1
        return fractional @ ucell.T

    tree = cKDTree(_cartesian(merged_slab))
    slab_cart = _cartesian(slab)

    # Bound the image indices using the dual lattice vectors. If
    # a Cartesian separation is < eps, each corresponding fractional
    # component is < eps times the norm of its reciprocal vector.
    # The folded fractional differences in a and b are already in
    # (-1, 1). Thus ceil(eps * norm) bounds the required integer shifts,
    # including for a non-reduced, skewed unit cell.
    reciprocal_ab = np.linalg.solve(ucell.T, np.eye(3)[:, :2])
    limits = [
        ceil(bound) for bound in eps * np.linalg.norm(reciprocal_ab, axis=0)
    ]
    image_indices = product(*(range(-n, n + 1) for n in limits))
    for offset in image_indices:
        displacement = ucell[:, :2] @ offset
        distances, _ = tree.query(
            slab_cart + displacement, distance_upper_bound=eps
        )
        if np.any(distances < eps):
            message = ('Distance between atoms in different slabs is '
                       f'smaller than eps={eps}.')
            raise RuntimeError(message)


_EPS_CELL_DEFAULT = 1e-3
_EPS_COLLISION_DEFAULT = 0.1


class MergePoscarsCLI(_PoscarStreamCLI, cli_name='merge'):
    """Merge two or more POSCAR files into one."""

    long_name = 'merge POSCAR files'

    def add_parser_arguments(self, parser):
        """Add positional list of files and optional arguments."""
        # This version of the overridden add_parser_arguments is
        # a bit tedious: we do not want to have a single stdin as
        # an input stream, but still want to support:
        # (1) the base arguments of ViPErLEEDCLI: we do this via
        #     super, skipping _PoscarStreamCLI in the inheritance
        super(_PoscarStreamCLI, self).add_parser_arguments(parser)
        # (2) the verbose option for the logger.
        self.add_verbose_option(parser)
        parser.add_argument('files', nargs='+', action=minimum_length(2))
        parser.add_argument(
            '--eps-cell',
            help=('maximum element-wise allowed difference in lattice '
                  'parameters (in angstrom) between the unit cells of '
                  'the POSCAR files to be merged. Default is '
                  f'{_EPS_CELL_DEFAULT:g}'),
            type=positive_float,
            default=_EPS_CELL_DEFAULT,
            )
        parser.add_argument(
            '--eps-collision',
            help=('minimum distance (in angstrom) between atoms in '
                  'different slabs, including in-plane periodic images, '
                  'before a collision is detected. '
                  f'Default is {_EPS_COLLISION_DEFAULT}'),
            type=positive_float,
            default=_EPS_COLLISION_DEFAULT
            )
        # (3) an output stream, defaulting to stdout.
        self.add_outfile_argument(parser)

    # DISABLE: the positional argument is renamed to slabs on purpose
    # as this makes it clearer that this method expects multiple slabs,
    # in contrast with the one of the base class. This also will raise
    # if anyone should pass it along as a named argument.
    # pylint: disable-next=arguments-renamed
    def process_slab(self, slabs, args):
        """Merge slabs into a new one."""
        return merge_slabs(slabs,
                           check_collisions=True,
                           eps=args.eps_collision)

    def read_poscar(self, args):
        """Read POSCAR files, checking that they are consistent."""
        slabs = [poscar.read(file) for file in args.files]

        # Check that all pairs of unit cells match within the tolerance
        for i, slab in enumerate(slabs[:-1]):
            this_ucell = slab.ucell
            other_ucells = [other_slab.ucell for other_slab in slabs[i:]]
            if not np.allclose(other_ucells, this_ucell,
                               atol=args.eps_cell, rtol=0):
                self.parser.error('Files do not have the same unit cell. '
                                  'Use --eps-cell to increase tolerance.')
        return slabs


if __name__ == '__main__':
    MergePoscarsCLI.run_as_script()
