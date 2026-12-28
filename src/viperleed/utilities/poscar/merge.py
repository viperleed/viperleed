"""ViPErLEED utility: Merge POSCAR files."""

__authors__ = (
    'Alexandra Mia Imre (@alexmiame)',
    'Florian Kraushofer (@fkraushofer)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-08-03'
__license__ = 'GPLv3+'

from copy import deepcopy
from math import isfinite

import numpy as np

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.slab import AtomsTooCloseError
from viperleed.calc.files import poscar
from viperleed.calc.lib import leedbase
from viperleed.cli_base import minimum_length, positive_float
from viperleed.utilities.poscar.base import _PoscarStreamCLI
from viperleed.utilities.poscar.base import combine_slabs


def merge_slabs(slabs, check_collisions=True, eps=1e-5):
    """Return a single slab containing all the atoms from slabs.

    Parameters
    ----------
    slabs : Sequence of Slab
        The slab objects to be merged.
    check_collisions : bool, optional
        Whether collisions between atoms in the merged slab should
        be reported, including in-plane periodic replicas. Atoms may
        come from the same slab or from different ones. Default is
        True.
    eps : float, optional
        Cartesian tolerance (in angstrom) on the distances between
        pairs of atoms to be considered colliding. Default is 1e-5.

    Returns
    -------
    merged_slab : Slab
        A single slab with all the atoms from `slabs`.

    Raises
    ------
    AtomsTooCloseError
        If check_collisions is True, and the merged slab has atoms
        that are not farther apart than `eps`.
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

    merged_slab = combine_slabs(slabs)
    if check_collisions:
        _check_collisions(merged_slab, eps)
    return merged_slab


def _check_collisions(slab, eps):
    """Raise AtomsTooCloseError if atoms in slab are closer than eps."""
    # Use a copy: the changes below are only needed for the check, and
    # should not end up in the POSCAR that we write.
    slab = deepcopy(slab)

    # Periodic images may be missed if the unit cell is very skewed
    _, transform, _ = leedbase.reduceUnitCell(slab.ab_cell.T)
    slab.transform_unit_cell_2d(transform)

    # The check needs layers, which can only be created correctly
    # if all atoms are in the base cell
    slab.collapse_fractional_coordinates()
    slab.create_layers(Rparams())
    slab.check_atom_collisions(eps)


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
            help=(
                'minimum distance (in angstrom) between any two atoms '
                'in the merged slab, including in-plane periodic images, '
                'before a collision is detected. '
                f'Default is {_EPS_COLLISION_DEFAULT}'
            ),
            type=positive_float,
            default=_EPS_COLLISION_DEFAULT,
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
        try:
            return merge_slabs(
                slabs, check_collisions=True, eps=args.eps_collision
            )
        except AtomsTooCloseError:
            self.parser.error(
                'Cannot merge: some atoms are closer than '
                f'{args.eps_collision} angstrom.'
            )
        return None  # Unreachable: parser.error does SystemExit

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
