"""ViPErLEED utility: Enforce Symmetry."""

__authors__ = (
    'Alexandra Mia Imre (@alexmiame)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-08-03'
__license__ = 'GPLv3+'

from argparse import ArgumentTypeError

from viperleed.calc import symmetry
from viperleed.calc.classes.sym_entity import SymPlane
from viperleed.gui.classes.planegroup import _KNOWN_GROUPS
from viperleed.utilities.poscar.base import _PoscarSymmetryCLI


def validate_planegroup(plane_group):
    """Raise ArgumentTypeError if plane_group is not acceptable."""
    if plane_group not in _KNOWN_GROUPS:
        raise ArgumentTypeError(f'Invalid planegroup: {plane_group}')
    return plane_group


class SymmetrizeSlabCLI(_PoscarSymmetryCLI, cli_name='enforce_symmetry'):
    """Symmetrize a slab according to an optionally specified plane group."""

    long_name = 'symmetrize slab'

    def add_parser_arguments(self, parser):
        """Add an optional --plane-group argument."""
        super().add_parser_arguments(parser)
        parser.add_argument(
            '-g', '--plane-group',
            help=('Plane group to enforce instead of the detected one. '
                  'Must be a subgroup of the detected group, as for '
                  'SYMMETRY_FIX. Give ambiguous mirror/glide directions '
                  'in brackets, e.g., "pm[1 0]". Default: the plane group '
                  'detected for the slab.'),
            type=validate_planegroup,
            )

    def process_slab(self, slab, args):
        """Find slab symmetry and symmetrize it according to `args`."""
        rpars = self.prepare_rpars(slab, args)
        requested = args.plane_group
        if requested == 'p1':
            rpars.SYMMETRY_FIX = requested  # Do not reduce the unit cell
        symmetry.findSymmetry(slab, rpars)
        if requested:
            # Use symmetry.setSymmetry rather than rpars.SYMMETRY_FIX.
            # With the latter, findSymmetry writes a PARAMETERS file if
            # the cell is changed.
            symmetry.setSymmetry(slab, rpars, requested)
            self._check_reduction(slab, requested)
        symmetry.enforceSymmetry(slab, rpars)
        return slab

    def _check_reduction(self, slab, requested):
        """Exit with an error if `slab` is not reduced to `requested`.

        setSymmetry only gives a warning if this is not possible, and
        not always if only the direction is wrong.
        """
        found = _group_in_input_cell(slab)
        hermann, *direction = requested.split('[')
        # If cmm is the detected group, its direction is never checked
        unchecked = direction and slab.foundplanegroup == hermann
        if found in (requested, hermann) and not unchecked:
            return
        self.parser.error(
            f'Cannot enforce plane group {requested}: it is not a valid '
            f'reduction of the one detected for the slab, {found}. If it '
            'needs a direction, this may be missing or wrong. Directions '
            'refer to the unit cell of the input POSCAR.'
            )


def _group_in_input_cell(slab):
    """Return the plane group of slab, with its direction (if any).

    The direction refers to the unit cell read from file, which is the
    one that users know. findSymmetry may have changed slab.ab_cell.
    """
    group = slab.planegroup
    if group in _KNOWN_GROUPS:  # No direction needed
        return group
    input_cell = slab.ucell_ori[:2, :2].T
    mirror = SymPlane((0, 0), slab.orisymplane.dir, input_cell, index2=True)
    return f"{group}[{' '.join(str(i) for i in mirror.par)}]"


if __name__ == '__main__':
    SymmetrizeSlabCLI.run_as_script()
