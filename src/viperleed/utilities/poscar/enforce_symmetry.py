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
        requested = args.plane_group or ''
        has_direction = '[' in requested
        if not has_direction:
            # As in PARAMETERS: findSymmetry then lowers the symmetry
            rpars.SYMMETRY_FIX = requested
        symmetry.findSymmetry(slab, rpars)
        if has_direction:
            # Do not use SYMMETRY_FIX: if findSymmetry changes the cell,
            # it converts the direction and writes it to PARAMETERS
            symmetry.setSymmetry(slab, rpars, requested)
        if requested:
            self._check_reduction(slab, requested)
        symmetry.enforceSymmetry(slab, rpars)
        return slab

    def _check_reduction(self, slab, requested):
        """Exit with an error if `slab` is not reduced to `requested`.

        findSymmetry keeps the detected group, with a warning, if the
        requested one is not a valid reduction of it. Also, it does not
        always complain if only the direction is wrong.
        """
        found = _group_in_input_cell(slab)
        hermann, *direction = requested.split('[')
        # If cmm is the detected group, its direction is never checked
        unchecked = direction and slab.foundplanegroup == hermann
        if found in (requested, hermann) and not unchecked:
            return
        error = (f'Cannot enforce plane group {requested}: it is not a valid '
                 'reduction of the plane group detected for the slab, '
                 f'{found}.')
        if any(group.startswith(f'{hermann}[') for group in _KNOWN_GROUPS):
            error += (' The direction may be missing or wrong. Directions '
                      'refer to the unit cell of the input POSCAR.')
        self.parser.error(error)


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
