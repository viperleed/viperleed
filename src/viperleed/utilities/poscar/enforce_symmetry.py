"""ViPErLEED utility: Enforce Symmetry."""

__authors__ = (
    'Alexandra Mia Imre (@alexmiame)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2024 ViPErLEED developers'
__created__ = '2023-08-03'
__license__ = 'GPLv3+'

from argparse import ArgumentTypeError

from viperleed.calc import symmetry
from viperleed.gui.classes.planegroup import _KNOWN_GROUPS, PlaneGroup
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
        if args.plane_group:
            # As SYMMETRY_FIX in PARAMETERS: findSymmetry then lowers
            # the symmetry and sets the direction of mirrors/glides
            rpars.SYMMETRY_FIX = args.plane_group
        symmetry.findSymmetry(slab, rpars)
        if args.plane_group:
            self._check_reduction(slab, args.plane_group)
        symmetry.enforceSymmetry(slab, rpars)
        return slab

    def _check_reduction(self, slab, requested):
        """Exit with an error if `slab` is not reduced to `requested`.

        findSymmetry keeps the detected group, with a warning, if the
        requested one is not a valid reduction of it. It also keeps the
        detected direction if the requested group is the detected one.
        """
        group = PlaneGroup(requested)
        found = PlaneGroup(slab.foundplanegroup)
        valid = slab.planegroup == group.hermann
        if valid and group.direction and group.hermann == found.hermann:
            # PlaneGroup normalizes directions, e.g., [-1 0] to [1 0]
            valid = group.group == found.group
        if not valid:
            self.parser.error(
                f'Cannot enforce plane group {requested}: it is not a '
                'subgroup of the plane group detected for the slab, '
                f'{slab.foundplanegroup}.'
                )


if __name__ == '__main__':
    SymmetrizeSlabCLI.run_as_script()
