"""ViPErLEED utility: Rescale cell.

This utility takes a slab in POSCAR format and rescales the unit cell.
"""

__authors__ = (
    'Alexandra Mia Imre (@alexmiame)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2024 ViPErLEED developers'
__created__ = '2023-08-03'
__license__ = 'GPLv3+'

import io

import numpy as np

from viperleed.calc.files import poscar
from viperleed.cli_base import length_choices, positive_float
from viperleed.utilities.poscar.base import _PoscarStreamCLI


class RescaleCellCLI(_PoscarStreamCLI, cli_name='rescale_cell'):
    """Apply scaling factors to the unit cell of a POSCAR."""

    long_name = 'rescale unit cell'

    def add_parser_arguments(self, parser):
        """Add mandatory scaling factor(s) argument."""
        super().add_parser_arguments(parser)
        parser.add_argument(
            'scaling',
            help=(
                'One or three positive, finite factors for the unit cell. '
                'If three values are given, the scaling factors are applied '
                'to the a, b, and c vectors, respectively. If only one value '
                'is given, an isotropic scaling is applied.'
            ),
            type=positive_float,
            nargs='+',
            action=length_choices(1, 3),
        )

    def process_slab(self, slab, args):
        """Return the slab with its unit cell scaled as requested."""
        with np.errstate(over='ignore', invalid='ignore'):
            new_cell = slab.ucell * args.scaling
        if not np.isfinite(new_cell).all():
            self.parser.error('Scaling would produce a non-finite unit cell.')
        # Positive factors cannot flip the handedness. Singular or
        # unrepresentable results are caught by write_output.
        try:
            slab.apply_scaling(*args.scaling)
        except ValueError as exc:  # A factor too small for apply_scaling
            self.parser.error(f'Cannot scale unit cell: {exc}')
        return slab

    def write_output(self, processed_slab, args):
        """Validate the serialized POSCAR before opening the output."""
        with io.StringIO() as contents:
            try:
                with np.errstate(
                    over='raise', invalid='raise', divide='raise'
                ):
                    poscar.write(processed_slab, filename=contents)
                    contents.seek(0)
                    written_slab = poscar.read(contents)
            except (poscar.POSCARError, ValueError, FloatingPointError) as exc:
                self.parser.error(f'Cannot write a valid scaled POSCAR: {exc}')

            self._validate_written_slab(processed_slab, written_slab)
            with args.outfile as outfile:
                outfile.write(contents.getvalue())

    def _validate_written_slab(self, slab, written):
        """Check that the written cell retains the scaled geometry.

        Overflow while writing or reading raises FloatingPointError
        in write_output, so `written.ucell` is finite here.
        """
        sign, log_volume = np.linalg.slogdet(written.ucell)
        if sign == 0 or not np.isfinite(log_volume):
            self.parser.error('Scaling would produce a singular unit cell.')
        if sign != np.linalg.slogdet(slab.ucell)[0]:
            self.parser.error('Scaling would change the unit-cell handedness.')

        # Allow float64 and POSCAR decimal serialization round-off.
        if written.poscar_scaling != slab.poscar_scaling or not np.allclose(
            written.ucell, slab.ucell, atol=1e-12, rtol=1e-12
        ):
            self.parser.error(
                'Writing the scaled POSCAR would lose cell precision.'
            )


if __name__ == '__main__':
    RescaleCellCLI.run_as_script()
