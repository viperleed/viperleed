"""Module eeasisss of viperleed.calc.backends.

The built-in backend that calculates phase shifts with EEASiSSS by
J. Rundgren. It is a thin wrapper around a function in module
viperleed.calc.psgen. EEASiSSS comes with the viperleed-tensorleed
repository, together with (but not as part of) TensErLEED.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from viperleed.calc import psgen
from viperleed.calc.backends.base import PhaseshiftsBackend


class EEASiSSSPhaseshifts(PhaseshiftsBackend):
    """Phase shifts from EEASiSSS."""

    name = 'eeasisss'

    def run(self, slab, rpars):
        """Calculate phase shifts with EEASiSSS."""
        return psgen.runPhaseshiftGen_old(
            slab,
            rpars,
            psgensource=_eeasisss_executable(rpars),
            excosource='seSernelius',
            atdenssource='atom_density_files',
            )


def _eeasisss_executable(rpars):
    """Return the name of the EEASiSSS executable."""
    tensorleed = rpars.paths.tensorleed
    # Check for old executable. Used to be called EEASiSSS.x
    if (not (tensorleed / 'eeasisss').is_file()
            and (tensorleed / 'EEASiSSS.x').is_file()):
        return 'EEASiSSS.x'
    # Let psgen catch the error if neither executable is found
    return 'eeasisss'
