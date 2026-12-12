"""Module tenserleed of viperleed.calc.backends.

The built-in TensErLEED backends for reference calculation, delta
amplitudes, structure search (including superpos), and error
calculation. They are thin wrappers around the functions in
viperleed.calc.sections. Those functions also take care of
calculations with multiple structural domains.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from viperleed.calc.backends.base import DeltasBackend
from viperleed.calc.backends.base import ErrorcalcBackend
from viperleed.calc.backends.base import RefcalcBackend
from viperleed.calc.backends.base import SearchBackend
from viperleed.calc.sections import deltas
from viperleed.calc.sections import errorcalc
from viperleed.calc.sections import refcalc
from viperleed.calc.sections import search
from viperleed.calc.sections import superpos


_NAME = 'tenserleed'


class TensErLEEDDeltas(DeltasBackend):
    """Delta amplitudes calculated with TensErLEED."""

    name = _NAME
    supports_domains = True

    def run(self, slab, rpars):
        """Calculate delta amplitudes with TensErLEED."""
        deltas.deltas(slab, rpars)


class TensErLEEDErrorcalc(ErrorcalcBackend):
    """Error calculation with TensErLEED delta amplitudes and superpos.

    The errors are calculated from the delta amplitudes and superpos
    of TensErLEED, independently of the backends selected for these
    other roles.
    """

    name = _NAME
    # The error calculation reports itself that it does not yet
    # support multiple domains: keep it so rather than stopping
    # before any section runs.
    supports_domains = True

    def run(self, slab, rpars):
        """Run the TensErLEED error calculation."""
        errorcalc.errorcalc(slab, rpars)


class TensErLEEDRefcalc(RefcalcBackend):
    """Reference calculations with TensErLEED."""

    name = _NAME
    supports_domains = True

    def run(self, slab, rpars, parent_dir=None):
        """Run a TensErLEED reference calculation."""
        # Without parent_dir, refcalc uses its own default
        kwargs = {} if parent_dir is None else {'parent_dir': parent_dir}
        refcalc.refcalc(slab, rpars, **kwargs)


class TensErLEEDSearch(SearchBackend):
    """Structure search and superpos with TensErLEED."""

    name = _NAME
    supports_domains = True

    def run(self, slab, rpars):
        """Run a TensErLEED structure search."""
        search.search(slab, rpars)

    def superpos(self, slab, rpars):
        """Run the TensErLEED superpos calculation."""
        superpos.superpos(slab, rpars)
