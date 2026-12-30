"""Module errors of viperleed.calc.backends.

Defines the exceptions related to the backends of viperleed.calc.
They are part of the plugin API: see the "Plugins" page of the
documentation.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-11'
__license__ = 'GPLv3+'


class BackendError(Exception):
    """Base class for all errors related to calc backends."""


class BackendCheckError(BackendError):
    """A backend cannot be used for the current calculation."""


class UnknownBackendError(BackendError):
    """No usable backend is registered with a given name."""
