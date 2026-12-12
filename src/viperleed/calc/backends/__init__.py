"""Package backends of viperleed.calc.

The steps of a viperleed.calc run that can be performed by different
implementations are called roles: phase-shift calculation, reference
calculation, delta amplitudes, structure search (including superpos),
and error calculation. An
implementation of a role is a backend. Users select one backend per
role with the BACKEND parameter.

Backends are registered as entry points with key
'calc.backend.<role>.<name>' (see viperleed.plugins). The built-in
ones, registered in the same way by viperleed itself, are in modules
tenserleed and eeasisss. Third-party plugins can provide others.

The base classes of the backends (in module base), and the exceptions
(in module errors), are part of the plugin API: see the "Plugins" page
of the documentation.

Modules
-------
base
    The base classes of backends, one for each role.
eeasisss
    The built-in backends for phase shifts.
errors
    The exceptions related to backends.
registry
    Functions for finding, checking, and running the backends.
tenserleed
    The built-in TensErLEED backends.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'
