"""Module roles of viperleed.calc.backends.

Defines the names of the roles that backends can play, i.e., of the
steps of a viperleed.calc run that can be performed by different
implementations. Users give these names in the BACKEND parameter.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-11'
__license__ = 'GPLv3+'

DELTAS = 'deltas'
ERRORCALC = 'errorcalc'
PHASESHIFTS = 'phaseshifts'
REFCALC = 'refcalc'
SEARCH = 'search'

# Roles whose backends run separately for each structural domain, with
# the Rparams of that domain. Backends of all other roles run with the
# Rparams of the main calculation, and handle all domains themselves.
PER_DOMAIN_ROLES = (
    PHASESHIFTS,
    )

# All the roles, in the order in which they are first used in a run
ROLES = (
    PHASESHIFTS,
    REFCALC,
    DELTAS,
    SEARCH,
    ERRORCALC,
    )
