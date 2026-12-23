"""Shared constants for the POSCAR utility tests."""

__authors__ = ('Alexandra M. Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

# For manufactured cells of order 10 A, allow for float64 round-off
# and rounding of POSCAR coordinates (16 decimal places).
GEOMETRY_ATOL = 1e-12
