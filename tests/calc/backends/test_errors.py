"""Tests for module errors of viperleed.calc.backends."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-11'
__license__ = 'GPLv3+'

from pytest_cases import parametrize

from viperleed.calc.backends.errors import BackendCheckError
from viperleed.calc.backends.errors import BackendError
from viperleed.calc.backends.errors import UnknownBackendError


@parametrize(exc=(BackendCheckError, UnknownBackendError))
def test_base_class(exc):
    """Check that all exceptions derive from BackendError."""
    assert issubclass(exc, BackendError)
