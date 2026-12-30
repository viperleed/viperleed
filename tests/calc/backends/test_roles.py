"""Tests for module roles of viperleed.calc.backends."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-11'
__license__ = 'GPLv3+'

from viperleed.calc.backends import roles as backend_roles


def test_per_domain_roles():
    """Check that roles run for each domain are known roles."""
    assert set(backend_roles.PER_DOMAIN_ROLES) <= set(backend_roles.ROLES)


def test_roles_unique():
    """Check that ROLES contains no duplicates."""
    assert len(set(backend_roles.ROLES)) == len(backend_roles.ROLES)
