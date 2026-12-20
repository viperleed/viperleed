"""Tests for module base of viperleed.calc.backends."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

import pytest
from pytest_cases import parametrize

from viperleed.calc.backends import roles as backend_roles
from viperleed.calc.backends.base import Backend
from viperleed.calc.backends.base import DeltasBackend
from viperleed.calc.backends.base import ErrorcalcBackend
from viperleed.calc.backends.base import PhaseshiftsBackend
from viperleed.calc.backends.base import RefcalcBackend
from viperleed.calc.backends.base import SearchBackend
from viperleed.calc.backends.errors import BackendError

# Class attributes of the wrong type, for all backends
_INVALID_ATTRIBUTES = {
    'aliases str': ('aliases', 'alias'),
    'aliases list': ('aliases', ['alias']),
    'aliases not str': ('aliases', ('alias', 1)),
    'name': ('name', 1),
    'out_files str': ('out_files', '*.log'),
    'supp_files list': ('supp_files', ['*.log']),
    'supports_domains': ('supports_domains', 1),
    }


class TestBackend:
    """Tests for the Backend base class."""

    class _Concrete(DeltasBackend):
        """A minimal backend."""

        def run(self, slab, rpars):
            """Do nothing."""

    def test_check(self):
        """Check that by default any calculation is OK."""
        assert self._Concrete().check(rpars=None) is None

    def test_defaults(self):
        """Check the default values of the class attributes."""
        assert not Backend.aliases
        assert not Backend.name
        assert not Backend.out_files
        assert not Backend.supp_files
        assert not Backend.supports_domains

    @parametrize('attr,value',
                 _INVALID_ATTRIBUTES.values(),
                 ids=_INVALID_ATTRIBUTES)
    def test_invalid_attribute(self, attr, value):
        """Check that class attributes of the wrong type are rejected."""
        with pytest.raises(TypeError, match=attr):
            type('Invalid', (self._Concrete,), {attr: value})

    def test_not_a_role(self):
        """Check that backends must derive from the base of a role."""
        with pytest.raises(TypeError, match='role'):
            type('NoRole', (Backend,), {})

    def test_numerical_library(self):
        """Check that the default numerical library does nothing."""
        with self._Concrete().numerical_library() as entered:
            assert entered is None

    def test_role_read_only(self):
        """Check that the role of a backend cannot be changed."""
        backend = self._Concrete()
        assert backend.role == 'deltas'
        with pytest.raises(AttributeError):
            backend.role = 'search'


class TestRoleBackends:
    """Tests for the base classes of each role."""

    _bases = {
        'deltas': DeltasBackend,
        'errorcalc': ErrorcalcBackend,
        'phaseshifts': PhaseshiftsBackend,
        'refcalc': RefcalcBackend,
        'search': SearchBackend,
        }

    @parametrize(base=_bases.values(), ids=_bases)
    def test_abstract(self, base):
        """Check that a backend must implement run."""
        incomplete = type('Incomplete', (base,), {})
        with pytest.raises(TypeError, match='abstract'):
            incomplete()

    @parametrize('role,base', _bases.items(), ids=_bases)
    def test_role(self, role, base, mocker):
        """Check the role of the backends of each base class."""
        assert issubclass(base, Backend)
        # ABC collects the abstract methods when a class is created:
        # clear them rather than patching run, to create an instance
        mocker.patch.object(base, '__abstractmethods__', frozenset())
        assert base().role == role
        assert role in backend_roles.ROLES


class TestSearchBackend:
    """Tests for the SearchBackend class."""

    class _OnlySearch(SearchBackend):
        """A search backend that does not implement superpos."""

        name = 'only_search'

        def run(self, slab, rpars):
            """Do nothing."""

    class _WithSuperpos(_OnlySearch):
        """A search backend that also implements superpos."""

        def superpos(self, slab, rpars):
            """Do nothing."""

    _invalid = {
        **_INVALID_ATTRIBUTES,
        'includes_superpos_and_rfactor': ('includes_superpos_and_rfactor',
                                          'yes'),
        'requires_deltas': ('requires_deltas', 0),
        }

    def test_can_run_superpos(self):
        """Check that implementing superpos is detected."""
        assert not self._OnlySearch.can_run_superpos()
        assert self._WithSuperpos.can_run_superpos()

    def test_does_not_include_superpos_by_default(self):
        """Check that searches leave superpos and R factor alone."""
        assert not SearchBackend.includes_superpos_and_rfactor

    @parametrize('attr,value', _invalid.values(), ids=_invalid)
    def test_invalid_attribute(self, attr, value):
        """Check that attributes of the wrong type are rejected."""
        with pytest.raises(TypeError, match=attr):
            type('Invalid', (self._OnlySearch,), {attr: value})

    def test_requires_deltas_by_default(self):
        """Check that searches need the delta amplitudes by default."""
        assert SearchBackend.requires_deltas

    def test_superpos_not_implemented(self):
        """Check that superpos raises unless implemented."""
        with pytest.raises(BackendError, match='only_search'):
            self._OnlySearch().superpos(slab=None, rpars=None)
