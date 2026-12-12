"""Tests for module backends of viperleed.calc.classes.rparams.special."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-12'
__license__ = 'GPLv3+'

import copy
import pickle

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.backends.errors import UnknownBackendError
from viperleed.calc.backends.tenserleed import TensErLEEDSearch
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.backends import Backends


class TestBackends:
    """Tests for the Backends class."""

    _copies = {
        'copy': copy.copy,
        'deepcopy': copy.deepcopy,
        'pickle': lambda obj: pickle.loads(pickle.dumps(obj)),
        }

    _unknown_role = {
        'init': lambda _: Backends({'not_a_role': 'tenserleed'}),
        'setdefault': lambda b: b.setdefault('not_a_role', 'tenserleed'),
        'setitem': lambda b: b.__setitem__('not_a_role', 'tenserleed'),
        'update': lambda b: b.update(not_a_role='tenserleed'),
        }

    @fixture(name='selected')
    def fixture_selected(self):
        """Return a Backends with a search backend selected."""
        return Backends({'search': 'tenserleed'})

    @parametrize(make_copy=_copies.values(), ids=_copies)
    def test_copy(self, make_copy, selected):
        """Check that copies are still Backends."""
        copied = make_copy(selected)
        assert isinstance(copied, Backends)
        assert copied == selected

    def test_default(self):
        """Check that the default of BACKEND is a Backends."""
        assert isinstance(Rparams().BACKEND, Backends)

    def test_get_backend(self, selected):
        """Check that an instance of the selected backend is made."""
        assert isinstance(selected.get_backend('search'), TensErLEEDSearch)

    def test_get_backend_selected_fake(self, fake_backend):
        """Check that a third-party backend selected can be made."""
        backend_cls = fake_backend('deltas')
        selected = Backends({'deltas': 'fake'})
        assert isinstance(selected.get_backend('deltas'), backend_cls)

    def test_get_class(self, selected):
        """Check the class of the backend selected."""
        assert selected.get_class('search') is TensErLEEDSearch

    def test_get_class_unknown_role(self, selected):
        """Check complaints about a role that does not exist."""
        with pytest.raises(ValueError):
            selected.get_class('not_a_role')

    def test_init_kwargs(self):
        """Check that roles can be given as keyword arguments."""
        assert Backends(search='tenserleed') == {'search': 'tenserleed'}

    def test_not_available(self):
        """Check complaints about a backend that is not installed."""
        selected = Backends({'search': 'does_not_exist'})
        with pytest.raises(UnknownBackendError):
            selected.get_class('search')

    def test_not_selected(self, selected):
        """Check complaints about a role without a backend."""
        with pytest.raises(UnknownBackendError, match='No deltas backend'):
            _ = selected['deltas']
        with pytest.raises(UnknownBackendError, match='No deltas backend'):
            selected.get_backend('deltas')

    def test_not_selected_dict_methods(self, selected):
        """Check that other lookups of a missing role are those of dict."""
        assert 'deltas' not in selected
        assert selected.get('deltas') is None

    def test_preset_unknown_role(self):
        """Check that a mistyped role in a preset is not ignored."""
        rpars = Rparams()
        with pytest.raises(ValueError, match='serch'):
            rpars.update({'BACKEND': {'serch': 'tenserleed'}})

    def test_setdefault(self, selected):
        """Check that setdefault selects only missing roles."""
        assert selected.setdefault('search', 'other') == 'tenserleed'
        assert selected.setdefault('deltas', 'other') == 'other'
        assert selected['deltas'] == 'other'

    @parametrize(select=_unknown_role.values(), ids=_unknown_role)
    def test_unknown_role(self, select, selected):
        """Check that only known roles can be selected."""
        with pytest.raises(ValueError, match='Unknown backend role'):
            select(selected)
        assert 'not_a_role' not in selected
