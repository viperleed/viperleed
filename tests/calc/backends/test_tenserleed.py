"""Tests for module tenserleed of viperleed.calc.backends."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from pathlib import Path

from pytest_cases import parametrize

from viperleed.calc.backends.tenserleed import TensErLEEDDeltas
from viperleed.calc.backends.tenserleed import TensErLEEDErrorcalc
from viperleed.calc.backends.tenserleed import TensErLEEDRefcalc
from viperleed.calc.backends.tenserleed import TensErLEEDSearch
from viperleed.plugins import api as plugins_api

_SECTIONS = 'viperleed.calc.sections'


class TestTensErLEEDBackends:
    """Tests for the attributes and registration of all backends."""

    _backends = {
        'deltas': TensErLEEDDeltas,
        'errorcalc': TensErLEEDErrorcalc,
        'refcalc': TensErLEEDRefcalc,
        'search': TensErLEEDSearch,
        }

    @parametrize('role,backend_cls', _backends.items(), ids=_backends)
    def test_attributes(self, role, backend_cls):
        """Check the class attributes of the TensErLEED backends."""
        assert backend_cls().role == role
        assert backend_cls.name == 'tenserleed'
        assert not backend_cls.aliases
        assert backend_cls.supports_domains

    @parametrize('role,backend_cls', _backends.items(), ids=_backends)
    def test_registered(self, role, backend_cls):
        """Check the entry points of the TensErLEED backends."""
        extension = plugins_api.get_extension(
            f'calc.backend.{role}.tenserleed'
            )
        assert extension.is_builtin
        assert extension.load() is backend_cls


class TestTensErLEEDDeltas:
    """Tests for the TensErLEEDDeltas class."""

    def test_run(self, mocker):
        """Check that run calls the deltas section."""
        deltas = mocker.patch(f'{_SECTIONS}.deltas.deltas')
        slab, rpars = mocker.MagicMock(), mocker.MagicMock()
        TensErLEEDDeltas().run(slab, rpars)
        deltas.assert_called_once_with(slab, rpars)


class TestTensErLEEDErrorcalc:
    """Tests for the TensErLEEDErrorcalc class."""

    def test_run(self, mocker):
        """Check that run calls the error-calculation section."""
        errorcalc = mocker.patch(f'{_SECTIONS}.errorcalc.errorcalc')
        slab, rpars = mocker.MagicMock(), mocker.MagicMock()
        TensErLEEDErrorcalc().run(slab, rpars)
        errorcalc.assert_called_once_with(slab, rpars)


class TestTensErLEEDRefcalc:
    """Tests for the TensErLEEDRefcalc class."""

    _parent = {
        'none': (None, {}),
        'path': (Path('parent'), {'parent_dir': Path('parent')}),
        }

    @parametrize('parent_dir,kwargs', _parent.values(), ids=_parent)
    def test_run(self, parent_dir, kwargs, mocker):
        """Check that run calls the refcalc section."""
        refcalc = mocker.patch(f'{_SECTIONS}.refcalc.refcalc')
        slab, rpars = mocker.MagicMock(), mocker.MagicMock()
        TensErLEEDRefcalc().run(slab, rpars, parent_dir=parent_dir)
        refcalc.assert_called_once_with(slab, rpars, **kwargs)


class TestTensErLEEDSearch:
    """Tests for the TensErLEEDSearch class."""

    def test_does_not_include_superpos(self):
        """Check that the core runs superpos after the search."""
        assert not TensErLEEDSearch.includes_superpos_and_rfactor
        assert TensErLEEDSearch.can_run_superpos()

    def test_run(self, mocker):
        """Check that run calls the search section."""
        search = mocker.patch(f'{_SECTIONS}.search.search')
        slab, rpars = mocker.MagicMock(), mocker.MagicMock()
        TensErLEEDSearch().run(slab, rpars)
        search.assert_called_once_with(slab, rpars)

    def test_superpos(self, mocker):
        """Check that superpos calls the superpos section."""
        superpos = mocker.patch(f'{_SECTIONS}.superpos.superpos')
        slab, rpars = mocker.MagicMock(), mocker.MagicMock()
        TensErLEEDSearch().superpos(slab, rpars)
        superpos.assert_called_once_with(slab, rpars)
