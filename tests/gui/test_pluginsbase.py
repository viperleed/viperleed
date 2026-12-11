"""Tests for module pluginsbase of viperleed.gui."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from pathlib import Path
from types import SimpleNamespace

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.plugins.api import DistributionInfo

_MODULE = 'viperleed.gui.pluginsbase'


@fixture(name='module')
def fixture_module(import_with_qt):
    """Return the pluginsbase module."""
    return import_with_qt(_MODULE)


class TestViPErLEEDPluginBase:
    """Tests for the base class of ViPErLEED windows."""

    # Values are: whether the class is not in viperleed, whether the
    # extension it comes from is built in (None for no extension),
    # and the expected result
    _is_core = {
        'builtin extension': (False, True, True),
        'core class': (False, None, True),
        'third-party class': (True, None, False),
        'third-party extension': (False, False, False),
        }

    @fixture(name='make_window')
    def fixture_make_window(self, module, qtbot):
        """Return a function that makes windows, closed at teardown."""
        def _make(cls=module.ViPErLEEDPluginBase):
            window = cls()
            qtbot.addWidget(window)
            return window
        return _make

    @fixture(name='third_party_cls')
    def fixture_third_party_cls(self, module):
        """Return a window class that is not part of viperleed."""
        # pylint: disable-next=too-few-public-methods
        class _ThirdParty(module.ViPErLEEDPluginBase):
            about_text = 'Extra text'
        _ThirdParty.__module__ = 'some_plugin.window'
        return _ThirdParty

    @staticmethod
    def _extension(is_builtin):
        """Return a fake Extension."""
        dist = DistributionInfo('viperleed' if is_builtin else 'fake', '1.0')
        return SimpleNamespace(is_builtin=is_builtin, distribution=dist)

    def test_about_dialog_core(self, make_window, qtbot):
        """Check the 'About' dialog of a core window."""
        window = make_window()
        about = window.about_dialog
        qtbot.addWidget(about)
        assert not about.third_party
        assert window.about_dialog is about

    def test_about_dialog_lazy(self, make_window, third_party_cls, qtbot):
        """Check that 'About' knows an extension set later."""
        window = make_window(third_party_cls)
        window.extension = self._extension(is_builtin=False)
        about = window.about_dialog
        qtbot.addWidget(about)
        assert about.third_party
        assert about.distribution is window.extension.distribution
        assert about.plugin_text == 'Extra text'

    def test_about_shown(self, make_window, qtbot):
        """Check that the 'About' action shows the dialog."""
        # pylint: disable=protected-access
        window = make_window()
        assert window._about is None
        window.about_action.trigger()
        about = window._about
        assert about is not None
        qtbot.addWidget(about)
        assert about.isVisible()

    def test_close_closes_about(self, make_window, qtbot):
        """Check that closing a window closes its 'About' too."""
        window = make_window()
        with qtbot.waitExposed(window):
            window.show()
        window.about_action.trigger()
        about = window.about_dialog
        qtbot.addWidget(about)
        assert about.isVisible()
        closed = window.close()
        assert closed
        assert not about.isVisible()

    def test_extension_frozen(self, make_window, qtbot):
        """Check that the extension cannot change after 'About'."""
        window = make_window()
        window.extension = self._extension(is_builtin=True)
        window.extension = self._extension(is_builtin=False)  # No About
        qtbot.addWidget(window.about_dialog)
        with pytest.raises(RuntimeError):
            window.extension = None

    @parametrize('third_party,builtin,expect', _is_core.values(), ids=_is_core)
    def test_is_core(self, third_party, builtin, expect,
                     make_window, third_party_cls):
        """Check whether windows are recognized as core ones."""
        window = (make_window(third_party_cls) if third_party
                  else make_window())
        if builtin is not None:
            window.extension = self._extension(builtin)
        assert window.is_core == expect

    def test_name(self, module, qtbot):
        """Check that the name of a window is read-only."""
        window = module.ViPErLEEDPluginBase(name='my window')
        qtbot.addWidget(window)
        assert window.name == 'my window'
        with pytest.raises(AttributeError):
            window.name = 'other'

    def test_selector_icon_path(self, module, import_with_qt):
        """Check the path to the icon of a built-in window."""
        cls = module.ViPErLEEDPluginBase
        assert not cls.selector_icon_path()
        mainwindow = import_with_qt('viperleed.gui.leedsim.mainwindow_old')
        path = Path(mainwindow.LEEDPatternSimulator.selector_icon_path())
        assert path.is_file()
        assert path.name == 'pattern_simulator.png'
