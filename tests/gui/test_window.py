"""Tests for module window of viperleed.gui."""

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

_MODULE = 'viperleed.gui.window'


@fixture(name='module')
def fixture_module(import_with_qt):
    """Return the window module."""
    return import_with_qt(_MODULE)


class TestViPErLEEDWindow:
    """Tests for the base class of ViPErLEED windows."""

    # Values are: whether the class is not in viperleed, whether the
    # extension it comes from is core (None for no extension),
    # and the expected result
    _is_core = {
        'core extension': (False, True, True),
        'core class': (False, None, True),
        'external class': (True, None, False),
        'external extension': (False, False, False),
        }

    # Values are whether the extensions set before and after creating
    # the 'About' dialog are core ones
    _extension_changes = {
        'core to external': (True, False),
        'external to core': (False, True),
        'external to other external': (False, False),
        }

    @fixture(name='make_window')
    def fixture_make_window(self, module, qtbot):
        """Return a function that makes windows, closed at teardown."""
        def _make(cls=module.ViPErLEEDWindow):
            window = cls()
            qtbot.addWidget(window)
            return window
        return _make

    @fixture(name='external_cls')
    def fixture_external_cls(self, module):
        """Return a window class that is not part of viperleed."""
        # pylint: disable-next=too-few-public-methods
        class _ThirdParty(module.ViPErLEEDWindow):
            about_text = 'Extra text'
        _ThirdParty.__module__ = 'some_plugin.window'
        return _ThirdParty

    @staticmethod
    def _extension(is_core, name='fake'):
        """Return a fake Extension (from `name`, if external)."""
        dist = DistributionInfo('viperleed' if is_core else name, '1.0')
        return SimpleNamespace(is_core=is_core, distribution=dist)

    def test_about_dialog_core(self, make_window, qtbot):
        """Check the 'About' dialog of a core window."""
        window = make_window()
        about = window.about_dialog
        qtbot.addWidget(about)
        assert not about.external
        assert window.about_dialog is about

    def test_about_dialog_lazy(self, make_window, external_cls, qtbot):
        """Check that 'About' knows an extension set later."""
        window = make_window(external_cls)
        window.extension = self._extension(is_core=False)
        about = window.about_dialog
        qtbot.addWidget(about)
        assert about.external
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

    def test_extension_no_about(self, make_window):
        """Check that setting the extension does not create 'About'."""
        window = make_window()
        window.extension = self._extension(is_core=False)
        assert window._about is None  # pylint: disable=protected-access

    @parametrize('before,after', _extension_changes.values(),
                 ids=_extension_changes)
    def test_extension_updates_about(self, before, after, make_window,
                                     external_cls, qtbot):
        """Check that setting the extension updates 'About'."""
        window = make_window(external_cls)
        window.extension = self._extension(before, name='first')
        about = window.about_dialog
        qtbot.addWidget(about)
        extension = self._extension(after, name='second')
        window.extension = extension
        assert window.extension is extension
        assert window.about_dialog is about
        assert about.external is not after
        assert about.distribution is extension.distribution
        assert about.plugin_text == ('' if after else 'Extra text')

    @parametrize('external,core,expect', _is_core.values(), ids=_is_core)
    def test_is_core(self, external, core, expect,
                     make_window, external_cls):
        """Check whether windows are recognized as core ones."""
        window = (make_window(external_cls) if external
                  else make_window())
        if core is not None:
            window.extension = self._extension(core)
        assert window.is_core == expect

    def test_name(self, module, qtbot):
        """Check that the name of a window is read-only."""
        window = module.ViPErLEEDWindow(name='my window')
        qtbot.addWidget(window)
        assert window.name == 'my window'
        with pytest.raises(AttributeError):
            window.name = 'other'

    def test_selector_icon_path(self, module, import_with_qt):
        """Check the path to the icon of a core window."""
        cls = module.ViPErLEEDWindow
        assert not cls.selector_icon_path()
        mainwindow = import_with_qt('viperleed.gui.leedsim.mainwindow_old')
        path = Path(mainwindow.LEEDPatternSimulator.selector_icon_path())
        assert path.is_file()
        assert path.name == 'pattern_simulator.png'
