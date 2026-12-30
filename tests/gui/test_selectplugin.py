"""Tests for module selectplugin of viperleed.gui.

The core windows that the selector can open are collected from
the registry of extensions when the tests are collected. This does
not import any Qt module, so that this file can be collected without
a Qt binding. External windows come from a fake plugin (see the
install_fake_plugin fixture).
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-16'
__license__ = 'GPLv3+'

import logging
from pathlib import Path
import subprocess
import sys

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

import viperleed
from viperleed.plugins import api as plugins_api

_FAKE_ISSUES = 'https://example.org/issues'
_FAKE_WINDOWS = '''
import sys

from viperleed.gui.window import ViPErLEEDWindow


class AboutInInitWindow(ViPErLEEDWindow):
    about_text = 'Extra <b>information</b>'

    def __init__(self):
        super().__init__(name='About in init')
        self.about_dialog.setWindowTitle('About my tool')


class AcceptOnlyWindow(ViPErLEEDWindow):
    def closeEvent(self, event):
        event.accept()


class BadIconWindow(ViPErLEEDWindow):
    selector_icon = 'windows.py'


class ExtensionFailsWindow(ViPErLEEDWindow):
    created = []  # The windows that were created

    def __init__(self):
        super().__init__()
        self.created.append(self)
        _ = self.about_dialog  # Updated when the extension is set

    @property
    def about_text(self):
        if self.extension is not None:
            raise RuntimeError('fake about_text failure')
        return ''


class ExitingWindow(ViPErLEEDWindow):
    def __init__(self):
        sys.exit('fake exit')


class ExtensionExitsWindow(ExtensionFailsWindow):
    created = []

    @property
    def about_text(self):
        if self.extension is not None:
            sys.exit('fake about_text exit')
        return ''


class FailingWindow(ViPErLEEDWindow):
    def __init__(self):
        raise RuntimeError('fake failure')


class IconPathExitsWindow(ViPErLEEDWindow):
    @classmethod
    def selector_icon_path(cls):
        sys.exit('fake icon exit')


class IconPathFailsWindow(ViPErLEEDWindow):
    @classmethod
    def selector_icon_path(cls):
        raise RuntimeError('fake icon failure')


class NoIconWindow(ViPErLEEDWindow):
    selector_icon = 'missing.png'


class NotAWindow:
    pass


class Window(ViPErLEEDWindow):
    about_text = 'Extra <b>information</b>'
    selector_icon = 'icons/window.png'
'''
_SELECTOR = 'viperleed.gui.selectplugin'
_WINDOWS = plugins_api.GUI_WINDOW


def _collect_core_windows():
    """Return the names of the core windows."""
    return tuple(e.name for e in plugins_api.iter_extensions(_WINDOWS)
                 if e.is_core)


@fixture(name='install_fake_plugin')
def fixture_install_fake_plugin(fake_plugins):
    """Return a function that installs a fake external plugin.

    The fake plugin is a package, with windows (AboutInInitWindow,
    which customizes its 'About' dialog in __init__, AcceptOnlyWindow,
    whose closeEvent does not call super(), BadIconWindow, whose
    icon is not an image, ExitingWindow, which calls sys.exit when
    created, ExtensionExitsWindow and ExtensionFailsWindow, which
    call sys.exit or raise when their extension is set, FailingWindow,
    which raises when created, IconPathExitsWindow and
    IconPathFailsWindow, whose selector_icon_path calls sys.exit or
    raises, NoIconWindow, whose icon does not exist, NotAWindow, which
    is not a ViPErLEEDWindow, and Window) in module 'windows', and an
    icon.
    The returned function takes a dict of entry points of the
    viperleed.plugins group (values are window names, or
    'module:attribute' for other targets), writes the metadata of a
    distribution with those entry points (with author Jane Doe, and
    _FAKE_ISSUES as the URL for issues), and returns the name of the
    distribution. The real core windows are found too (see the
    fake_plugins fixture).
    """
    icon = Path(viperleed.__file__).parent / 'gui/icons/measure.png'
    package = fake_plugins.add_package('gui', {'windows.py': _FAKE_WINDOWS,
                                               'icons/window.png': icon})

    def _install(entry_points, name='fake-plugin'):
        targets = {key: t if ':' in t else f'{package}.windows:{t}'
                   for key, t in entry_points.items()}
        fake_plugins.add_distribution(name, targets, author='Jane Doe',
                                      project_url=f'Issues, {_FAKE_ISSUES}')
        return name
    return _install


@fixture(name='make_selector')
def fixture_make_selector(import_with_qt, show):
    """Return a function that makes and shows a window selector."""
    module = import_with_qt(_SELECTOR)

    def _make():
        selector = module.ViPErLEEDSelectPlugin()
        show(selector)
        return selector
    return _make


@fixture(name='selector')
def fixture_selector(make_selector):
    """Return a shown ViPErLEEDSelectPlugin."""
    return make_selector()


def test_core_windows_ordered(import_with_qt):
    """Check that all core windows have one place in the selector.

    _CORE_ORDER is not sorted, so duplicates are easy to miss.
    """
    # pylint: disable=protected-access
    module = import_with_qt(_SELECTOR)
    order = module._CORE_ORDER
    core = {*_collect_core_windows(), *module._PLACEHOLDERS}
    assert core <= set(order)
    assert len(set(order)) == len(order)  # No duplicates


@pytest.mark.usefixtures('no_blocking_dialogs')
@parametrize(plugin=_collect_core_windows())
def test_open_plugin(plugin, selector, qtbot, qtc):
    """Check that the plug-in selector opens and closes a plug-in."""
    # pylint: disable=protected-access
    qtbot.mouseClick(selector._btns[plugin], qtc.Qt.MouseButton.LeftButton)
    module = selector._open_modules[plugin]
    assert module is not None
    qtbot.waitExposed(module)
    closed = selector.close()
    assert closed
    assert selector._open_modules[plugin] is None


@pytest.mark.usefixtures('no_blocking_dialogs')
class TestViPErLEEDSelectPlugin:
    """Tests for the buttons of the window selector."""

    # The tests access the buttons and windows of the selector
    # pylint: disable=protected-access

    _bad_icons = {
        'missing': ('NoIconWindow', 'missing.png'),
        'not an image': ('BadIconWindow', 'windows.py'),
        }
    _extension_fails = {
        'error': ('ExtensionFailsWindow', 'fake about_text failure'),
        'exit': ('ExtensionExitsWindow', 'fake about_text exit'),
        }
    _icon_path_fails = {
        'error': ('IconPathFailsWindow', 'fake icon failure'),
        'exit': ('IconPathExitsWindow', 'fake icon exit'),
        }
    _instantiation_fails = {
        'error': ('FailingWindow', 'fake failure'),
        'exit': ('ExitingWindow', 'fake exit'),
        }
    _not_loadable = {
        'missing module': ('missing_module:Window', 'ModuleNotFoundError'),
        'not a window': ('NotAWindow', 'is not a subclass'),
        }

    @fixture(name='mock_critical')
    def fixture_mock_critical(self, qtw, mocker):
        """Replace QMessageBox.critical with a mock."""
        return mocker.patch.object(qtw.QMessageBox, 'critical')

    # pylint: disable-next=too-many-arguments,too-many-positional-arguments
    def test_about_in_init(self, install_fake_plugin, make_selector,
                           mock_critical, qtbot, qtc, qtw):
        """Check a window that customizes 'About' in its __init__."""
        plugin = install_fake_plugin({'gui.window.about': 'AboutInInitWindow'})
        selector = make_selector()
        qtbot.mouseClick(selector._btns['about'],
                         qtc.Qt.MouseButton.LeftButton)
        mock_critical.assert_not_called()
        window = selector._open_modules['about']
        assert window is not None
        qtbot.waitExposed(window)
        about = window.about_dialog
        qtbot.addWidget(about)
        assert window.extension is selector._windows['about'].extension
        assert about.windowTitle() == 'About my tool'
        assert about.external
        assert about.distribution.name == plugin
        assert about.plugin_text == 'Extra <b>information</b>'
        text = about.findChild(qtw.QLabel, 'plugin_text').text()
        assert f'<b>{plugin} 1.0</b>' in text
        assert 'Jane Doe' in text
        assert f'href="{_FAKE_ISSUES}"' in text
        assert 'Extra <b>information</b>' in text
        closed = selector.close()
        assert closed

    def test_close_after_deleted(self, install_fake_plugin, make_selector,
                                 no_blocking_dialogs, qtbot, sip):
        """Check closing the selector after a window closed silently."""
        install_fake_plugin({'gui.window.accept': 'AcceptOnlyWindow'})
        selector = make_selector()
        selector._btns['accept'].click()
        window = selector._open_modules['accept']
        qtbot.waitExposed(window)
        closed = window.close()
        assert closed
        qtbot.waitUntil(lambda: sip.isdeleted(window))
        closed = selector.close()
        assert closed
        no_blocking_dialogs.assert_not_called()  # Nothing open
        assert selector._open_modules['accept'] is None

    # pylint: disable-next=too-many-arguments,too-many-positional-arguments
    def test_close_while_asking(self, install_fake_plugin, make_selector,
                                no_blocking_dialogs, qtbot, qtw, sip):
        """Check a window deleted while asking to close the selector."""
        install_fake_plugin({'gui.window.accept': 'AcceptOnlyWindow'})
        selector = make_selector()
        selector._btns['accept'].click()
        window = selector._open_modules['accept']
        qtbot.waitExposed(window)

        def _close_window(*_):
            closed = window.close()
            assert closed
            # Deferred deletion does not happen while the closeEvent
            # of the selector runs: delete the window now, like the
            # event loop of a real modal question would
            sip.delete(window)
            return qtw.QMessageBox.StandardButton.Yes
        no_blocking_dialogs.side_effect = _close_window
        closed = selector.close()  # Would close the deleted window
        assert closed
        no_blocking_dialogs.assert_called_once()
        assert selector._open_modules['accept'] is None

    def test_core_not_ordered(self, make_selector, import_with_qt,
                              monkeypatch):
        """Check that a core window must be in _CORE_ORDER."""
        module = import_with_qt(_SELECTOR)
        monkeypatch.setattr(module, '_CORE_ORDER', ('measure',))
        with pytest.raises(RuntimeError, match='pattern_simulator'):
            make_selector()

    def test_core_windows(self, selector):
        """Check that the core windows come from the registry."""
        mainwindow = sys.modules['viperleed.gui.leedsim.mainwindow_old']
        window = selector._windows['pattern_simulator']
        assert window.cls is mainwindow.LEEDPatternSimulator
        assert window.extension.is_core
        assert list(selector._windows)[:2] == ['pattern_simulator',
                                               'measure']
        button = selector._btns['pattern_simulator']
        assert button.isEnabled()
        assert not button.icon().isNull()
        assert not button.text()

    @parametrize('window,match_', _extension_fails.values(),
                 ids=_extension_fails)
    # pylint: disable-next=too-many-arguments,too-many-positional-arguments
    def test_extension_fails(self, window, match_, install_fake_plugin,
                             make_selector, mock_critical, qtbot, sip):
        """Check a window that fails when its extension is set."""
        install_fake_plugin({'gui.window.fails': window})
        selector = make_selector()
        selector._btns['fails'].click()
        assert selector._open_modules['fails'] is None
        mock_critical.assert_called_once()
        assert match_ in mock_critical.call_args[0][2]
        (module,) = selector._windows['fails'].cls.created
        qtbot.waitUntil(lambda: sip.isdeleted(module))

    def test_external_order(self, install_fake_plugin, make_selector):
        """Check that external windows come last, sorted by key."""
        plugin = install_fake_plugin({'gui.window.zzz': 'Window',
                                      'gui.window.aaa': 'Window'})
        selector = make_selector()
        names = list(selector._windows)
        assert names[-2:] == ['aaa', 'zzz']
        assert names.index('measure') < names.index('aaa')
        tooltip = selector._btns['aaa'].toolTip()
        assert f'Provided by {plugin} 1.0' in tooltip
        assert 'Not part of ViPErLEED core' in tooltip

    @parametrize('window,match_', _icon_path_fails.values(),
                 ids=_icon_path_fails)
    def test_icon_path_fails(self, window, match_, install_fake_plugin,
                             make_selector, caplog):
        """Check a window whose selector_icon_path fails."""
        install_fake_plugin({'gui.window.no_icon': window})
        caplog.set_level(logging.WARNING)
        selector = make_selector()
        button = selector._btns['no_icon']
        assert button.isEnabled()
        assert button.text() == 'no_icon'
        assert match_ in caplog.text

    @parametrize('window,match_', _instantiation_fails.values(),
                 ids=_instantiation_fails)
    # pylint: disable-next=too-many-arguments,too-many-positional-arguments
    def test_instantiation_fails(self, window, match_, install_fake_plugin,
                                 make_selector, mock_critical, caplog):
        """Check that a window that fails to open is reported."""
        plugin = install_fake_plugin({'gui.window.failing': window})
        selector = make_selector()
        selector._btns['failing'].click()
        assert selector._open_modules['failing'] is None
        mock_critical.assert_called_once()
        msg = mock_critical.call_args[0][2]
        assert match_ in msg
        assert f'authors of {plugin}' in msg
        assert match_ in caplog.text

    def test_late_deletion(self, install_fake_plugin, make_selector,
                           qtbot, sip):
        """Check that deleting a closed window keeps a newer one."""
        install_fake_plugin({'gui.window.external': 'Window'})
        selector = make_selector()
        button = selector._btns['external']
        button.click()
        first = selector._open_modules['external']
        qtbot.waitExposed(first)
        closed = first.close()
        assert closed
        assert not sip.isdeleted(first)  # Deleted later
        button.click()
        second = selector._open_modules['external']
        assert second is not first
        qtbot.waitUntil(lambda: sip.isdeleted(first))
        assert selector._open_modules['external'] is second
        closed = selector.close()
        assert closed

    @parametrize('window,icon', _bad_icons.values(), ids=_bad_icons)
    def test_missing_icon(self, window, icon, install_fake_plugin,
                          make_selector, caplog):
        """Check that a window without its icon shows its name."""
        install_fake_plugin({'gui.window.no_icon': window})
        caplog.set_level(logging.WARNING)
        selector = make_selector()
        button = selector._btns['no_icon']
        assert button.isEnabled()
        assert button.text() == 'no_icon'
        assert button.icon().isNull()
        assert icon in caplog.text
        sizes = {(btn.width(), btn.height())
                 for btn in selector._btns.values()}
        assert len(sizes) == 1  # Same size as the buttons with icons

    def test_no_plugins(self, install_fake_plugin, make_selector):
        """Check that external windows can be disabled."""
        install_fake_plugin({'gui.window.external': 'Window'})
        plugins_api.set_external_plugins_enabled(False)
        selector = make_selector()
        assert 'external' not in selector._windows

    @parametrize('target,reason', _not_loadable.values(), ids=_not_loadable)
    def test_not_loadable(self, target, reason, install_fake_plugin,
                          make_selector, caplog):
        """Check that a window that cannot be loaded is disabled."""
        install_fake_plugin({'gui.window.bad': target})
        caplog.set_level(logging.WARNING)
        selector = make_selector()
        button = selector._btns['bad']
        assert not button.isEnabled()
        assert reason in button.toolTip()
        assert reason in caplog.text
        assert selector._btns['pattern_simulator'].isEnabled()

    def test_open_external(self, install_fake_plugin, make_selector,
                           qtbot, qtc):
        """Check opening a window of an external plugin."""
        install_fake_plugin({'gui.window.external': 'Window'})
        selector = make_selector()
        qtbot.mouseClick(selector._btns['external'],
                         qtc.Qt.MouseButton.LeftButton)
        window = selector._open_modules['external']
        qtbot.waitExposed(window)
        assert window.extension is selector._windows['external'].extension
        assert not window.is_core
        closed = selector.close()
        assert closed
        assert selector._open_modules['external'] is None

    def test_placeholder(self, selector):
        """Check the disabled button of a window that will come."""
        if 'measure' in set(_collect_core_windows()):
            pytest.fail('Window measure is now a core gui.window '
                        'extension: remove its entry from _PLACEHOLDERS '
                        'in viperleed.gui.selectplugin, and this test.')
        button = selector._btns['measure']
        assert not button.isEnabled()
        assert not button.icon().isNull()
        assert 'future' in button.toolTip()

    def test_placeholder_replaced(self, install_fake_plugin, make_selector):
        """Check that a registered window replaces a placeholder."""
        install_fake_plugin({'gui.window.measure': 'Window'})
        selector = make_selector()
        window = selector._windows['measure']
        assert window.extension is not None
        assert selector._btns['measure'].isEnabled()

    def test_reopen_after_deleted(self, install_fake_plugin, make_selector,
                                  qtbot, sip):
        """Check reopening a window that closed without notice."""
        install_fake_plugin({'gui.window.accept': 'AcceptOnlyWindow'})
        selector = make_selector()
        selector._btns['accept'].click()
        first = selector._open_modules['accept']
        qtbot.waitExposed(first)
        closed = first.close()
        assert closed
        qtbot.waitUntil(lambda: sip.isdeleted(first))
        selector._btns['accept'].click()
        second = selector._open_modules['accept']
        assert second is not first
        assert not sip.isdeleted(second)
        qtbot.waitExposed(second)
        closed = selector.close()
        assert closed


def test_windows_not_imported(import_with_qt):
    """Check that importing the selector does not import windows."""
    import_with_qt(_SELECTOR)  # Skip without Qt
    code = (f'import sys, {_SELECTOR}; '
            'print("viperleed.gui.leedsim.mainwindow_old" in sys.modules)')
    result = subprocess.run([sys.executable, '-c', code],  # noqa: S603
                            capture_output=True, text=True, check=True)
    assert result.stdout.strip() == 'False'
