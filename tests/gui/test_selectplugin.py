"""Tests for module selectplugin of viperleed.gui.

The built-in windows that the selector can open are collected from
the registry of extensions when the tests are collected. This does
not import any Qt module, so that this file can be collected without
a Qt binding. Third-party windows come from a fake plugin (see the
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
from viperleed.plugins import _registry
from viperleed.plugins import api as plugins_api

from ..plugins.fake_environment import fake_environment

_FAKE_WINDOWS = '''
from viperleed.gui.pluginsbase import ViPErLEEDPluginBase


class BadIconWindow(ViPErLEEDPluginBase):
    selector_icon = 'windows.py'


class FailingWindow(ViPErLEEDPluginBase):
    def __init__(self):
        raise RuntimeError('fake failure')


class NoIconWindow(ViPErLEEDPluginBase):
    selector_icon = 'missing.png'


class NotAWindow:
    pass


class Window(ViPErLEEDPluginBase):
    about_text = 'Extra <b>information</b>'
    selector_icon = 'icons/window.png'
'''
_SELECTOR = 'viperleed.gui.selectplugin'
_WINDOWS = plugins_api.GUI_WINDOW


def _collect_builtin_windows():
    """Return the names of the built-in windows."""
    return tuple(e.name for e in plugins_api.iter_extensions(_WINDOWS)
                 if e.is_builtin)


@fixture(name='install_fake_plugin')
def fixture_install_fake_plugin(tmp_path, monkeypatch):
    """Return a function that installs a fake third-party plugin.

    The fake plugin is a package, with windows (BadIconWindow, whose
    icon is not an image, FailingWindow, which raises when created,
    NoIconWindow, whose icon does not exist,
    NotAWindow, which is not a ViPErLEEDPluginBase, and Window) in
    module 'windows', and an icon. The returned function takes a
    dict of entry points of the viperleed.plugins group (values are
    window names, or 'module:attribute' for other targets), writes
    the metadata of a distribution with those entry points, and
    returns the name of the distribution. Only the built-in windows
    and those of the fake plugins are found.
    """
    env_maker = fake_environment(tmp_path, monkeypatch, keep_builtin=True)
    env = next(env_maker)
    icon = Path(viperleed.__file__).parent / 'gui/icons/measure.png'
    package = env.add_package('gui', {'windows.py': _FAKE_WINDOWS,
                                      'icons/window.png': icon})

    def _install(entry_points, name='fake-plugin'):
        targets = {key: t if ':' in t else f'{package}.windows:{t}'
                   for key, t in entry_points.items()}
        env.add_distribution(name, targets, author='Jane Doe')
        return name
    yield _install
    next(env_maker, None)  # Clean up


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


def test_builtin_window_names_unique():
    """Check that no two built-in windows differ only in case.

    Keys that differ only in case clash: discovery would silently
    skip all but one of the built-in windows. Check the entry points
    of the viperleed distribution, as discovery hides such clashes.
    """
    builtin_keys = {
        entry_point.name
        for entry_point in _registry.entry_points(group=plugins_api.GROUP)
        if entry_point.name.startswith(f'{_WINDOWS}.')
        and plugins_api.DistributionInfo.from_distribution(
            entry_point.dist
            ).is_builtin
        }
    assert builtin_keys  # Otherwise viperleed is not installed
    assert len({k.casefold() for k in builtin_keys}) == len(builtin_keys)


def test_builtin_windows_ordered(import_with_qt):
    """Check that all built-in windows have one place in the selector.

    _BUILTIN_ORDER is not sorted, so duplicates are easy to miss.
    """
    # pylint: disable=protected-access
    module = import_with_qt(_SELECTOR)
    order = module._BUILTIN_ORDER
    builtin = {*_collect_builtin_windows(), *module._PLACEHOLDERS}
    assert builtin <= set(order)
    assert len(set(order)) == len(order)  # No duplicates


@pytest.mark.usefixtures('no_blocking_dialogs')
@parametrize(plugin=_collect_builtin_windows())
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
    _not_loadable = {
        'missing module': ('missing_module:Window', 'ModuleNotFoundError'),
        'not a window': ('NotAWindow', 'is not a subclass'),
        }

    @fixture(name='mock_critical')
    def fixture_mock_critical(self, qtw, mocker):
        """Replace QMessageBox.critical with a mock."""
        return mocker.patch.object(qtw.QMessageBox, 'critical')

    def test_builtin_not_ordered(self, make_selector, import_with_qt,
                                 monkeypatch):
        """Check that a built-in window must be in _BUILTIN_ORDER."""
        module = import_with_qt(_SELECTOR)
        monkeypatch.setattr(module, '_BUILTIN_ORDER', ('measure',))
        with pytest.raises(RuntimeError, match='pattern_simulator'):
            make_selector()

    def test_builtin_windows(self, selector):
        """Check that the built-in windows come from the registry."""
        mainwindow = sys.modules['viperleed.gui.leedsim.mainwindow_old']
        window = selector._windows['pattern_simulator']
        assert window.cls is mainwindow.LEEDPatternSimulator
        assert window.extension.is_builtin
        assert list(selector._windows)[:2] == ['pattern_simulator',
                                               'measure']
        button = selector._btns['pattern_simulator']
        assert button.isEnabled()
        assert not button.icon().isNull()
        assert not button.text()

    def test_instantiation_fails(self, install_fake_plugin, make_selector,
                                 mock_critical, caplog):
        """Check that a window that fails to open is reported."""
        plugin = install_fake_plugin({'gui.window.failing': 'FailingWindow'})
        selector = make_selector()
        selector._btns['failing'].click()
        assert selector._open_modules['failing'] is None
        mock_critical.assert_called_once()
        msg = mock_critical.call_args[0][2]
        assert 'fake failure' in msg
        assert f'authors of {plugin}' in msg
        assert 'fake failure' in caplog.text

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
        """Check that third-party windows can be disabled."""
        install_fake_plugin({'gui.window.third': 'Window'})
        plugins_api.set_third_party_enabled(False)
        selector = make_selector()
        assert 'third' not in selector._windows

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

    def test_open_third_party(self, install_fake_plugin, make_selector,
                              qtbot, qtc):
        """Check opening a window of a third-party plugin."""
        install_fake_plugin({'gui.window.third': 'Window'})
        selector = make_selector()
        qtbot.mouseClick(selector._btns['third'],
                         qtc.Qt.MouseButton.LeftButton)
        window = selector._open_modules['third']
        qtbot.waitExposed(window)
        assert window.extension is selector._windows['third'].extension
        assert not window.is_core
        closed = selector.close()
        assert closed
        assert selector._open_modules['third'] is None

    def test_placeholder(self, selector):
        """Check the disabled button of a window that will come."""
        if 'measure' in set(_collect_builtin_windows()):
            pytest.fail('Window measure is now a built-in gui.window '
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

    def test_third_party_order(self, install_fake_plugin, make_selector):
        """Check that third-party windows come last, sorted by key."""
        plugin = install_fake_plugin({'gui.window.zzz': 'Window',
                                      'gui.window.aaa': 'Window'})
        selector = make_selector()
        names = list(selector._windows)
        assert names[-2:] == ['aaa', 'zzz']
        assert names.index('measure') < names.index('aaa')
        tooltip = selector._btns['aaa'].toolTip()
        assert f'Provided by {plugin} 1.0' in tooltip
        assert 'Not part of ViPErLEED core' in tooltip


def test_windows_not_imported(import_with_qt):
    """Check that importing the selector does not import windows."""
    import_with_qt(_SELECTOR)  # Skip without Qt
    code = (f'import sys, {_SELECTOR}; '
            'print("viperleed.gui.leedsim.mainwindow_old" in sys.modules)')
    result = subprocess.run([sys.executable, '-c', code],  # noqa: S603
                            capture_output=True, text=True, check=True)
    assert result.stdout.strip() == 'False'
