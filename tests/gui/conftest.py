"""Fixtures for the tests of viperleed.gui.

Modules that import Qt are imported via the fixtures defined here,
rather than at the top of test modules, so that test modules can be
collected without PyQt5. Tests that use these fixtures are skipped
(or fail with --require-all) if PyQt5 is not installed. They fail if
PyQt5 is installed, but broken. These fixtures do not create a
QApplication: tests that create widgets must request qtbot or qapp.

Fixtures
--------
import_with_qt (factory)
    Import a module that needs Qt, or skip the test without PyQt5.
install_fake_plugin (factory)
    Install a fake third-party plugin that provides windows.
no_blocking_dialogs
    Make modal pop-ups return immediately, without showing.
qtc, qtg, qtw
    The QtCore, QtGui and QtWidgets modules of PyQt5.
show (factory)
    Show a widget, and wait until it is visible.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-16'
__license__ = 'GPLv3+'

import importlib
from pathlib import Path
import shutil
import sys

from pytest_cases import fixture

import viperleed
from viperleed.plugins import _registry
from viperleed.plugins import api as plugins_api

from ..harness import qt

_FAKE_MARKER = 'VIPERLEED_TEST_FAKE'  # A file in each fake dist-info
_FAKE_PACKAGE = 'fake_viperleed_gui_plugin'
_FAKE_WINDOWS = """
from viperleed.gui.pluginsbase import ViPErLEEDPluginBase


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
"""


@fixture(name='import_with_qt')
def fixture_import_with_qt(missing_dependency):
    """Return a function that imports a module that needs Qt.

    The returned function takes the name of a module (e.g.,
    'viperleed.gui.widgets.spinboxes') and returns the module. It
    skips the test (or fails with --require-all) if PyQt5 is not
    installed. Any other ImportError is raised.
    """
    def _import(module_name):
        try:
            return importlib.import_module(module_name)
        except ImportError as exc:
            if not qt.is_not_installed(exc):  # E.g., PyQt5 is broken
                raise
            missing_dependency(qt.DEPENDENCY, str(exc))
            raise  # Unreachable, as missing_dependency raises
    return _import


@fixture(name='install_fake_plugin')
def fixture_install_fake_plugin(tmp_path, monkeypatch):
    """Return a function that installs a fake third-party plugin.

    The fake plugin is a package, with windows (FailingWindow, which
    raises when created, NoIconWindow, whose icon does not exist,
    NotAWindow, which is not a ViPErLEEDPluginBase, and Window) in
    module 'windows', and an icon. The returned function takes a
    dict of entry points of the viperleed.plugins group (values are
    window names, or 'module:attribute' for other targets), writes
    the metadata of a distribution with those entry points, and
    returns the name of the distribution. Everything is undone at
    teardown, and third-party plugins are enabled. The plugins that
    are really installed are hidden, so that only the built-in
    windows and those of the fake plugins are found.
    """
    package = tmp_path / _FAKE_PACKAGE
    (package / 'icons').mkdir(parents=True)
    (package / '__init__.py').write_text('', encoding='utf-8')
    (package / 'windows.py').write_text(_FAKE_WINDOWS, encoding='utf-8')
    icon = Path(viperleed.__file__).parent / 'gui/icons/measure.png'
    shutil.copy(icon, package / 'icons/window.png')
    monkeypatch.syspath_prepend(str(tmp_path))
    real_entry_points = _registry.entry_points

    def _fake_or_builtin(**kwargs):
        return [
            ep for ep in real_entry_points(**kwargs)
            if ep.dist is not None
            and (ep.dist.read_text(_FAKE_MARKER) is not None
                 or plugins_api.DistributionInfo.from_distribution(
                     ep.dist
                     ).is_builtin)
            ]

    monkeypatch.setattr(_registry, 'entry_points', _fake_or_builtin)

    def _lines(lines):
        return ''.join(f'{line}\n' for line in lines)

    def _install(entry_points, name='fake-plugin'):
        folder = name.replace('-', '_')
        dist_info = tmp_path / f'{folder}-1.0.dist-info'
        dist_info.mkdir()
        metadata = ('Metadata-Version: 2.1', f'Name: {name}', 'Version: 1.0',
                    'Author: Jane Doe')
        (dist_info / 'METADATA').write_text(_lines(metadata),
                                            encoding='utf-8')
        (dist_info / _FAKE_MARKER).write_text('', encoding='utf-8')
        targets = (t if ':' in t else f'{_FAKE_PACKAGE}.windows:{t}'
                   for t in entry_points.values())
        lines = (f'{key} = {target}'
                 for key, target in zip(entry_points, targets))
        (dist_info / 'entry_points.txt').write_text(
            _lines((f'[{plugins_api.GROUP}]', *lines)),
            encoding='utf-8',
            )
        importlib.invalidate_caches()
        plugins_api.clear_cache()
        return name

    plugins_api.set_third_party_enabled(True)
    yield _install
    plugins_api.set_third_party_enabled(True)
    plugins_api.clear_cache()
    for module in [m for m in sys.modules if m.startswith(_FAKE_PACKAGE)]:
        del sys.modules[module]
    importlib.invalidate_caches()


@fixture(name='no_blocking_dialogs')
def fixture_no_blocking_dialogs(qtw, mocker):
    """Make modal pop-ups return immediately, without showing.

    QMessageBox.question answers Yes (the return value can be changed
    via the returned mock). File dialogs are cancelled, and so are
    other dialogs run via QDialog.exec (e.g., opened by a button that
    a test clicks by mistake), which would otherwise wait for a user.
    """
    for method in ('getOpenFileName', 'getOpenFileNames', 'getSaveFileName'):
        mocker.patch.object(qtw.QFileDialog, method, return_value=('', ''))
    for method in ('exec', 'exec_'):
        mocker.patch.object(qtw.QDialog, method,
                            return_value=qtw.QDialog.DialogCode.Rejected)
    return mocker.patch.object(
        qtw.QMessageBox, 'question',
        return_value=qtw.QMessageBox.StandardButton.Yes,
        )


@fixture(name='qtc')
def fixture_qtc(import_with_qt):
    """Return the QtCore module of PyQt5."""
    return import_with_qt(f'{qt.BINDING}.QtCore')


@fixture(name='qtg')
def fixture_qtg(import_with_qt):
    """Return the QtGui module of PyQt5."""
    return import_with_qt(f'{qt.BINDING}.QtGui')


@fixture(name='qtw')
def fixture_qtw(import_with_qt):
    """Return the QtWidgets module of PyQt5."""
    return import_with_qt(f'{qt.BINDING}.QtWidgets')


@fixture(name='show')
def fixture_show(qtbot, qtc):
    """Return a function that shows a widget, and waits until visible.

    Widgets deleted when closed (e.g., ViPErLEED plug-ins) are not
    registered to qtbot, which would close them again at teardown.
    Close them in the tests.
    """
    delete_on_close = qtc.Qt.WidgetAttribute.WA_DeleteOnClose

    def _show(widget):
        if not widget.testAttribute(delete_on_close):
            qtbot.addWidget(widget)
        with qtbot.waitExposed(widget):
            widget.show()
    return _show
