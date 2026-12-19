"""Module selectplugin of viperleed.gui.

Defines the ViPErLEEDSelectPlugin class, i.e., the primary window of
the ViPErLEED Graphical User Interface that allows users to pick what
they want to do. The windows that it can open are the extensions with
key 'gui.window.<name>' (see viperleed.plugins), both core and
from external plugins. They are loaded only when the selector is
created, so that a broken window cannot break the selector.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2021-06-28'
__license__ = 'GPLv3+'

from dataclasses import dataclass
import functools
import html
import logging

from PyQt5 import QtCore as qtc
from PyQt5 import QtGui as qtg
from PyQt5 import QtWidgets as qtw

from viperleed import __version__
from viperleed.gui.helpers import resources_path
from viperleed.gui.widgets.lib import logo_one_line
from viperleed.gui.widgets.lib import move_to_front
from viperleed.gui.window import ViPErLEEDWindow
from viperleed.plugins import api as plugins_api

from viperleed.gui import decorators as dev_

LOGGER = logging.getLogger(__name__)
PRE_RELEASE = False
PRE_RELEASE_MODULES = (
    'measure',
    )

# The order in which core windows appear in the selector. Every
# core window must be listed, placeholders included. Windows from
# external plugins follow, sorted by key.
_CORE_ORDER = (  # Not alphabetical: this is the order of buttons
    'pattern_simulator',
    'measure',
    )
_ICON_SIZE = qtc.QSize(200, 122)

# Core windows that are not available in this version, but will
# be in the future. They appear as disabled buttons, unless a window
# with the same name is registered as an extension. Keys are names,
# values are the path to the icon (relative to the viperleed package)
# and the tooltip.
_PLACEHOLDERS = {
    'measure': ('gui/icons/measure.png',
                'Measuring LEED I(V) curves will be available in a future '
                'version of ViPErLEED.'),
    }


def show_pre_release_popup(module_name=''):
    """Show a pop-up informing about pre-release status.

    The current ViPErLEED version is a not meant to be distributed
    without permission, as it is a pre-release.

    Parameters
    ----------
    module_name : str, optional
        The name of the module that is in pre-release stage.
        If not given, no module information is added.

    Returns
    -------
    None.
    """
    module_txt = (f'The {module_name} module of ' if module_name
                  else '')
    txt = (f"{module_txt}ViPErLEED v{__version__} is a pre-release not meant "
           "for public distribution!<p> Contact us at <a href="
           u''"'mailto:riva@iap.tuwien.ac.at'"'>riva@iap.tuwien.ac.at</a> '
           "</p>")
    msg_box = qtw.QMessageBox(qtw.QMessageBox.Information,
                              "Pre-release notice", txt)
    msg_box.exec()


class ViPErLEEDSelectPlugin(ViPErLEEDWindow):
    """Window to pick what to do.

    The windows that can be opened are the extensions registered with
    key 'gui.window.<name>' (see viperleed.plugins), both core and
    from external plugins. They must be ViPErLEEDWindow
    subclasses. They are loaded when the selector is created, not
    when this module is imported. A window that cannot be loaded gets
    a disabled button, whose tooltip explains why.
    """

    def __init__(self, parent=None):
        """Initialize window."""
        if PRE_RELEASE:
            show_pre_release_popup()

        super().__init__(parent)

        self._windows = self._collect_windows()
        self._btns = {name: qtw.QPushButton('') for name in self._windows}
        self._btn_names = {btn: name for name, btn in self._btns.items()}
        self._open_modules = dict.fromkeys(self._windows)
        self._compose()

    def closeEvent(self, event):
        """Reimplement closeEvent to also close open modules."""
        if any(module is not None for module in self._open_modules.values()):
            reply = qtw.QMessageBox.question(
                self, 'Message',
                'Are you sure to quit?\nThis will close all modules!',
                qtw.QMessageBox.Yes | qtw.QMessageBox.No,
                qtw.QMessageBox.No
                )
            if reply == qtw.QMessageBox.No:
                event.ignore()
                return
            # Read the open modules again: some may have been closed,
            # and forgotten, while the question was shown. Only values
            # change while iterating, as closing a module forgets it.
            for module in self._open_modules.values():
                if module is not None:
                    module.close()
        super().closeEvent(event)

    def keyPressEvent(self, event):  # pylint: disable=invalid-name
        """Reimpement to catch Ctrl+Q and Ctrl+W for quitting."""
        if (event.key() in (qtc.Qt.Key_Q, qtc.Qt.Key_W)
                and event.modifiers() == qtc.Qt.ControlModifier):
            self.close()
        super().keyPressEvent(event)

    def _collect_windows(self):
        """Return a dict of the windows that can be opened.

        Returns
        -------
        windows : dict
            Keys are the names of the windows, i.e., the keys of the
            extensions without the 'gui.window.' prefix. Values are
            _WindowEntry objects. Items are sorted in the order in
            which they appear in the selector.
        """
        windows = {}
        prefix_len = len(plugins_api.GUI_WINDOW) + 1
        for extension in plugins_api.iter_extensions(plugins_api.GUI_WINDOW):
            name = extension.key[prefix_len:]
            windows[name] = self._load_window(name, extension)
        for name, (icon, tooltip) in _PLACEHOLDERS.items():
            placeholder = _WindowEntry(
                name,
                pixmap=qtg.QPixmap(resources_path(icon)),
                tooltip=tooltip,
                )
            windows.setdefault(name, placeholder)
        return dict(sorted(windows.items(),
                           key=lambda item: item[1].sort_key))

    def _compose(self):
        """Place children widgets."""
        layout = qtw.QVBoxLayout()

        layout.addWidget(logo_one_line(), alignment=qtc.Qt.AlignHCenter)

        for name, window in self._windows.items():
            button = self._btns[name]
            if window.pixmap is not None:
                button.setIcon(qtg.QIcon(window.pixmap))
                button.setIconSize(_ICON_SIZE)
            else:
                button.setText(name)
            button.setToolTip(window.tooltip)
            button.clicked.connect(self._on_module_open_requested)
            button.setEnabled(window.cls is not None)
            layout.addWidget(button)

        # All buttons as large as the largest one, so that those with
        # a name rather than an icon look the same as the others
        hints = [button.sizeHint() for button in self._btns.values()]
        if hints:
            size = qtc.QSize(max(hint.width() for hint in hints),
                             max(hint.height() for hint in hints))
            for button in self._btns.values():
                button.setFixedSize(size)

        central_widget = qtw.QWidget()
        central_widget.setLayout(layout)
        self.setCentralWidget(central_widget)

        self.setWindowTitle('ViPErLEED')
        self.adjustSize()
        self.setFixedSize(self.size())

        flags = self.windowFlags()
        flags &= ~qtc.Qt.WindowMinimizeButtonHint
        self.setWindowFlags(flags)

        self.move(5, 5)

    def _create_module(self, window):
        """Return a new module for `window`, or None if this fails.

        Both creating the module and setting its extension may run
        code of plugins (e.g., the about_text of the module, if its
        'About' dialog exists already), which may raise anything.
        In this case, show an error message. If setting the extension
        fails, also delete the module.

        Parameters
        ----------
        window : _WindowEntry
            The window to create. Its cls must not be None.

        Returns
        -------
        module : ViPErLEEDWindow or None
            The new module, with its extension set, or None if it
            could not be created.
        """
        # Windows from plugins may raise anything
        try:
            module = window.cls()
        # pylint: disable-next=broad-exception-caught
        except Exception as exc:  # noqa: BLE001
            self._report_open_failure(window, exc)
            return None
        try:
            module.extension = window.extension
        # pylint: disable-next=broad-exception-caught
        except Exception as exc:  # noqa: BLE001
            module.deleteLater()
            self._report_open_failure(window, exc)
            return None
        return module

    @staticmethod
    def _load_window(name, extension):
        """Return a _WindowEntry for the window of `extension`."""
        try:
            cls = extension.load(base=ViPErLEEDWindow)
        except plugins_api.PluginLoadError as exc:
            LOGGER.warning(f'{exc} It cannot be opened from the '
                           'window selector.')
            tooltip = ('<p>This window cannot be opened:</p>'
                       f'<p>{html.escape(str(exc), quote=False)}</p>')
            return _WindowEntry(name, extension=extension, tooltip=tooltip)
        window = _WindowEntry(name, cls=cls, extension=extension)
        if not extension.is_core:
            window.tooltip = (f'Provided by {extension.distribution}. '
                              'Not part of ViPErLEED core.')
        try:
            icon_path = cls.selector_icon_path()
        # The method may be reimplemented by plugins
        # pylint: disable-next=broad-exception-caught
        except Exception as exc:  # noqa: BLE001
            LOGGER.warning(f'Cannot find the icon of window {name!r} '
                           f'from {extension.distribution}. {exc}')
            return window
        if not icon_path:
            return window
        # Load the image now: the file may disappear later
        pixmap = qtg.QPixmap(icon_path)
        if pixmap.isNull():
            LOGGER.warning(f'Icon {icon_path} of window {name!r} from '
                           f'{extension.distribution} not found, or '
                           'not an image.')
        else:
            window.pixmap = pixmap
        return window

    @dev_.print_call
    def _on_module_closed(self, module, *_):
        """Forget `module`, which was closed or deleted.

        This is connected to both the module_closed and the destroyed
        signals of `module`. A module emits module_closed only if its
        closeEvent calls the one of ViPErLEEDWindow: do not rely on
        modules of external plugins to do so. All modules are deleted
        when closed, and emit destroyed then. Only the entry that is
        `module` is forgotten, not, e.g., another module of the same
        name opened after `module` was closed, but before it was
        deleted.

        Parameters
        ----------
        module : ViPErLEEDWindow
            The module that was closed or deleted.
        *_ : object
            Ignored. The object that destroyed carries. It is not
            necessarily `module`, as the destroyed signal may carry
            another Python object for the same Qt object.

        Returns
        -------
        None.
        """
        for name, open_module in self._open_modules.items():
            if open_module is module:
                self._open_modules[name] = None
                break

    @dev_.print_call
    def _on_module_open_requested(self, __checked):
        """Open the requested module.

        If the module is already open, bring it to the front. If it
        cannot be created, show an error message.

        Returns
        -------
        None.
        """
        name = self._btn_names[self.sender()]
        module = self._open_modules[name]

        # Module is already open
        if module is not None:
            move_to_front(module)
            return

        module = self._create_module(self._windows[name])
        if module is None:
            return
        if name in PRE_RELEASE_MODULES:
            show_pre_release_popup(module.name or name)
        self._open_modules[name] = module
        module.module_closed.connect(self._on_module_closed)
        module.destroyed.connect(
            functools.partial(self._on_module_closed, module)
            )
        module.show()

    def _report_open_failure(self, window, exc):
        """Log and show why `window` could not be opened."""
        provider = window.extension.distribution
        msg = (f'Cannot open window {window.name!r} from {provider}. '
               f'{type(exc).__name__}: {exc}')
        LOGGER.error(msg, exc_info=exc)
        if not window.extension.is_core:
            msg += ('\n\nThis window is not part of ViPErLEED core. '
                    'Please report the problem to the authors of '
                    f'{provider.name}.')
        qtw.QMessageBox.critical(self, 'Cannot open window', msg)


@dataclass
class _WindowEntry:
    """A window that the selector shows a button for."""

    name: str
    cls: type = None            # None if it cannot be opened
    extension: plugins_api.Extension = None  # None for placeholders
    pixmap: qtg.QPixmap = None  # The icon, if any
    tooltip: str = ''

    @property
    def sort_key(self):
        """Return a key for sorting windows in the selector.

        Raises
        ------
        RuntimeError
            If this is a core window that is not in _CORE_ORDER.
        """
        if self.extension is not None and not self.extension.is_core:
            return (1, self.extension.key)
        try:
            return (0, _CORE_ORDER.index(self.name))
        except ValueError:
            raise RuntimeError(f'Core window {self.name!r} is missing '
                               f'in {__name__}._CORE_ORDER.') from None
