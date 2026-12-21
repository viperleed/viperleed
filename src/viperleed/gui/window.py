"""Module window of viperleed.gui.

Defines the ViPErLEEDWindow class from which all top-level windows
of the ViPErLEED graphical user interface, also those of plugins,
should inherit. Any concrete implementation of a window should use
super().closeEvent() if it wants to accept a closeEvent() rather
than just .accept()ing the event.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2021-06-29'
__license__ = 'GPLv3+'

__all__ = (
    'ViPErLEEDWindow',
    )

import sys

from PyQt5 import QtCore as qtc
from PyQt5 import QtGui as qtg
from PyQt5 import QtWidgets as qtw

from viperleed.gui.constants import LOGO
from viperleed.gui.dialogs.aboutdialog import AboutViPErLEED

if sys.version_info >= (3, 10):
    import importlib.resources as importlib_resources
else:
    # The backport handles also packages on sys.path, and namespace
    # packages. See also viperleed.calc.lib.matplotlib_utils.
    import importlib_resources


# TODO: find a nice way to set up a default menu with
# icons that are common to all ViPErLEEDWindow windows.
# The main difficulty is having instance-dependent tool-tips.

# Probably best to rather load settings from a settings.ini
# file (or similarly named) that must be contained in the
# __path__ of the __module__ that defines the window class.

class ViPErLEEDWindow(qtw.QMainWindow):
    """Base class for the top-level windows of ViPErLEED.

    Windows are registered as extensions with key 'gui.window.<name>'
    (see viperleed.plugins), and can then be opened from the window
    selector of ViPErLEED (see viperleed.gui.selectplugin).

    Attributes
    ----------
    about_text : str
        Class attribute. Optional rich text with information about
        this window, shown in its 'About' dialog. For windows of
        external plugins, it appears in the box about the plugin,
        separate from the one about ViPErLEED core.
    extension : Extension or None
        The viperleed.plugins.api.Extension from which this
        window was loaded. Set by the window selector after the window
        has been created (i.e., after __init__). None if the window
        was created otherwise. When set, the 'About' dialog, if it
        exists already, is updated.
    name : str
        The name of this window. Read-only.
    selector_icon : str
        Class attribute. Path to the image shown on the button that
        opens this window in the window selector, relative to the
        top-level package of the module that defines the class
        (e.g., 'icons/my_window.png' for an image in folder 'icons'
        of package 'my_plugin', if the class is in module
        'my_plugin.window'). The image should be about 200x122
        pixels. If empty, the button shows the name of the window.
    """

    about_text = ''
    selector_icon = ''

    module_closed = qtc.pyqtSignal(object)  # The class being destroyed

    # screen_changed tracks changes of screen. This signal carries
    # the old and the new screen objects. This  signal is emitted
    # only after the window is dropped onto the new screen. It can
    # be connected in subclasses, e.g., to adapt the size of the
    # window when the screen is changed.
    screen_changed = qtc.pyqtSignal(qtg.QScreen, qtg.QScreen)

    def __init__(self, parent=None, name=''):
        """Initialize module.

        Parameters
        ----------
        parent : QWidget, optional
            The parent widget of this window. Typically not given,
            as windows are usually independent, top-level ones.
            Default is None.
        name : str. optional
            Name of the window. Default is an empty string.
        """
        super().__init__(parent)
        self.about_action = qtw.QAction("About")
        self._about = None  # Created when first accessed
        self._extension = None
        self._name = name

        self.setAttribute(qtc.Qt.WA_DeleteOnClose)
        self.setWindowIcon(qtg.QIcon(LOGO))

        # Native windows are a little slower to draw, but offer
        # the advantage of giving access to windowHandler() (a
        # QWindow), which has a screenChanged signal.
        self.setAttribute(qtc.Qt.WA_NativeWindow)

        # __screens keeps track of the old
        # and new screens of the window
        self.__screens = {'old': self.screen(),
                          'new': self.screen()}

        self.__compose()
        self.__connect()
        self.installEventFilter(self)

    @property
    def about_dialog(self):
        """Return the 'About' dialog of this window.

        The dialog is created the first time this property is
        accessed (e.g., by the __init__ of a subclass, which may
        customize it). It shows information about the extension from
        which this window comes. Its text is updated whenever the
        extension is set (e.g., by the window selector, after the
        window was created).

        Returns
        -------
        about_dialog : AboutViPErLEED
            The dialog. It contains a separate box about the plugin
            that provides this window, unless this window is part of
            ViPErLEED core.
        """
        if self._about is None:
            self._about = AboutViPErLEED(**self._about_plugin_info())
        return self._about

    @property
    def extension(self):
        """Return the Extension from which this window was loaded."""
        return self._extension

    @extension.setter
    def extension(self, extension):
        """Set the Extension from which this window was loaded.

        If the 'About' dialog exists already, its text is updated
        to show information about `extension`. The dialog is not
        created otherwise.

        Parameters
        ----------
        extension : Extension or None
            The viperleed.plugins.api.Extension that provides this
            window, if any.
        """
        self._extension = extension
        if self._has_about_dialog:
            self._about.set_plugin(**self._about_plugin_info())

    @property
    def is_core(self):
        """Return whether this window is part of ViPErLEED core.

        Returns
        -------
        is_core : bool
            Whether the extension that provides this window is a
            core one. If this window was not created from an
            extension, whether its class is defined in viperleed.
        """
        if self.extension is not None:
            return self.extension.is_core
        return type(self).__module__.startswith('viperleed.')

    @property
    def name(self):
        """Return the name of this window."""
        return self._name

    @property
    def old_screen(self):
        """Return the last screen of the window."""
        return self.__screens['old']

    @old_screen.setter
    def old_screen(self, old_screen):
        """Set the last screen of the window."""
        self.__screens['old'] = old_screen

    @property
    def new_screen(self):
        """Return the new screen of the window."""
        return self.__screens['new']

    @new_screen.setter
    def new_screen(self, new_screen):
        """Set the new screen of the window.

        This is also the slot connected to the screenChanged
        signal of the native QWindow holding this QMainWindow

        Parameters
        ----------
        new_screen : QScreen
            The new screen object

        Emits
        -----
        screen_changed
            If the screen actually changed
        """
        self.__screens['new'] = new_screen
        if self.new_screen != self.old_screen:
            self.screen_changed.emit(self.old_screen, self.new_screen)
            self.old_screen = self.new_screen

    @classmethod
    def selector_icon_path(cls):
        """Return the absolute path to the selector_icon of this class.

        Returns
        -------
        path : str
            The path to the image file referenced by selector_icon,
            relative to the top-level package of the module of this
            class. The file may not exist. An empty string if no
            selector_icon is given.
        """
        if not cls.selector_icon:
            return ''
        package = cls.__module__.partition('.')[0]
        return str(importlib_resources.files(package) / cls.selector_icon)

    # TODO: check that it works nicely with multiple
    # monitors and different DPIs & scaling!
    def center_on_screen(self):
        """Center the window in the current screen."""
        window_rect = self.frameGeometry()
        screen_center = qtw.qApp.desktop().availableGeometry(self).center()
        window_rect.moveCenter(screen_center)
        self.move(window_rect.topLeft())

    def eventFilter(self,                # pylint: disable=invalid-name
                    watched_object, event):
        """Extend eventFilter to filter events.

        The following events are currently processed:
            atc.QEvent.NonClientAreaMouseButtonRelease
                Triggered when the window has been moved and the
                mouse button is release. The window is resized
                to a dimension that fits the current screen. The
                event is then processed normally.

        Returns
        -------
        reject_event : bool
            True if the event should not be processed.
        """
        if event.type() == qtc.QEvent.NonClientAreaMouseButtonPress:
            self.old_screen = self.screen()
        elif event.type() == qtc.QEvent.NonClientAreaMouseButtonRelease:
            self.new_screen = self.screen()
        return super().eventFilter(watched_object, event)

    def closeEvent(self, event):       # pylint: disable=invalid-name
        """Reimplement closeEvent to emit a module_closed.

        The 'About' dialog, if any, is closed too.
        """
        if self._has_about_dialog:
            self.about_dialog.close()
        self.module_closed.emit(self)
        super().closeEvent(event)

    def keyPressEvent(self, event):    # pylint: disable=invalid-name
        """Extend keyPressEvent to close 'About' on 'Esc'."""
        if event.key() == qtc.Qt.Key_Escape and self._has_about_dialog:
            self.about_dialog.hide()
        super().keyPressEvent(event)

    def mousePressEvent(self, event):  # pylint: disable=invalid-name
        """Reimplement QMainWindow.mousePressEvent.

        The reimplementation closes the 'About' dialog if visible
        whenever a mouse click occurs on the window.

        This works so-so, as events may be filtered by children
        and not propagated. This is the case especially for
        disabled children widgets.

        Parameters
        ----------
        event : QMouseEvent
            The mouse-press event itself.

        Returns
        -------
        None.
        """
        if self._has_about_dialog and self.about_dialog.isVisible():
            self.about_dialog.close()
        super().mousePressEvent(event)

    @property
    def _has_about_dialog(self):
        """Return whether the 'About' dialog was already created."""
        return self._about is not None

    def __compose(self):
        """Prepare a basic menu bar that all modules will have."""
        menu = self.menuBar()
        menu.addAction(self.about_action)

    def __connect(self):
        """Connect relevant signals to slots."""
        self.about_action.triggered.connect(self._show_about)

    def _about_plugin_info(self):
        """Return keyword arguments about the plugin for 'About'.

        Returns
        -------
        info : dict
            Keyword arguments for AboutViPErLEED (and for its
            set_plugin method) describing the plugin that provides
            this window: whether it is external, its distribution
            (None if unknown), and the about_text of this window
            (only for external plugins).
        """
        external = not self.is_core
        extension = self.extension
        return {
            'external': external,
            'distribution': extension.distribution if extension else None,
            'plugin_text': self.about_text if external else '',
            }

    def _show_about(self, *_):
        """Show the 'About' dialog of this window, on top of it."""
        self.about_dialog.show_over(self)
