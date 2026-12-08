"""Module pluginsbase of viperleed.gui.

Defines the ViPErLEEDPluginBase class from which all top-level GUI
"plugins" of ViPErLEED should inherit. Any concrete implementation
of a plugin should use super().closeEvent() if it wants to accept a
closeEvent() rather than just .accept()ing the event.
The AboutViPErLEED class is also defined, a common 'About' dialog
that is present on all subclasses of ViPErLEEDPluginBase. It tells
apart clearly what is part of ViPErLEED core and what comes from a
third-party plugin.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2021-06-29'
__license__ = 'GPLv3+'

import html
import sys

from PyQt5 import QtCore as qtc
from PyQt5 import QtGui as qtg
from PyQt5 import QtWidgets as qtw

from viperleed.gui.constants import LOGO
from viperleed.gui.helpers import resources_path
from viperleed.gui.widgets.lib import AllGUIFonts

if sys.version_info >= (3, 10):
    import importlib.resources as importlib_resources
else:
    # The backport handles also packages on sys.path, and namespace
    # packages. See also viperleed.calc.lib.matplotlib_utils.
    import importlib_resources


def logo_one_line():
    """Return a QLabel with the one-liner ViPErLEED logo."""
    logo_pixmap = qtg.QPixmap(resources_path(
            'gui/icons/viperleed_logo_oneline_200x38.png'
            ))
    logo = qtw.QLabel()
    logo.setPixmap(logo_pixmap)
    return logo


# TODO: find a nice way to set up a default menu with
# icons that are common to all ViPErLEEDPluginBase windows.
# The main difficulty is having instance-dependent tool-tips.

# Probably best to rather load settings from a settings.ini
# file (or similarly named) that must be contained in the
# __path__ of the __module__ that defines the plug-in class.

# Disable: one more than allowed, as the 'About' dialog is created
# only when first shown (see about_dialog), once the extension that
# provides the window is known. Hence, the window keeps both, and the
# description to pass on to the dialog. Grouping them would only make
# them harder to access.
# pylint: disable-next=too-many-instance-attributes
class ViPErLEEDPluginBase(qtw.QMainWindow):
    """Base class for the main window of a ViPErLEED plug-in.

    Windows are registered as extensions with key 'gui.window.<name>'
    (see viperleed.plugins), and can then be opened from the window
    selector of ViPErLEED (see viperleed.gui.selectplugin).

    Attributes
    ----------
    about_text : str
        Class attribute. Optional rich text with information about
        this window, shown in its 'About' dialog. For windows of
        third-party plugins, it appears in the box about the plugin,
        separate from the one about ViPErLEED core.
    extension : Extension or None
        The viperleed.plugins.api.Extension from which this
        window was loaded. Set by the window selector after the window
        has been created. None if the window was created otherwise.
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

    def __init__(self, parent=None, name='', description=''):
        """Initialize module.

        Parameters
        ----------
        parent : QWidget, optional
            The parent widget of this plug-in window. Typically
            not given as plug-ins are usually independent, top
            level windows. Default is None.
        name : str. optional
            Name of the plug-in. Currently unused. Default is
            an empty string.
        description : str, optional
            Verbose description of plug-in. Currently unused.
            Default is an empty string
        """
        super().__init__(parent)
        self.name = name
        self.extension = None
        self.about_action = qtw.QAction("About")
        self._description = description
        self._about = None  # Created when first shown

        self.setAttribute(qtc.Qt.WA_DeleteOnClose)
        self.setWindowIcon(qtg.QIcon(LOGO))

        # Native windows are a little slower to draw, but offer
        # the advantage of giving access to windowHandler() (a
        # QWindow), which has a screenChanged signal.
        self.setAttribute(qtc.Qt.WA_NativeWindow)

        # __screens keeps track of the old
        # and new screens of the plug-in
        self.__screens = {'old': self.screen(),
                          'new': self.screen()}

        self.__compose()
        self.__connect()
        self.installEventFilter(self)

    @property
    def about_dialog(self):
        """Return the 'About' dialog of this window.

        The dialog is created the first time this property is
        accessed. This way, it knows the extension from which this
        window comes, also when this is set after creating the window.

        Returns
        -------
        about_dialog : AboutViPErLEED
            The dialog. It contains a separate box about the plugin
            that provides this window, unless this window is part of
            ViPErLEED core.
        """
        if self._about is None:
            third_party = not self.is_core
            extension = self.extension
            self._about = AboutViPErLEED(
                module_name=self.name,
                module_description=self._description,
                third_party=third_party,
                distribution=extension.distribution if extension else None,
                plugin_text=self.about_text if third_party else '',
                )
        return self._about

    @property
    def is_core(self):
        """Return whether this window is part of ViPErLEED core.

        Returns
        -------
        is_core : bool
            Whether the extension that provides this window is a
            built-in one. If this window was not created from an
            extension, whether its class is defined in viperleed.
        """
        if self.extension is not None:
            return self.extension.is_builtin
        return type(self).__module__.startswith('viperleed.')

    @property
    def old_screen(self):
        """Return the last screen of the plug-in."""
        return self.__screens['old']

    @old_screen.setter
    def old_screen(self, old_screen):
        """Set the last screen of the plug-in."""
        self.__screens['old'] = old_screen

    @property
    def new_screen(self):
        """Return the new screen of the plug-in."""
        return self.__screens['new']

    @new_screen.setter
    def new_screen(self, new_screen):
        """Set the new screen of the plug-in.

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
        """Reimplement closeEvent to emit a module_closed."""
        self.module_closed.emit(self)
        super().closeEvent(event)

    def keyPressEvent(self, event):    # pylint: disable=invalid-name
        """Extend keyPressEvent to close 'About' on 'Esc'."""
        if event.key() == qtc.Qt.Key_Escape and self._about is not None:
            self._about.hide()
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
        if self._about is not None and self._about.isVisible():
            self._about.close()
        super().mousePressEvent(event)

    def __compose(self):
        """Prepare a basic menu bar that all modules will have."""
        menu = self.menuBar()
        menu.addAction(self.about_action)

    def __connect(self):
        """Connect relevant signals to slots."""
        self.about_action.triggered.connect(self._show_about)

    def _show_about(self, *_):
        """Show the 'About' dialog of this window, on top of it."""
        self.about_dialog.show_over(self)


class AboutViPErLEED(qtw.QWidget):
    """Window showing information about ViPErLEED.

    Windows of third-party plugins get a separate section, above the
    information about ViPErLEED, stating which plugin provides them,
    that the plugin is not part of ViPErLEED core, and where to report
    problems. The two sections are then separated by a line, and each
    starts with a title. The text scrolls if the dialog would be taller
    than a fraction of the shortest screen, while the logo and the
    'Close' button stay in place.
    """

    # The largest fraction of the available height of the shortest
    # screen that the dialog takes, and the width of its text, in
    # pixels. Taking the shortest screen, the dialog fits into all
    # screens, also while it is dragged from one to another.
    _max_screen_fraction = 0.9
    _text_width = 550

    # Labels of Project-URL metadata that point to where problems
    # should be reported, normalized (lowercase, alphanumeric only)
    _report_url_labels = (
        'bugreports',
        'bugs',
        'bugtracker',
        'issues',
        'issuetracker',
        'tracker',
        )

    # pylint: disable-next=too-many-arguments
    def __init__(self, parent=None, module_name='',  # noqa: PLR0913
                 module_description='', *, third_party=False,
                 distribution=None, plugin_text=''):
        """Initialize module.

        Parameters
        ----------
        parent : QWidget, optional
            The parent of this widget. Default is None.
        module_name : str, optional
            The name of the window that this dialog is about.
            Currently unused. Default is an empty string.
        module_description : str, optional
            A description of the window. Currently unused.
            Default is an empty string.
        third_party : bool, optional
            Whether the window that this dialog is about is provided
            by a third-party plugin rather than by ViPErLEED core.
            If True, a separate box about the plugin is shown.
            Default is False.
        distribution : DistributionInfo, optional
            Information about the distribution that provides the
            window. Used only if `third_party`. Default is None,
            i.e., unknown.
        plugin_text : str, optional
            Further rich text about the window shown in the box
            about the plugin. Used only if `third_party`. Default
            is an empty string.
        """
        self.module_name = module_name
        self.module_description = module_description
        self.third_party = third_party
        self.distribution = distribution
        self.plugin_text = plugin_text
        self._close_btn = qtw.QPushButton('Close')
        self._scroll = qtw.QScrollArea()  # Around the text

        super().__init__(parent)
        self.setWindowFlags(qtc.Qt.Tool
                            | qtc.Qt.WindowTitleHint
                            | qtc.Qt.CustomizeWindowHint
                            | qtc.Qt.WindowTitleHint)
        self.setWindowTitle('About ViPErLEED')

        self._compose()
        self._connect()

    def show_over(self, widget):
        """Show this dialog centered on `widget`.

        Parameters
        ----------
        widget : QWidget
            The widget on top of which the dialog is shown, typically
            the window that this dialog is about. The dialog is kept
            within the screen on which `widget` is.

        Returns
        -------
        None.
        """
        self._fit_to_screens()  # Screens may have changed
        screen = widget.screen()
        rect = self.frameGeometry()
        rect.moveCenter(widget.frameGeometry().center())
        available = screen.availableGeometry()
        rect.moveLeft(max(available.left(),
                          min(rect.left(), available.right() - rect.width())))
        rect.moveTop(max(available.top(),
                         min(rect.top(), available.bottom() - rect.height())))
        self.move(rect.topLeft())
        self.show()

    @classmethod
    def _find_report_url(cls, urls):
        """Return the URL in `urls` where to report problems."""
        for label, url in urls.items():
            normalized = ''.join(c for c in label.lower() if c.isalnum())
            if normalized in cls._report_url_labels:
                return url
        return urls.get('Homepage', '')

    def _compose(self):
        """Set up children widgets."""
        layout = qtw.QVBoxLayout()
        layout.setSpacing(20)
        layout.addWidget(logo_one_line(), alignment=qtc.Qt.AlignHCenter)
        layout.addWidget(self._scroll)
        layout.addWidget(self._close_btn)
        self.setLayout(layout)

        self._scroll.setWidget(self._make_text())
        self._scroll.setFrameShape(qtw.QFrame.NoFrame)
        self._scroll.setHorizontalScrollBarPolicy(qtc.Qt.ScrollBarAlwaysOff)
        self._scroll.setVerticalScrollBarPolicy(qtc.Qt.ScrollBarAsNeeded)

        palette = self.palette()
        palette.setColor(palette.Background, qtc.Qt.white)
        self.setAutoFillBackground(True)
        self.setPalette(palette)
        self._fit_to_screens()

    def _connect(self):
        """Connect signals."""
        self._close_btn.clicked.connect(self.close)

    def _fit_to_screens(self):
        """Resize this dialog to fit into all screens.

        The dialog is as tall as its contents, but never taller than
        a fraction of the available height of the shortest screen. If
        the text does not fit, it gets a vertical scroll bar.

        Returns
        -------
        None.
        """
        max_height = min(screen.availableGeometry().height()
                         for screen in qtg.QGuiApplication.screens())
        max_height = int(max_height * self._max_screen_fraction)
        # The sizeHint of a QScrollArea is bounded, but it is the same
        # in the sizeHint of the layout: the difference is the height
        # of the logo, the button, the spacing, and the margins.
        text = self._scroll.widget()
        others = self.layout().sizeHint().height()
        others -= self._scroll.sizeHint().height()
        height = others + text.height()
        margins = self.layout().contentsMargins()
        width = text.width() + margins.left() + margins.right()
        if height > max_height:  # Make room for the scroll bar
            height = max_height
            width += self.style().pixelMetric(qtw.QStyle.PM_ScrollBarExtent)
            width += margins.right()  # Between text and scroll bar
        self.setFixedSize(width, height)

    def _make_core_text(self, max_width):
        """Return a label with information about ViPErLEED core.

        For windows of third-party plugins, the text starts with a
        'ViPErLEED core' title.
        """
        iv_it = '<em>I</em>(<em>V</em>)'
        papers = (
            'F. Kraushofer, A. M. Imre, G. Franceschi, T. Ki\u00dflinger, '
            'E. Rheinfrank, M. Schimd, U. Diebold, L. Hammer, and M. Riva, '
            f'ViPErLEED package I: Calculation of  {iv_it} curves and '
            'structural optimization, '
            '<a href=https://doi.org/10.1103/PhysRevResearch.7.013005>'
            'Phys. Rev. Res. <B>7</B>, 013005 (2025)</a>.',
            'M. Schmid, F. Kraushofer, A. M. Imre, T. Ki\u00dflinger, '
            'L. Hammer, U. Diebold, and M. Riva, '
            'ViPErLEED package II: Spot tracking, extraction, and processing '
            f'of {iv_it} curves, '
            '<a href=https://doi.org/10.1103/PhysRevResearch.7.013006>'
            'Phys. Rev. Res. <B>7</B>, 013006 (2025)</a>.',
            # 'X. Y, X. Y, and X. Y, ViPErLEED III, <I>Journal</I> <B>Vol</B>, '
            # 'pages (2022).',
            )
        papers = tuple(f'<li>{p}</li>' for p in papers)
        contrib = (
            'Michele Riva',
            'Florian Kraushofer',
            'Michael Schmid',
            'Lutz Hammer',
            'Tilman Ki\u00dflinger',
            'Florian D\u00f6rr',
            'Alexandra Mia Imre',
            # 'Bernhard Mayr',
            # 'Christoph Pfungen',
            # 'Stefan Mitterhofer',
        )

        title = self._title('ViPErLEED core') if self.third_party else ''
        txt = self._make_label(
            f'{title}{__copyright__}<p>'
            '<p>ViPErLEED (i.e., the Vienna Package for Erlangen LEED) is an '
            f'open-source project that aims at making LEED {iv_it} accessible '
            'to the broad scientific community for solving surface structures.'
            '<p>Should you find ViPErLEED useful, we are happy to receive '
            'citation to our papers:<p><ul>'
            f'{"".join(papers)}</ul><p>'
            'ViPErLEED includes tools for measuring and analyzing '
            f'LEED-{iv_it} data. It can calculate theoretical {iv_it} curves '
            'from a structural model, and optimize this model to best match '
            'experimental data. You can find more information by visiting our '
            '<a href=https://www.viperleed.org>documentation page</a>.'
            #, or using the <U>H</U>elp.'   # We have no Help
            '<p>The most recent code is available on our GitHub repository '
            '<a href="https://github.com/viperleed">github.com/viperleed</a>, '
            'and is released under the GNU General Public License '
            '<a href="https://www.gnu.org/licenses/gpl-3.0">version 3</a>'
            ' or later.<p>Bugs can be reported using the GitHub '
            '<a href="https://github.com/viperleed/viperleed/issues">Issues'
            '</a> or via email (<a href="mailto:riva@iap.tuwien.ac.at">'
            'riva@iap.tuwien.ac.at</a>).<p>ViPErLEED is developed as a '
            'collaboration between the Surface Physics group at the '
            '<a href="https://www.iap.tuwien.ac.at/www/surface/index">'
            'Institute of Applied Physics</a> of the TU Wien, and the '
            '<a href="https://www.fkp.physik.nat.fau.eu/">Chair of Solid '
            'State Physics</a> of the FAU Erlangen-N\u0252rnberg.<p>'
            f'Contributors: {", ".join(contrib)}',
            max_width,
            'core_text',
            )
        return txt

    @staticmethod
    def _make_label(text, max_width, name):
        """Return a word-wrapped label with rich `text` and `name`."""
        label = qtw.QLabel(text)
        label.setObjectName(name)
        font = AllGUIFonts().labelFont
        font.setPointSize(9)
        label.setFont(font)
        label.setWordWrap(True)
        label.setMaximumWidth(max_width)
        label.setOpenExternalLinks(True)
        label.ensurePolished()
        return label

    def _make_plugin_text(self, max_width):
        """Return a label about the plugin that provides a window."""
        dist = self.distribution
        not_core = ('It is <b>not</b> part of ViPErLEED core, and is not '
                    'developed by the ViPErLEED developers.')
        if dist is None:
            text = (f'{self._title("Third-party plugin")}This tool is '
                    'provided by a third-party plugin. '
                    f'{not_core} Please report problems to the authors '
                    'of the plugin.')
            return self._make_label(text, max_width, 'plugin_text')
        name = html.escape(dist.name)
        provider = ' '.join(html.escape(s) for s in (dist.name, dist.version)
                            if s)
        text = (f'{self._title(f"Third-party plugin: {dist.name}")}'
                f'This tool is provided by <b>{provider}</b>')
        if dist.authors:
            text += f', by {html.escape(dist.authors)}'
        text += f'. {not_core} '
        url = self._find_report_url(dist.urls)
        if url:
            url = html.escape(url)
            text += f'Please report problems at <a href="{url}">{url}</a>.'
        else:
            text += f'Please report problems to the authors of {name}.'
        if dist.summary:
            text += f'<p><em>{html.escape(dist.summary)}</em>'
        if self.plugin_text:
            text += f'<p>{self.plugin_text}'
        return self._make_label(text, max_width, 'plugin_text')

    def _make_text(self):
        """Return a widget with all the text, for the scroll area."""
        layout = qtw.QVBoxLayout()
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(20)
        if self.third_party:
            line = qtw.QFrame()
            line.setFrameShape(qtw.QFrame.HLine)
            line.setFrameShadow(qtw.QFrame.Sunken)
            layout.addWidget(self._make_plugin_text(self._text_width))
            layout.addWidget(line)
        layout.addWidget(self._make_core_text(self._text_width))

        text = qtw.QWidget()
        text.setLayout(layout)
        text.setFixedWidth(self._text_width)
        text.setFixedHeight(text.heightForWidth(self._text_width))
        return text

    @staticmethod
    def _title(title):
        """Return rich text for the title of a section of the text."""
        return f'<p style="font-size:large"><b>{html.escape(title)}</b></p>'
