"""Module aboutdialog of viperleed.gui.dialogs.

Defines the AboutViPErLEED class, the 'About' dialog that is present
on all the windows of ViPErLEED. It tells apart clearly what is part
of ViPErLEED core and what comes from an external plugin.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2021-06-29'
__license__ = 'GPLv3+'

__all__ = (
    'AboutViPErLEED',
    )

import html

from PyQt5 import QtCore as qtc
from PyQt5 import QtGui as qtg
from PyQt5 import QtWidgets as qtw

from viperleed.gui.widgets.lib import AllGUIFonts
from viperleed.gui.widgets.lib import logo_one_line

# The largest fraction of the available height of the shortest screen
# that the dialog takes. Taking the shortest screen, the dialog fits
# into all screens, also while it is dragged from one to another.
_MAX_SCREEN_FRACTION = 0.9

# Labels of Project-URL metadata that point to where problems should
# be reported, normalized (see DistributionInfo.find_url)
_REPORT_URL_LABELS = (
    'bugreports',
    'bugs',
    'bugtracker',
    'issues',
    'issuetracker',
    'tracker',
    )
_TEXT_WIDTH = 550  # Pixels


class AboutViPErLEED(qtw.QWidget):
    """Window showing information about ViPErLEED.

    Windows of external plugins get a separate section, above the
    information about ViPErLEED, stating which plugin provides them,
    that the plugin is not part of ViPErLEED core, where its
    documentation is (if it gives a URL for it), and where to report
    problems. The two sections are then separated by a line, and each
    starts with a title. The text scrolls if the dialog would be taller
    than a fraction of the shortest screen, while the logo and the
    'Close' button stay in place.
    """

    def __init__(self, parent=None, *, external=False,
                 distribution=None, plugin_text=''):
        """Initialize dialog.

        Parameters
        ----------
        parent : QWidget, optional
            The parent of this widget. Default is None.
        external : bool, optional
            Whether the window that this dialog is about is provided
            by an external plugin rather than by ViPErLEED core.
            If True, a separate section about the plugin is shown.
            Default is False.
        distribution : DistributionInfo, optional
            Information about the distribution that provides the
            window. Used only if `external`. Default is None,
            i.e., unknown.
        plugin_text : str, optional
            Further rich text about the window shown in the section
            about the plugin. Used only if `external`. Default
            is an empty string.
        """
        self.external = external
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

    def set_plugin(self, *, external=False, distribution=None,
                   plugin_text=''):
        """Change the information about the plugin of the window.

        The text of this dialog is rebuilt, and the dialog resized
        to fit it. Everything else (e.g., the window title) is kept.
        If the dialog is visible, it stays within its screen.

        Parameters
        ----------
        external : bool, optional
            Whether the window that this dialog is about is provided
            by an external plugin rather than by ViPErLEED core.
            If True, a separate section about the plugin is shown.
            Default is False.
        distribution : DistributionInfo, optional
            Information about the distribution that provides the
            window. Used only if `external`. Default is None,
            i.e., unknown.
        plugin_text : str, optional
            Further rich text about the window shown in the section
            about the plugin. Used only if `external`. Default
            is an empty string.

        Returns
        -------
        None.
        """
        self.external = external
        self.distribution = distribution
        self.plugin_text = plugin_text
        # The scroll area deletes the widget it had before, but it
        # does not tell the layout that its sizeHint changed
        self._scroll.setWidget(self._make_text())
        self._scroll.updateGeometry()
        self._fit_to_screens()
        if self.isVisible():
            self._move_within_screen(self.frameGeometry(), self.screen())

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
        rect = self.frameGeometry()
        rect.moveCenter(widget.frameGeometry().center())
        self._move_within_screen(rect, widget.screen())
        self.show()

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

    @staticmethod
    def _find_report_url(dist):
        """Return the URL of DistributionInfo `dist` for problems."""
        return (dist.find_url(_REPORT_URL_LABELS)
                or dist.find_url(('homepage',)))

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
        max_height = int(max_height * _MAX_SCREEN_FRACTION)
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

    def _make_core_text(self):
        """Return a label with information about ViPErLEED core.

        For windows of external plugins, the text starts with a
        'ViPErLEED core' title.
        """
        iv_it = '<em>I</em>(<em>V</em>)'
        papers = (
            'F. Kraushofer, A. M. Imre, G. Franceschi, T. Kißlinger, '
            'E. Rheinfrank, M. Schimd, U. Diebold, L. Hammer, and M. Riva, '
            f'ViPErLEED package I: Calculation of  {iv_it} curves and '
            'structural optimization, '
            '<a href=https://doi.org/10.1103/PhysRevResearch.7.013005>'
            'Phys. Rev. Res. <B>7</B>, 013005 (2025)</a>.',
            'M. Schmid, F. Kraushofer, A. M. Imre, T. Kißlinger, '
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
            'Tilman Kißlinger',
            'Florian Dörr',
            'Alexandra Mia Imre',
            # 'Bernhard Mayr',
            # 'Christoph Pfungen',
            # 'Stefan Mitterhofer',
        )

        title = self._title('ViPErLEED core') if self.external else ''
        return self._make_label(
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
            'State Physics</a> of the FAU Erlangen-Nɒrnberg.<p>'
            f'Contributors: {", ".join(contrib)}',
            'core_text',
            )

    @staticmethod
    def _make_label(text, name):
        """Return a word-wrapped label with rich `text` and `name`."""
        label = qtw.QLabel(text)
        label.setObjectName(name)
        font = AllGUIFonts().labelFont
        font.setPointSize(9)
        label.setFont(font)
        label.setWordWrap(True)
        label.setMaximumWidth(_TEXT_WIDTH)
        label.setOpenExternalLinks(True)
        label.ensurePolished()
        return label

    def _make_plugin_text(self):
        """Return a label about the plugin that provides a window."""
        dist = self.distribution
        not_core = 'It is <b>not</b> part of ViPErLEED core.'
        if dist is None:
            text = (f'{self._title("External plugin")}This tool is '
                    'provided by an external plugin. '
                    f'{not_core} Please report problems to the authors '
                    'of the plugin.')
            return self._make_label(text, 'plugin_text')
        name = html.escape(dist.name)
        provider = ' '.join(html.escape(s) for s in (dist.name, dist.version)
                            if s)
        text = (f'{self._title(f"External plugin: {dist.name}")}'
                f'This tool is provided by <b>{provider}</b>')
        if dist.authors:
            text += f', by {html.escape(dist.authors)}'
        text += f'. {not_core} '
        docs = html.escape(dist.documentation_url)
        if docs:
            text += (f'The documentation of {name} is at '
                     f'<a href="{docs}">{docs}</a>. ')
        url = self._find_report_url(dist)
        if url:
            url = html.escape(url)
            text += f'Please report problems at <a href="{url}">{url}</a>.'
        else:
            text += f'Please report problems to the authors of {name}.'
        if dist.summary:
            text += f'<p><em>{html.escape(dist.summary)}</em>'
        if self.plugin_text:
            text += f'<p>{self.plugin_text}'
        return self._make_label(text, 'plugin_text')

    def _make_text(self):
        """Return a widget with all the text, for the scroll area."""
        layout = qtw.QVBoxLayout()
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(20)
        if self.external:
            line = qtw.QFrame()
            line.setFrameShape(qtw.QFrame.HLine)
            line.setFrameShadow(qtw.QFrame.Sunken)
            layout.addWidget(self._make_plugin_text())
            layout.addWidget(line)
        layout.addWidget(self._make_core_text())

        text = qtw.QWidget()
        text.setLayout(layout)
        text.setFixedWidth(_TEXT_WIDTH)
        text.setFixedHeight(text.heightForWidth(_TEXT_WIDTH))
        return text

    def _move_within_screen(self, rect, screen):
        """Move this dialog to `rect`, shifted to stay within `screen`.

        Parameters
        ----------
        rect : QRect
            The desired frame geometry of this dialog. Its size
            should be the one of the frame of this dialog.
        screen : QScreen
            The screen within whose available geometry the dialog
            is kept.

        Returns
        -------
        None.
        """
        available = screen.availableGeometry()
        rect.moveLeft(max(available.left(),
                          min(rect.left(), available.right() - rect.width())))
        rect.moveTop(max(available.top(),
                         min(rect.top(), available.bottom() - rect.height())))
        self.move(rect.topLeft())

    @staticmethod
    def _title(title):
        """Return rich text for the title of a section of the text."""
        return f'<p style="font-size:large"><b>{html.escape(title)}</b></p>'
