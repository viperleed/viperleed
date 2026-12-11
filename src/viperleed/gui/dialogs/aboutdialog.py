"""Module aboutdialog of viperleed.gui.dialogs.

Defines the AboutViPErLEED class, the 'About' dialog that is present
on all the windows of ViPErLEED. It tells apart clearly what is part
of ViPErLEED core and what comes from a third-party plugin.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2021-06-29'
__license__ = 'GPLv3+'

import html

from PyQt5 import QtCore as qtc
from PyQt5 import QtGui as qtg
from PyQt5 import QtWidgets as qtw

from viperleed.gui.widgets.lib import AllGUIFonts
from viperleed.gui.widgets.lib import logo_one_line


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
