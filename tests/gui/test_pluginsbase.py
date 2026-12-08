"""Tests for module pluginsbase of viperleed.gui."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from pathlib import Path
from types import SimpleNamespace

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.plugins.api import DistributionInfo

_MODULE = 'viperleed.gui.pluginsbase'
_ISSUES = 'https://example.org/issues'
_HOME = 'https://example.org'


@fixture(name='label_text')
def fixture_label_text(qtw):
    """Return a function that returns the text of a label of an About.

    The label is identified by its object name. The function returns
    None if there is no such label.
    """
    def _text(about, name):
        label = about.findChild(qtw.QLabel, name)
        return None if label is None else label.text()
    return _text


@fixture(name='module')
def fixture_module(import_with_qt):
    """Return the pluginsbase module."""
    return import_with_qt(_MODULE)


class TestAboutViPErLEED:
    """Tests for the AboutViPErLEED dialog."""

    _report_urls = {
        'bug tracker': ({'Homepage': _HOME, 'Bug Tracker': _ISSUES}, _ISSUES),
        'homepage': ({'Homepage': _HOME, 'Source': 'src'}, _HOME),
        'issues': ({'Issues': _ISSUES, 'Homepage': _HOME}, _ISSUES),
        'none': ({'Source': 'src'}, ''),
        }

    @fixture(name='make_about')
    def fixture_make_about(self, module, qtbot):
        """Return a function that makes an AboutViPErLEED."""
        def _make(**kwargs):
            about = module.AboutViPErLEED(**kwargs)
            qtbot.addWidget(about)
            return about
        return _make

    def test_core(self, make_about, label_text):
        """Check that core windows show only the core information."""
        about = make_about()
        text = label_text(about, 'core_text')
        assert 'ViPErLEED' in text
        assert 'ViPErLEED core' not in text  # No title
        assert label_text(about, 'plugin_text') is None

    def test_fit_to_screens_no_scroll(self, make_about, module, mocker,
                                      qtbot):
        """Check that there is no scroll bar if the text fits."""
        # pylint: disable=protected-access
        mocker.patch.object(module.AboutViPErLEED, '_max_screen_fraction', 100)
        about = make_about()
        with qtbot.waitExposed(about):
            about.show()
        text = about._scroll.widget()
        assert about.height() > text.height()
        assert not about._scroll.verticalScrollBar().isVisible()

    def test_fit_to_screens_scroll(self, make_about, module, mocker,
                                   qtbot, qtc):
        """Check that the text scrolls to fit the shortest screen."""
        # pylint: disable=protected-access
        mocker.patch.object(module.AboutViPErLEED, '_max_screen_fraction', 100)
        about = make_about()
        natural = about.size()
        screens = [mocker.Mock(), mocker.Mock()]
        screens[0].availableGeometry.return_value = qtc.QRect(0, 0, 800, 2000)
        screens[1].availableGeometry.return_value = qtc.QRect(800, 0, 800, 400)
        mocker.patch.object(module.qtg.QGuiApplication, 'screens',
                            return_value=screens)
        mocker.patch.object(about, '_max_screen_fraction', 0.5)
        about._fit_to_screens()
        with qtbot.waitExposed(about):
            about.show()
        assert about.height() == 200  # Half of the shortest screen
        assert about.width() > natural.width()  # The scroll bar
        assert about._scroll.verticalScrollBar().isVisible()

    def test_plugin(self, make_about, label_text):
        """Check the information about a third-party plugin."""
        dist = DistributionInfo('fake-plugin', '1.2', summary='A summary',
                                authors='Jane Doe <jane@example.org>',
                                urls={'Issues': _ISSUES})
        about = make_about(third_party=True, distribution=dist,
                           plugin_text='Some <b>extra</b> text')
        text = label_text(about, 'plugin_text')
        assert '<b>fake-plugin 1.2</b>' in text
        assert 'Jane Doe &lt;jane@example.org&gt;' in text
        assert '<b>not</b> part of ViPErLEED core' in text
        assert f'href="{_ISSUES}"' in text
        assert 'A summary' in text
        assert 'Some <b>extra</b> text' in text
        assert '<b>Third-party plugin: fake-plugin</b>' in text
        assert '<b>ViPErLEED core</b>' in label_text(about, 'core_text')

    @parametrize('urls,expect', _report_urls.values(), ids=_report_urls)
    def test_plugin_report_url(self, urls, expect, make_about, label_text):
        """Check where users should report problems with plugins."""
        dist = DistributionInfo('fake-plugin', '1.2', urls=urls)
        about = make_about(third_party=True, distribution=dist)
        text = label_text(about, 'plugin_text')
        if expect:
            assert f'href="{expect}"' in text
        else:
            assert 'href' not in text
            assert 'authors of fake-plugin' in text

    def test_plugin_unknown(self, make_about, label_text):
        """Check the plugin box when the distribution is unknown."""
        about = make_about(third_party=True)
        text = label_text(about, 'plugin_text')
        assert 'third-party plugin' in text
        assert '<b>not</b> part of ViPErLEED core' in text

    def test_show_over(self, make_about, qtw, qtbot):
        """Check that the dialog is shown on top of another widget."""
        about = make_about()
        widget = qtw.QWidget()
        qtbot.addWidget(widget)
        about.show_over(widget)
        assert about.isVisible()
        available = widget.screen().availableGeometry()
        assert available.contains(about.frameGeometry().topLeft())


class TestViPErLEEDPluginBase:
    """Tests for the base class of ViPErLEED windows."""

    # Values are: whether the class is not in viperleed, whether the
    # extension it comes from is built in (None for no extension),
    # and the expected result
    _is_core = {
        'builtin extension': (True, True, True),
        'core class': (False, None, True),
        'third-party class': (True, None, False),
        'third-party extension': (False, False, False),
        }

    @fixture(name='make_window')
    def fixture_make_window(self, module):
        """Return a function that makes windows, closed at teardown."""
        windows = []

        def _make(cls=module.ViPErLEEDPluginBase):
            window = cls()
            windows.append(window)
            return window
        yield _make
        for window in windows:
            window.close()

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
        window = make_window()
        window.about_action.trigger()
        about = window.about_dialog
        qtbot.addWidget(about)
        assert about.isVisible()

    @parametrize('third_party,builtin,expect', _is_core.values(), ids=_is_core)
    def test_is_core(self, third_party, builtin, expect,
                     make_window, third_party_cls):
        """Check whether windows are recognized as core ones."""
        window = (make_window(third_party_cls) if third_party
                  else make_window())
        if builtin is not None:
            window.extension = self._extension(builtin)
        assert window.is_core == expect

    def test_selector_icon_path(self, module, import_with_qt):
        """Check the path to the icon of a built-in window."""
        cls = module.ViPErLEEDPluginBase
        assert not cls.selector_icon_path()
        mainwindow = import_with_qt('viperleed.gui.leedsim.mainwindow_old')
        path = Path(mainwindow.LEEDPatternSimulator.selector_icon_path())
        assert path.is_file()
        assert path.name == 'pattern_simulator.png'
