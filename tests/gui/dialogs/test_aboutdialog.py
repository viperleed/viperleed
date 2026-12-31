"""Tests for module aboutdialog of viperleed.gui.dialogs."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.plugins.api import DistributionInfo

_MODULE = 'viperleed.gui.dialogs.aboutdialog'
_DOCS = 'https://example.org/docs'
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
    """Return the aboutdialog module."""
    return import_with_qt(_MODULE)


class TestAboutViPErLEED:
    """Tests for the AboutViPErLEED dialog."""

    _documentation = {  # urls, expected documentation URL
        'docs': ({'Issues': _ISSUES, 'docs': _DOCS}, _DOCS),
        'documentation': ({'Documentation': _DOCS, 'Issues': _ISSUES}, _DOCS),
        'none': ({'Homepage': _HOME, 'Issues': _ISSUES}, ''),
        }
    _report_urls = {
        'bug tracker': ({'Homepage': _HOME, 'Bug Tracker': _ISSUES}, _ISSUES),
        'homepage': ({'Homepage': _HOME, 'Source': 'src'}, _HOME),
        'homepage case': ({'homepage': _HOME, 'Docs': _DOCS}, _HOME),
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

    @staticmethod
    def _check_same(about, expected, label_text):
        """Check that `about` has the same texts and size as `expected`."""
        for name in ('core_text', 'plugin_text'):
            assert label_text(about, name) == label_text(expected, name)
        assert about.size() == expected.size()

    def test_core(self, make_about, label_text):
        """Check that core windows show only the core information."""
        about = make_about()
        text = label_text(about, 'core_text')
        assert 'ViPErLEED' in text
        assert 'ViPErLEED core' not in text  # No title
        assert label_text(about, 'plugin_text') is None

    def test_fit_to_screens_no_scroll(self, make_about, module, mocker,
                                      show):
        """Check that there is no scroll bar if the text fits."""
        # pylint: disable=protected-access
        mocker.patch.object(module, '_MAX_SCREEN_FRACTION', 100)
        about = make_about()
        show(about)
        text = about._scroll.widget()
        assert about.height() > text.height()
        assert not about._scroll.verticalScrollBar().isVisible()

    def test_fit_to_screens_scroll(self, make_about, module, mocker,
                                   qtc, show):
        """Check that the text scrolls to fit the shortest screen."""
        # pylint: disable=protected-access
        mocker.patch.object(module, '_MAX_SCREEN_FRACTION', 100)
        about = make_about()
        natural = about.size()
        screens = [mocker.Mock(), mocker.Mock()]
        screens[0].availableGeometry.return_value = qtc.QRect(0, 0, 800, 2000)
        screens[1].availableGeometry.return_value = qtc.QRect(800, 0, 800, 400)
        mocker.patch.object(module.qtg.QGuiApplication, 'screens',
                            return_value=screens)
        mocker.patch.object(module, '_MAX_SCREEN_FRACTION', 0.5)
        about._fit_to_screens()
        show(about)
        assert about.height() == 200  # Half of the shortest screen
        assert about.width() > natural.width()  # The scroll bar
        assert about._scroll.verticalScrollBar().isVisible()

    def test_plugin(self, make_about, label_text):
        """Check the information about an external plugin."""
        dist = DistributionInfo('fake-plugin', '1.2', summary='A summary',
                                authors='Jane Doe <jane@example.org>',
                                urls={'Issues': _ISSUES})
        about = make_about(external=True, distribution=dist,
                           plugin_text='Some <b>extra</b> text')
        text = label_text(about, 'plugin_text')
        assert '<b>fake-plugin 1.2</b>' in text
        assert 'Jane Doe &lt;jane@example.org&gt;' in text
        assert '<b>not</b> part of ViPErLEED core.' in text
        assert f'href="{_ISSUES}"' in text
        assert 'A summary' in text
        assert 'Some <b>extra</b> text' in text
        assert '<b>External plugin: fake-plugin</b>' in text
        assert '<b>ViPErLEED core</b>' in label_text(about, 'core_text')

    @parametrize('urls,expect', _documentation.values(),
                 ids=_documentation)
    def test_plugin_documentation(self, urls, expect, make_about,
                                  label_text):
        """Check the link to the documentation of a plugin."""
        dist = DistributionInfo('fake-plugin', '1.2', urls=urls)
        about = make_about(external=True, distribution=dist)
        text = label_text(about, 'plugin_text')
        if expect:
            assert ('The documentation of fake-plugin is at '
                    f'<a href="{expect}">{expect}</a>.') in text
        else:
            assert 'documentation' not in text
        assert f'href="{_ISSUES}"' in text  # Still there

    @parametrize('urls,expect', _report_urls.values(), ids=_report_urls)
    def test_plugin_report_url(self, urls, expect, make_about, label_text):
        """Check where users should report problems with plugins."""
        dist = DistributionInfo('fake-plugin', '1.2', urls=urls)
        about = make_about(external=True, distribution=dist)
        text = label_text(about, 'plugin_text')
        if expect:
            assert f'href="{expect}"' in text
        else:
            assert 'href' not in text
            assert 'authors of fake-plugin' in text

    def test_plugin_unknown(self, make_about, label_text):
        """Check the plugin box when the distribution is unknown."""
        about = make_about(external=True)
        text = label_text(about, 'plugin_text')
        assert 'external plugin' in text
        assert '<b>not</b> part of ViPErLEED core.' in text

    def test_set_plugin(self, make_about, label_text, qtw, sip):
        """Check changing the plugin of the window of the dialog."""
        about = make_about()
        about.setWindowTitle('About my tool')
        old_text = about.findChild(qtw.QLabel, 'core_text')
        plugin = {'external': True,
                  'distribution': DistributionInfo('fake-plugin', '1.2'),
                  'plugin_text': 'Some <b>extra</b> text'}
        about.set_plugin(**plugin)
        assert about.windowTitle() == 'About my tool'
        assert sip.isdeleted(old_text)
        assert len(about.findChildren(qtw.QLabel, 'core_text')) == 1
        assert about.external
        assert about.distribution is plugin['distribution']
        assert about.plugin_text == plugin['plugin_text']
        self._check_same(about, make_about(**plugin), label_text)

        about.set_plugin()  # Back to core
        assert about.windowTitle() == 'About my tool'
        assert not about.external
        self._check_same(about, make_about(), label_text)

    def test_set_plugin_visible(self, make_about, module, mocker, show):
        """Check that a visible dialog stays within its screen."""
        # pylint: disable=protected-access
        # Short enough that the text about the plugin makes it taller
        cls = module.AboutViPErLEED
        mocker.patch.object(
            cls, '_make_core_text',
            side_effect=lambda: cls._make_label('Core', 'core_text'),
            )
        about = make_about()
        show(about)
        available = about.screen().availableGeometry()
        rect = about.frameGeometry()
        rect.moveBottom(available.bottom())  # The lowest possible
        about.move(rect.topLeft())
        height = about.height()
        about.set_plugin(external=True)
        assert about.isVisible()
        assert about.height() > height
        assert available.contains(about.frameGeometry())

    def test_show_over(self, make_about, qtw, qtbot):
        """Check that the dialog is shown on top of another widget."""
        about = make_about()
        widget = qtw.QWidget()
        qtbot.addWidget(widget)
        about.show_over(widget)
        assert about.isVisible()
        available = widget.screen().availableGeometry()
        assert available.contains(about.frameGeometry().topLeft())
