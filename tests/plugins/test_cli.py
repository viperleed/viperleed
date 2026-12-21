"""Tests for module cli of viperleed.plugins.

The tests replace the entry points found in the environment with fake
ones, whose targets are never imported from a real module.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from email.message import Message
import runpy
import sys
from types import SimpleNamespace

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.cli import ViPErLEEDMain
from viperleed.plugins import _registry
from viperleed.plugins import api as plugins_api
from viperleed.plugins.cli import LOAD_FAILED
from viperleed.plugins.cli import PluginsCLI

_CORE = 'from viperleed 9.9 (core)'
_PLUGIN = 'from some-plugin 1.2 (external)'
_OTHER = 'from other-plugin 3.4 (external)'
_PLUGIN_DOCS = 'https://plugin.example.org/docs'
_OTHER_DOCS = 'https://other.example.org'
_DOCUMENTATION = (
    'Documentation:',
    f'    other-plugin: {_OTHER_DOCS}',
    f'    some-plugin: {_PLUGIN_DOCS}',
    )


def _distribution(name, version, *urls):
    """Return a fake distribution with `name`, `version`, and `urls`.

    Each of `urls` is a 'label, URL' string, like in the Project-URL
    entries of the metadata.
    """
    metadata = Message()
    metadata['Name'] = name
    metadata['Version'] = version
    for url in urls:
        metadata['Project-URL'] = url
    return SimpleNamespace(metadata=metadata)


class _Target:  # pylint: disable=too-few-public-methods
    """The object loaded from all fake entry points that load."""


@fixture(name='fake_entry_points', autouse=True)
def fixture_fake_entry_points(mocker):
    """Replace the entry points of the environment with fake ones."""
    core = _distribution('viperleed', '9.9', 'Homepage, https://core.org')
    plugin = _distribution('some-plugin', '1.2',
                           'Issues, https://plugin.example.org/issues',
                           f'Documentation, {_PLUGIN_DOCS}')
    other = _distribution('other-plugin', '3.4', f'docs, {_OTHER_DOCS}')
    # Like the import of a module with a missing dependency
    fail_import = mocker.Mock(
        side_effect=ImportError('No module named plugin_dependency')
        )

    def _entry_point(name, value, dist, load=None):
        if load is None:
            load = mocker.Mock(return_value=_Target)
        return SimpleNamespace(name=name, value=value, dist=dist, load=load)

    fake = (
        _entry_point('calc.backend.search.core', 'vl.mod:A', core),
        _entry_point('calc.backend.search.plugin', 'pl.mod:B', plugin),
        _entry_point('calc.backend.search.Core', 'ot.mod:C', other),
        _entry_point('gui.window.broken', 'pl.gui:D', plugin, fail_import),
        _entry_point('invalid', 'pl.mod:E', plugin),
        )
    mocker.patch.object(_registry, 'entry_points', return_value=fake)
    plugins_api.set_external_plugins_enabled(True)
    plugins_api.clear_cache()
    yield
    plugins_api.set_external_plugins_enabled(True)
    plugins_api.clear_cache()


def _run(*args):
    """Return the exit code of PluginsCLI called with `args`."""
    return PluginsCLI()(list(args))


class TestPluginsCLI:
    """Tests for the PluginsCLI class."""

    _documentation = {  # prefix: expected documentation lines
        'all': ('', _DOCUMENTATION),
        'none': ('calc.backend.search.core', ()),
        'one': ('gui', ('Documentation:', f'    some-plugin: {_PLUGIN_DOCS}')),
        }
    _prefixes = {  # prefix: listed keys, skipped keys
        'calc': (['calc.backend.search.core',
                  'calc.backend.search.plugin'],
                 ['calc.backend.search.Core']),
        'gui': (['gui.window.broken'], []),
        'none': ([], []),
        }

    @parametrize('prefix,expect', _documentation.values(),
                 ids=_documentation)
    def test_documentation(self, prefix, expect, capsys):
        """Check the documentation URLs of the providers listed."""
        _run('--prefix', prefix)
        output = capsys.readouterr().out
        _, title, documentation = output.partition('Documentation:')
        lines = f'{title}{documentation}'.splitlines()
        assert lines == list(expect)

    def test_list(self, capsys):
        """Check the list of all extensions, and of the skipped ones."""
        exit_code = _run()
        assert not exit_code
        assert capsys.readouterr().out.splitlines() == [
            'Extensions:',
            '    calc.backend.search.core = vl.mod:A',
            f'        {_CORE}',
            '    calc.backend.search.plugin = pl.mod:B',
            f'        {_PLUGIN}',
            '    gui.window.broken = pl.gui:D',
            f'        {_PLUGIN}',
            'Skipped extensions:',
            '    calc.backend.search.Core = ot.mod:C',
            f'        {_OTHER}',
            ("        skipped: clashes with 'calc.backend.search.core' "
             'of a core plugin'),
            '    invalid = pl.mod:E',
            f'        {_PLUGIN}',
            '        skipped: invalid key',
            *_DOCUMENTATION,
            ]

    def test_load(self, capsys):
        """Check reporting of the extensions that cannot be loaded."""
        exit_code = _run('--load')
        assert exit_code == LOAD_FAILED
        lines = capsys.readouterr().out.splitlines()
        assert lines[:10] == [
            'Extensions:',
            '    calc.backend.search.core = vl.mod:A',
            f'        {_CORE}',
            '        loaded',
            '    calc.backend.search.plugin = pl.mod:B',
            f'        {_PLUGIN}',
            '        loaded',
            '    gui.window.broken = pl.gui:D',
            f'        {_PLUGIN}',
            ('        load failed: ImportError: No module named '
             'plugin_dependency'),
            ]

    def test_load_successful(self, capsys):
        """Check the exit code when all extensions are loaded."""
        exit_code = _run('--load', '--prefix', 'calc')
        assert not exit_code
        output = capsys.readouterr().out
        assert output.count('loaded') == 2
        assert 'failed' not in output

    def test_main_cli(self, capsys):
        """Check that the CLI is available as 'viperleed plugins'."""
        exit_code = ViPErLEEDMain()(['--no-plugins', 'plugins'])
        assert not exit_code
        assert 'calc.backend.search.core' in capsys.readouterr().out
        assert not plugins_api.external_plugins_enabled()

    def test_no_plugins(self, capsys):
        """Check that external plugins are listed as skipped."""
        exit_code = _run('--no-plugins', '--prefix', 'calc')
        assert not exit_code
        lines = capsys.readouterr().out.splitlines()
        disabled = '        skipped: external plugins are disabled'
        assert lines == [
            'External plugins are disabled.',
            'Extensions:',
            '    calc.backend.search.core = vl.mod:A',
            f'        {_CORE}',
            'Skipped extensions:',
            '    calc.backend.search.Core = ot.mod:C',
            f'        {_OTHER}',
            disabled,
            '    calc.backend.search.plugin = pl.mod:B',
            f'        {_PLUGIN}',
            disabled,
            *_DOCUMENTATION,
            ]

    def test_nothing_found(self, capsys):
        """Check the output when no extension matches."""
        exit_code = _run('--prefix', 'does.not.exist')
        assert not exit_code
        assert capsys.readouterr().out.splitlines() == [
            'Extensions:',
            '    None found.',
            ]

    @parametrize('prefix,expect', _prefixes.items(), ids=_prefixes)
    def test_prefix(self, prefix, expect, capsys):
        """Check selection of the extensions listed by prefix."""
        listed, skipped = expect
        _run('--prefix', prefix)
        output, _, skipped_output = (
            capsys.readouterr().out.partition('Skipped extensions:')
            )
        keys = (line.split(' = ')[0].strip()
                for line in output.splitlines()
                if ' = ' in line)
        skipped_keys = (line.split(' = ')[0].strip()
                        for line in skipped_output.splitlines()
                        if ' = ' in line)
        assert list(keys) == listed
        assert list(skipped_keys) == skipped

    def test_run_as_module(self, monkeypatch, capsys):
        """Check that python -m viperleed.plugins lists extensions."""
        monkeypatch.setattr(sys, 'argv', ['viperleed.plugins'])
        monkeypatch.delitem(sys.modules, 'viperleed.plugins.__main__',
                            raising=False)
        with pytest.raises(SystemExit) as exc_info:
            runpy.run_module('viperleed.plugins', run_name='__main__')
        assert not exc_info.value.code
        assert 'calc.backend.search.core' in capsys.readouterr().out
