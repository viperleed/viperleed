"""Tests for module api of viperleed.plugins.

They also cover the classes and the discovery of the private
module _registry, which are tested via the public API.

The tests use the real discovery mechanism: they write fake installed
distributions (a <name>-<version>.dist-info folder with METADATA and
entry_points.txt) and fake plugin modules in a temporary folder that
is prepended to sys.path. A fake 'viperleed' distribution there hides
the real one (and the extensions of its core plugins), and provides
the extensions of the core plugins of the tests, if any. All the
other distributions that are installed in the environment, i.e., any
real plugin, are hidden from all tests by the hide_installed_plugins
fixture of conftest.py.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

import logging
import sys
from types import SimpleNamespace

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.cli_base import ViPErLEEDCLI
from viperleed.plugins import _registry
from viperleed.plugins import api as plugins_api
from viperleed.plugins.api import DistributionInfo
from viperleed.plugins.api import Extension
from viperleed.plugins.api import PluginLoadError

from ..helpers import FakePluginEnvironment

_BASE_MODULE = FakePluginEnvironment.base_source
_MODULE_PREFIX = FakePluginEnvironment.module_prefix
_PLUGIN = 'fake-plugin'
_OTHER_PLUGIN = 'other-fake-plugin'


@fixture(name='env')
def fixture_env(fake_plugins):
    """Return an empty fake environment hiding the real viperleed."""
    fake_plugins.add_core({})  # Hide the real one
    return fake_plugins


@fixture(name='core_env')
def fixture_core_env(env):
    """Return an environment with a core and an external plugin."""
    module = env.add_module('core')
    env.add_core({'gui.window.core': f'{module}:Base'})
    module = env.add_module('external')
    env.add_distribution(_PLUGIN, {'gui.window.external': f'{module}:Base'})
    return env


def _fake_keys(prefix=''):
    """Return the keys of the extensions from fake distributions."""
    fake = {'viperleed', _PLUGIN, _OTHER_PLUGIN}
    return [e.key for e in plugins_api.iter_extensions(prefix)
            if e.distribution.name in fake]


@parametrize(exc_type=(KeyboardInterrupt, RuntimeError, SystemExit))
def test_plugin_code_exceptions(exc_type):
    """Check which exceptions of plugin code are caught."""
    caught = issubclass(exc_type, plugins_api.PLUGIN_CODE_EXCEPTIONS)
    assert caught is (exc_type is not KeyboardInterrupt)


class TestClearCache:
    """Tests for the clear_cache function."""

    def test_discovery_is_cached(self, env):
        """Check that new distributions show up only after clearing."""
        module = env.add_module('cached')
        assert not _fake_keys()
        env.add_distribution(_PLUGIN, {'gui.window.cached': f'{module}:Base'},
                             clear_cache=False)
        assert not _fake_keys()
        plugins_api.clear_cache()
        assert _fake_keys() == ['gui.window.cached']

    @pytest.mark.usefixtures('core_env')
    def test_keeps_external_setting(self):
        """Check that clearing does not re-enable external plugins."""
        plugins_api.set_external_plugins_enabled(False)
        plugins_api.clear_cache()
        assert not plugins_api.external_plugins_enabled()
        assert _fake_keys() == ['gui.window.core']


class TestGetExtension:
    """Tests for the get_extension function."""

    _missing = {
        'unknown': 'gui.window.does_not_exist',
        'prefix only': 'gui.window',
        }

    @pytest.mark.usefixtures('core_env')
    def test_found(self):
        """Check retrieval of an existing extension."""
        extension = plugins_api.get_extension('gui.window.external')
        assert isinstance(extension, Extension)
        assert extension.key == 'gui.window.external'

    @pytest.mark.usefixtures('core_env')
    @parametrize(key=_missing.values(), ids=_missing)
    def test_missing(self, key):
        """Check complaints when no extension is registered as `key`."""
        with pytest.raises(KeyError, match='No extension'):
            plugins_api.get_extension(key)


class TestIterExtensions:
    """Tests for the iter_extensions function."""

    _prefixes = {  # prefix: expected keys
        'all': ('', ['calc.backend.search.fake',
                     'calc.backend_extra.fake',
                     'calc.backends.fake',
                     'calc.parameters.fake',
                     'gui.window.fake']),
        'component': ('calc', ['calc.backend.search.fake',
                               'calc.backend_extra.fake',
                               'calc.backends.fake',
                               'calc.parameters.fake']),
        'dot boundary': ('calc.backend', ['calc.backend.search.fake']),
        'trailing dot': ('calc.backend.', ['calc.backend.search.fake']),
        'full key': ('gui.window.fake', ['gui.window.fake']),
        'partial component': ('gu', []),
        'partial name': ('gui.window.fa', []),
        }

    @fixture(name='prefix_env')
    def fixture_prefix_env(self, env):
        """Return an environment with similar keys."""
        module = env.add_module('prefix')
        keys = (
            'calc.backend.search.fake',
            'calc.backend_extra.fake',
            'calc.backends.fake',
            'calc.parameters.fake',
            'gui.window.fake',
            )
        env.add_distribution(_PLUGIN, dict.fromkeys(keys, f'{module}:Base'))
        return env

    def test_no_import(self, env):
        """Check that discovery does not import any plugin code."""
        module = env.add_module('no_import', 'raise RuntimeError\n')
        env.add_distribution(_PLUGIN, {'gui.window.lazy': f'{module}:Base'},
                             Summary='A fake plugin')
        [extension] = list(plugins_api.iter_extensions('gui.window.lazy'))
        assert extension.distribution.summary == 'A fake plugin'
        assert module not in sys.modules

    @pytest.mark.usefixtures('prefix_env')
    @parametrize('prefix,expect', _prefixes.values(), ids=_prefixes)
    def test_prefix(self, prefix, expect):
        """Check selection of extensions by prefix."""
        assert _fake_keys(prefix) == expect


class TestIterSkippedExtensions:
    """Tests for the iter_skipped_extensions function."""

    @fixture(name='discovery_order')
    @parametrize(reverse=(False, True), ids=('as_found', 'reversed'))
    def fixture_discovery_order(self, reverse, monkeypatch):
        """Find plugins in file-system order, or in reverse order."""
        if not reverse:
            return
        found = _registry.entry_points

        def _reversed_entry_points(**kwargs):
            return reversed(found(**kwargs))
        monkeypatch.setattr(_registry, 'entry_points', _reversed_entry_points)

    @fixture(name='skipping_env')
    def fixture_skipping_env(self, core_env):
        """Return an environment with some skipped extensions."""
        module = core_env.add_module('skipped')
        core_env.add_distribution(_OTHER_PLUGIN, {
            'calc.backend.search.Fake': f'{module}:Base',
            'calc.backend.search.fake': f'{module}:Base',
            'gui.window.Core': f'{module}:Base',
            'gui.window.external': f'{module}:Base',
            'invalid': f'{module}:Base',
            })
        return core_env

    @staticmethod
    def _skipped(prefix=''):
        """Return a list of (key, distribution name, reason) tuples."""
        return [(s.extension.key, s.extension.distribution.name, s.reason)
                for s in plugins_api.iter_skipped_extensions(prefix)]

    @pytest.mark.usefixtures('core_env')
    def test_external_disabled(self):
        """Check that disabled external plugins are reported."""
        plugins_api.set_external_plugins_enabled(False)
        assert self._skipped() == [
            ('gui.window.external', _PLUGIN, 'external plugins are disabled'),
            ]

    @pytest.mark.usefixtures('skipping_env')
    def test_prefix(self):
        """Check selection of skipped extensions by prefix."""
        skipped_keys = [key for key, *_ in self._skipped('calc.backend')]
        assert skipped_keys == ['calc.backend.search.Fake',
                                'calc.backend.search.fake']

    @pytest.mark.usefixtures('skipping_env', 'discovery_order')
    def test_reasons(self):
        """Check the reasons why extensions were skipped."""
        case_ = "keys differ only in case: 'calc.backend.search.Fake', "
        case_ += "'calc.backend.search.fake'"
        multiple = (f'provided by more than one plugin: {_PLUGIN} 1.0, '
                    f'{_OTHER_PLUGIN} 1.0')
        assert self._skipped() == [
            ('calc.backend.search.Fake', _OTHER_PLUGIN, case_),
            ('calc.backend.search.fake', _OTHER_PLUGIN, case_),
            ('gui.window.Core', _OTHER_PLUGIN,
             "clashes with 'gui.window.core' of a core plugin"),
            ('gui.window.external', _PLUGIN, multiple),
            ('gui.window.external', _OTHER_PLUGIN, multiple),
            ('invalid', _OTHER_PLUGIN, 'invalid key'),
            ]
        assert _fake_keys() == ['gui.window.core']

    @pytest.mark.usefixtures('core_env')
    def test_valid_only(self):
        """Check that nothing is skipped if all extensions are valid."""
        assert not self._skipped()


class TestLoadExtensions:
    """Tests for the load_extensions function."""

    def test_base(self, env, caplog):
        """Check that only subclasses of a base are loaded."""
        module = env.add_module('base')
        env.add_distribution(_PLUGIN, {
            'gui.window.base': f'{module}:Base',
            'gui.window.not_a_class': f'{module}:__name__',
            })
        base = plugins_api.get_extension('gui.window.base').load()
        loaded = plugins_api.load_extensions('gui.window', base=base)
        assert loaded == {'gui.window.base': base}
        assert 'not a subclass of Base' in caplog.text

    def test_skip_failing(self, env, caplog):
        """Check that failing extensions are skipped with a warning."""
        good = env.add_module('good')
        bad = env.add_module('bad', 'raise RuntimeError("broken")\n')
        env.add_distribution(_PLUGIN, {
            'gui.window.bad': f'{bad}:Base',
            'gui.window.good': f'{good}:Base',
            'gui.window.missing': f'{good}:Missing',
            'gui.window.no_module': f'{_MODULE_PREFIX}not_there:Base',
            }, version='3.2.1')
        caplog.set_level(logging.WARNING)
        loaded = plugins_api.load_extensions('gui')
        assert list(loaded) == ['gui.window.good']
        failed = ('gui.window.bad', 'gui.window.missing',
                  'gui.window.no_module')
        assert len(caplog.records) == len(failed)
        for record, key in zip(caplog.records, failed):
            assert record.levelno == logging.WARNING
            assert key in record.getMessage()
            assert f'{_PLUGIN} 3.2.1' in record.getMessage()
        assert 'RuntimeError: broken' in caplog.records[0].getMessage()


class TestExternalPluginsEnabled:
    """Tests for disabling external plugins."""

    _cli_args = {
        'parent': [plugins_api.NO_PLUGINS_ARG, 'child'],
        'child': ['child', plugins_api.NO_PLUGINS_ARG],
        }

    @fixture(name='cli')
    def fixture_cli(self):
        """Return a parent CLI with one child."""
        parent = type('ParentCLI', (ViPErLEEDCLI,), {})
        child = type('ChildCLI', (ViPErLEEDCLI,), {}, cli_name='child')
        parent.register_child(child)
        return parent()

    @pytest.mark.usefixtures('core_env')
    @parametrize(args=_cli_args.values(), ids=_cli_args)
    def test_cli(self, args, cli):
        """Check that --no-plugins disables external plugins."""
        assert _fake_keys() == ['gui.window.core', 'gui.window.external']
        cli.parse_cli_args(args)
        assert not plugins_api.external_plugins_enabled()
        assert _fake_keys() == ['gui.window.core']

    @pytest.mark.usefixtures('core_env')
    def test_cli_not_given(self, cli):
        """Check that plugins stay enabled without --no-plugins."""
        args = cli.parse_cli_args(['child'])
        assert not hasattr(args, 'no_plugins')
        assert plugins_api.external_plugins_enabled()

    def test_no_clash_when_disabled(self, core_env, caplog):
        """Check that disabled external plugins cause no warnings."""
        module = core_env.add_module('clash')
        core_env.add_distribution(_OTHER_PLUGIN,
                                  {'gui.window.core': f'{module}:Base'})
        plugins_api.set_external_plugins_enabled(False)
        assert _fake_keys() == ['gui.window.core']
        assert not caplog.records

    @pytest.mark.usefixtures('core_env')
    def test_switch(self):
        """Check disabling and re-enabling external plugins."""
        plugins_api.set_external_plugins_enabled(False)
        assert not plugins_api.external_plugins_enabled()
        assert _fake_keys() == ['gui.window.core']
        plugins_api.set_external_plugins_enabled(True)
        assert plugins_api.external_plugins_enabled()
        assert _fake_keys() == ['gui.window.core', 'gui.window.external']


class TestDistributionInfo:
    """Tests for the DistributionInfo class."""

    _core = {
        'viperleed': True,
        'ViPErLEED': True,
        'viperleed-jax': False,
        'viperleed_jax': False,
        }
    _docs = 'https://example.org/docs'
    _documentation_urls = {  # urls, expected documentation_url
        'docs': ({'Source': 'src', 'Docs': _docs}, _docs),
        'documentation': ({'Documentation': _docs}, _docs),
        'first': ({'docs': _docs, 'Documentation': 'other'}, _docs),
        'homepage only': ({'Homepage': 'https://example.org'}, ''),
        'lowercase': ({'documentation': _docs}, _docs),
        'no urls': ({}, ''),
        'punctuation': ({'Docs:': _docs}, _docs),
        'uppercase': ({'DOCUMENTATION': _docs}, _docs),
        }
    _find_url = {  # labels, expected URL
        'many': (('bugtracker', 'issues'), 'tracker'),
        'none': (('bugs',), ''),
        'normalized': (('sourcecode',), 'source'),
        }

    @parametrize('urls,expect',
                 _documentation_urls.values(),
                 ids=_documentation_urls)
    def test_documentation_url(self, urls, expect):
        """Check which URL is the one of the documentation."""
        info = DistributionInfo(_PLUGIN, '1.0', urls=urls)
        assert info.documentation_url == expect

    def test_documentation_url_from_metadata(self, env):
        """Check that the documentation URL is read from metadata."""
        module = env.add_module('docs')
        env.add_distribution(
            _PLUGIN,
            {'gui.window.docs': f'{module}:Base'},
            Project_URL=('Issues, https://example.com/issues',
                         'Documentation, https://example.com/docs'),
            )
        info = plugins_api.get_extension('gui.window.docs').distribution
        assert info.documentation_url == 'https://example.com/docs'

    @parametrize('labels,expect', _find_url.values(), ids=_find_url)
    def test_find_url(self, labels, expect):
        """Check finding a URL by its normalized label."""
        urls = {'Homepage': 'home',
                'Source Code': 'source',
                'Bug-Tracker': 'tracker',
                'Issues': 'issues'}
        info = DistributionInfo(_PLUGIN, '1.0', urls=urls)
        assert info.find_url(*labels) == expect

    def test_find_url_no_labels(self):
        """Check that at least one label is needed to find a URL."""
        info = DistributionInfo(_PLUGIN, '1.0')
        with pytest.raises(TypeError):
            info.find_url()  # pylint: disable=no-value-for-parameter

    def test_from_distribution(self, env):
        """Check the information read from the metadata."""
        module = env.add_module('info')
        env.add_distribution(
            _PLUGIN,
            {'gui.window.info': f'{module}:Base'},
            version='2.0',
            Summary='Some summary',
            Author='Jane Doe',
            Author_email='John Doe <john@example.com>',
            Home_page='https://example.com',
            Project_URL=('Issues, https://example.com/issues',
                         'Source, https://example.com/src'),
            )
        info = plugins_api.get_extension('gui.window.info').distribution
        assert info == DistributionInfo(
            name=_PLUGIN,
            version='2.0',
            summary='Some summary',
            authors='Jane Doe, John Doe <john@example.com>',
            )
        assert info.urls == {'Homepage': 'https://example.com',
                             'Issues': 'https://example.com/issues',
                             'Source': 'https://example.com/src'}
        assert str(info) == f'{_PLUGIN} 2.0'

    def test_from_distribution_minimal(self, env):
        """Check defaults when metadata are missing."""
        module = env.add_module('minimal')
        env.add_distribution(_PLUGIN, {'gui.window.minimal': f'{module}:Base'})
        info = plugins_api.get_extension('gui.window.minimal').distribution
        assert not info.summary
        assert not info.authors
        assert not info.urls

    def test_from_none(self):
        """Check information for an entry point without distribution."""
        info = DistributionInfo.from_distribution(None)
        assert 'unknown' in info.name
        assert not info.is_core

    @parametrize('name,expect', _core.items(), ids=_core)
    def test_is_core(self, name, expect):
        """Check detection of the viperleed distribution."""
        assert DistributionInfo(name, '1.0').is_core is expect


class TestExtension:
    """Tests for the Extension class."""

    _load_fails = {  # source, attribute, error match
        'argparse exit': (
            ('import argparse\n'
             'argparse.ArgumentParser().parse_args(["--bad"])\n'),
            'Base',
            'SystemExit: 2',
            ),
        'attribute missing': (_BASE_MODULE, 'Missing', 'AttributeError'),
        'import error': ('import _no_such_module_\n', 'Base', 'Error'),
        'other exception': ('raise ValueError("bad")\n', 'Base',
                            'ValueError: bad'),
        'syntax error': ('class (:\n', 'Base', 'SyntaxError'),
        'system exit': ('import sys\nsys.exit(3)\n', 'Base', 'SystemExit: 3'),
        }

    @fixture(name='make_extension')
    def factory_extension(self, env):
        """Return an Extension, given the source of its module."""
        def _make(source=_BASE_MODULE, attribute='Base'):
            module = env.add_module('ext', source)
            env.add_distribution(
                _PLUGIN,
                {'calc.backend.search.fake': f'{module}:{attribute}'},
                version='1.5',
                )
            return plugins_api.get_extension('calc.backend.search.fake')
        return _make

    def test_attributes(self, make_extension):
        """Check the information about an extension."""
        extension = make_extension()
        module = f'{_MODULE_PREFIX}ext'
        assert extension.key == 'calc.backend.search.fake'
        assert extension.name == 'fake'
        assert extension.extension_point == 'calc.backend.search'
        assert extension.value == f'{module}:Base'
        assert extension.entry_point.name == extension.key
        assert not extension.is_core
        assert repr(extension) == (
            "Extension('calc.backend.search.fake' = "
            f"'{module}:Base', from {_PLUGIN} 1.5)"
            )

    @pytest.mark.usefixtures('core_env')
    def test_core(self):
        """Check that extensions of viperleed come from core plugins."""
        assert plugins_api.get_extension('gui.window.core').is_core

    def test_load(self, make_extension):
        """Check that loading imports the target, only once."""
        extension = make_extension()
        module = f'{_MODULE_PREFIX}ext'
        assert module not in sys.modules
        target = extension.load()
        assert target is sys.modules[module].Base
        del sys.modules[module]
        assert extension.load() is target

    def test_load_base(self, make_extension):
        """Check loading a target that subclasses a given base."""
        extension = make_extension()
        target = extension.load(base=object)
        assert extension.load(base=target) is target

    @parametrize('source,attribute,match_', _load_fails.values(),
                 ids=_load_fails)
    def test_load_fails(self, source, attribute, match_, make_extension):
        """Check complaints when the target cannot be loaded."""
        extension = make_extension(source, attribute)
        with pytest.raises(PluginLoadError,
                           match=rf"'calc.backend.search.fake'.*{_PLUGIN} "
                                 rf'1\.5.*{match_}') as exc_info:
            extension.load()
        assert exc_info.value.__cause__ is not None
        assert match_ in exc_info.value.reason
        assert _PLUGIN not in exc_info.value.reason

    def test_load_keyboard_interrupt(self, make_extension):
        """Check that a keyboard interrupt during import propagates."""
        extension = make_extension('raise KeyboardInterrupt\n')
        with pytest.raises(KeyboardInterrupt):
            extension.load()

    def test_load_logs(self, make_extension, caplog):
        """Check that the extension is named before importing it."""
        extension = make_extension()
        with caplog.at_level(logging.DEBUG, logger='viperleed.plugins'):
            extension.load()
            extension.load()
        (record,) = caplog.records
        assert record.levelno == logging.DEBUG
        assert record.getMessage() == (
            "Loading extension 'calc.backend.search.fake' "
            f'({_MODULE_PREFIX}ext:Base) from {_PLUGIN} 1.5'
            )

    def test_load_wrong_base(self, make_extension):
        """Check complaints when the target does not subclass base."""
        extension = make_extension()
        with pytest.raises(PluginLoadError,
                           match='not a subclass of int') as exc_info:
            extension.load(base=int)
        assert exc_info.value.reason.startswith('<class ')

    def test_no_distribution(self):
        """Check an extension whose entry point has no distribution."""
        entry_point = SimpleNamespace(name='gui.window.x', value='a:b')
        extension = Extension(entry_point)
        assert 'unknown' in extension.distribution.name


class TestDiscovery:
    """Tests for the discovery of extensions (and their clashes)."""

    _case_clashes = {  # {provider: keys}
        'one plugin': {_PLUGIN: ('gui.window.External',
                                 'gui.window.external')},
        'two plugins': {_PLUGIN: ('gui.window.external',),
                        _OTHER_PLUGIN: ('gui.window.External',)},
        }
    _invalid = {
        'one component': 'nodots',
        'empty component': 'gui..window',
        'trailing dot': 'gui.window.',
        'space': 'gui.window.has space',
        }

    def test_clash_core(self, core_env, caplog):
        """Check that external plugins can't replace core ones."""
        module = core_env.add_module('clash')
        core_env.add_distribution(_OTHER_PLUGIN,
                                  {'gui.window.core': f'{module}:Base'},
                                  version='4.0')
        extension = plugins_api.get_extension('gui.window.core')
        assert extension.is_core
        assert f'{_OTHER_PLUGIN} 4.0' in caplog.text
        assert 'core plugin' in caplog.text
        assert all(r.levelno == logging.WARNING for r in caplog.records)

    def test_clash_core_case(self, core_env, caplog):
        """Check that keys differing in case clash with core ones."""
        module = core_env.add_module('clash')
        core_env.add_distribution(_OTHER_PLUGIN,
                                  {'gui.window.Core': f'{module}:Base'},
                                  version='4.0')
        assert _fake_keys() == ['gui.window.core', 'gui.window.external']
        assert plugins_api.get_extension('gui.window.core').is_core
        assert len(caplog.records) == 1
        message = caplog.records[0].getMessage()
        assert 'gui.window.Core' in message
        assert f'{_OTHER_PLUGIN} 4.0' in message
        assert 'differing only in case' in message

    def test_clash_external(self, core_env, caplog):
        """Check that clashes between external plugins skip both."""
        module = core_env.add_module('clash')
        core_env.add_distribution(_OTHER_PLUGIN,
                                  {'gui.window.external': f'{module}:Base'},
                                  version='4.0')
        assert _fake_keys() == ['gui.window.core']
        assert f'{_PLUGIN} 1.0' in caplog.text
        assert f'{_OTHER_PLUGIN} 4.0' in caplog.text
        assert len(caplog.records) == 1

    @parametrize(providers=_case_clashes.values(), ids=_case_clashes)
    def test_clash_external_case(self, providers, env, caplog):
        """Check that external keys differing in case are skipped."""
        module = env.add_module('clash')
        for provider, keys in providers.items():
            env.add_distribution(provider,
                                 dict.fromkeys(keys, f'{module}:Base'))
        assert not _fake_keys()
        assert len(caplog.records) == 1
        message = caplog.records[0].getMessage()
        assert "'gui.window.External', 'gui.window.external'" in message
        assert 'differ only in case' in message
        for provider in providers:
            assert f'{provider} 1.0' in message

    def test_core_keys_unique(self):
        """Check that the keys of core plugins are unique, ignoring case.

        Check the entry points of the real viperleed distribution: the
        discovery would hide clashes between their keys.
        """
        keys = [
            entry_point.name
            for entry_point in _registry.entry_points(group=plugins_api.GROUP)
            if DistributionInfo.from_distribution(entry_point.dist).is_core
            ]
        assert len({key.casefold() for key in keys}) == len(keys)

    @parametrize(key=_invalid.values(), ids=_invalid)
    def test_invalid_key(self, key, env, caplog):
        """Check that extensions with an invalid key are skipped."""
        module = env.add_module('invalid')
        env.add_distribution(_PLUGIN, {key: f'{module}:Base',
                                       'gui.window.valid': f'{module}:Base'})
        assert _fake_keys() == ['gui.window.valid']
        assert 'invalid key' in caplog.text

    def test_key_case_kept(self, env, caplog):
        """Check that keys are not lowercased."""
        module = env.add_module('case')
        env.add_distribution(_PLUGIN,
                             {'gui.window.MixedCase': f'{module}:Base'})
        assert _fake_keys() == ['gui.window.MixedCase']
        assert not caplog.records
        with pytest.raises(KeyError):
            plugins_api.get_extension('gui.window.mixedcase')

    def test_unknown_extension_point(self, env, caplog):
        """Check that unknown extension points are OK, but logged."""
        module = env.add_module('unknown')
        env.add_distribution(_PLUGIN, {'future.thing.fake': f'{module}:Base',
                                       'gui.window.fake': f'{module}:Base'})
        caplog.set_level(logging.DEBUG, logger=_registry.LOGGER.name)
        assert _fake_keys() == ['future.thing.fake', 'gui.window.fake']
        records = [r for r in caplog.records
                   if r.name == _registry.LOGGER.name]
        assert len(records) == 1
        assert records[0].levelno == logging.DEBUG
        assert 'future.thing.fake' in records[0].getMessage()
