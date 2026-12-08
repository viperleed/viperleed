"""Tests for module api of viperleed.plugins.

They also cover the classes and the discovery of the private
module _registry, which are tested via the public API.

The tests use the real discovery mechanism: they write fake installed
distributions (a <name>-<version>.dist-info folder with METADATA and
entry_points.txt) and fake plugin modules in a temporary folder that
is prepended to sys.path. A fake 'viperleed' distribution there hides
the real one (and its built-in extensions), and provides the built-in
extensions of the tests, if any. All the other distributions that are
installed in the environment, i.e., any real plugin, are hidden too.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

import importlib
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

_BASE_MODULE = (
    'class Base:\n'
    '    pass\n'
    )
_FAKE_MARKER = 'VIPERLEED_TEST_FAKE'  # A file in each fake dist-info
_MODULE_PREFIX = 'fake_viperleed_plugin_'
_PLUGIN = 'fake-plugin'
_OTHER_PLUGIN = 'other-fake-plugin'


class _FakeEnvironment:
    """Fake installed distributions and plugin modules in a folder."""

    def __init__(self, path):
        """Initialize an environment in `path`, which is on sys.path."""
        self.path = path

    def add_distribution(self, name, entry_points, version='1.0', *,
                         clear_cache=True, **meta):
        """Write a dist-info folder for distribution `name`.

        An existing distribution with the same name and version
        is replaced.

        Parameters
        ----------
        name : str
            Name of the distribution.
        entry_points : dict
            Keys are the names of entry points in the viperleed.plugins
            group, values their targets ('module:attribute').
        version : str, optional
            Version of the distribution. Default is '1.0'.
        clear_cache : bool, optional
            Whether the cache of discovered extensions should be
            cleared. Default is True.
        **meta : str
            Other metadata. Keys are tags, with underscores in place
            of dashes. Values may also be a sequence for tags that
            appear multiple times.

        Returns
        -------
        None.
        """
        folder_name = name.replace('-', '_')
        dist_info = self.path / f'{folder_name}-{version}.dist-info'
        dist_info.mkdir(exist_ok=True)  # Replace an existing one
        metadata = ['Metadata-Version: 2.1',
                    f'Name: {name}',
                    f'Version: {version}']
        for raw_tag, value in meta.items():
            tag = raw_tag.replace('_', '-')
            values = (value,) if isinstance(value, str) else value
            metadata.extend(f'{tag}: {v}' for v in values)
        (dist_info / 'METADATA').write_text('\n'.join(metadata) + '\n',
                                            encoding='utf-8')
        (dist_info / _FAKE_MARKER).write_text('', encoding='utf-8')
        eps = (f'{key} = {value}' for key, value in entry_points.items())
        (dist_info / 'entry_points.txt').write_text(
            f'[{plugins_api.GROUP}]\n' + '\n'.join(eps) + '\n',
            encoding='utf-8',
            )
        importlib.invalidate_caches()
        if clear_cache:
            plugins_api.clear_cache()

    def add_module(self, name, source=_BASE_MODULE):
        """Write a fake plugin module and return its importable name."""
        module = _MODULE_PREFIX + name
        (self.path / f'{module}.py').write_text(source, encoding='utf-8')
        self._invalidate()
        return module

    @staticmethod
    def _invalidate():
        """Make the changes visible to importlib and to plugins."""
        importlib.invalidate_caches()
        plugins_api.clear_cache()


@fixture(name='env')
def fixture_env(tmp_path, monkeypatch):
    """Return an empty fake environment on sys.path, then clean up.

    Only the fake distributions of the environment are discovered.
    """
    real_entry_points = _registry.entry_points

    def _fake_entry_points(**kwargs):
        return [ep for ep in real_entry_points(**kwargs)
                if ep.dist is not None
                and ep.dist.read_text(_FAKE_MARKER) is not None]

    monkeypatch.setattr(_registry, 'entry_points', _fake_entry_points)
    monkeypatch.syspath_prepend(str(tmp_path))
    plugins_api.set_third_party_enabled(True)
    plugins_api.clear_cache()
    env = _FakeEnvironment(tmp_path)
    env.add_distribution('viperleed', {}, version='0.0.0')  # Hide real one
    yield env
    plugins_api.set_third_party_enabled(True)
    plugins_api.clear_cache()
    for module in [m for m in sys.modules if m.startswith(_MODULE_PREFIX)]:
        del sys.modules[module]
    importlib.invalidate_caches()


@fixture(name='builtin_env')
def fixture_builtin_env(env):
    """Return an environment with a built-in and a third-party one."""
    module = env.add_module('builtin')
    env.add_distribution('viperleed', {'gui.window.builtin': f'{module}:Base'},
                         version='0.0.0')
    module = env.add_module('third')
    env.add_distribution(_PLUGIN, {'gui.window.third': f'{module}:Base'})
    return env


def _fake_keys(prefix=''):
    """Return the keys of the extensions from fake distributions."""
    fake = {'viperleed', _PLUGIN, _OTHER_PLUGIN}
    return [e.key for e in plugins_api.iter_extensions(prefix)
            if e.distribution.name in fake]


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

    @pytest.mark.usefixtures('builtin_env')
    def test_keeps_third_party_setting(self):
        """Check that clearing does not re-enable third-party ones."""
        plugins_api.set_third_party_enabled(False)
        plugins_api.clear_cache()
        assert not plugins_api.third_party_enabled()
        assert _fake_keys() == ['gui.window.builtin']


class TestGetExtension:
    """Tests for the get_extension function."""

    _missing = {
        'unknown': 'gui.window.does_not_exist',
        'prefix only': 'gui.window',
        }

    @pytest.mark.usefixtures('builtin_env')
    def test_found(self):
        """Check retrieval of an existing extension."""
        extension = plugins_api.get_extension('gui.window.third')
        assert isinstance(extension, Extension)
        assert extension.key == 'gui.window.third'

    @pytest.mark.usefixtures('builtin_env')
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

    @fixture(name='skipping_env')
    def fixture_skipping_env(self, builtin_env):
        """Return an environment with some skipped extensions."""
        module = builtin_env.add_module('skipped')
        builtin_env.add_distribution(_OTHER_PLUGIN, {
            'calc.backend.search.Fake': f'{module}:Base',
            'calc.backend.search.fake': f'{module}:Base',
            'gui.window.Builtin': f'{module}:Base',
            'gui.window.third': f'{module}:Base',
            'invalid': f'{module}:Base',
            })
        return builtin_env

    @staticmethod
    def _skipped(prefix=''):
        """Return a list of (key, distribution name, reason) tuples."""
        return [(s.extension.key, s.extension.distribution.name, s.reason)
                for s in plugins_api.iter_skipped_extensions(prefix)]

    @pytest.mark.usefixtures('skipping_env')
    def test_reasons(self):
        """Check the reasons why extensions were skipped."""
        case = "keys differ only in case: 'calc.backend.search.Fake', "
        case += "'calc.backend.search.fake'"
        multiple = (f'provided by more than one plugin: {_PLUGIN} 1.0, '
                    f'{_OTHER_PLUGIN} 1.0')
        assert self._skipped() == [
            ('calc.backend.search.Fake', _OTHER_PLUGIN, case),
            ('calc.backend.search.fake', _OTHER_PLUGIN, case),
            ('gui.window.Builtin', _OTHER_PLUGIN,
             "clashes with built-in 'gui.window.builtin'"),
            ('gui.window.third', _PLUGIN, multiple),
            ('gui.window.third', _OTHER_PLUGIN, multiple),
            ('invalid', _OTHER_PLUGIN, 'invalid key'),
            ]
        assert _fake_keys() == ['gui.window.builtin']

    @pytest.mark.usefixtures('skipping_env')
    def test_prefix(self):
        """Check selection of skipped extensions by prefix."""
        skipped_keys = [key for key, *_ in self._skipped('calc.backend')]
        assert skipped_keys == ['calc.backend.search.Fake',
                                'calc.backend.search.fake']

    @pytest.mark.usefixtures('builtin_env')
    def test_third_party_disabled(self):
        """Check that disabled third-party extensions are reported."""
        plugins_api.set_third_party_enabled(False)
        assert self._skipped() == [
            ('gui.window.third', _PLUGIN, 'third-party plugins are disabled'),
            ]

    @pytest.mark.usefixtures('builtin_env')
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


class TestThirdPartyEnabled:
    """Tests for disabling third-party plugins."""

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

    @pytest.mark.usefixtures('builtin_env')
    @parametrize(args=_cli_args.values(), ids=_cli_args)
    def test_cli(self, args, cli):
        """Check that --no-plugins disables third-party plugins."""
        assert _fake_keys() == ['gui.window.builtin', 'gui.window.third']
        cli.parse_cli_args(args)
        assert not plugins_api.third_party_enabled()
        assert _fake_keys() == ['gui.window.builtin']

    @pytest.mark.usefixtures('builtin_env')
    def test_cli_not_given(self, cli):
        """Check that plugins stay enabled without --no-plugins."""
        args = cli.parse_cli_args(['child'])
        assert not hasattr(args, 'no_plugins')
        assert plugins_api.third_party_enabled()

    def test_no_clash_when_disabled(self, builtin_env, caplog):
        """Check that disabled third-party plugins cause no warnings."""
        module = builtin_env.add_module('clash')
        builtin_env.add_distribution(_OTHER_PLUGIN,
                                     {'gui.window.builtin': f'{module}:Base'})
        plugins_api.set_third_party_enabled(False)
        assert _fake_keys() == ['gui.window.builtin']
        assert not caplog.records

    @pytest.mark.usefixtures('builtin_env')
    def test_switch(self):
        """Check disabling and re-enabling third-party plugins."""
        plugins_api.set_third_party_enabled(False)
        assert not plugins_api.third_party_enabled()
        assert _fake_keys() == ['gui.window.builtin']
        plugins_api.set_third_party_enabled(True)
        assert plugins_api.third_party_enabled()
        assert _fake_keys() == ['gui.window.builtin', 'gui.window.third']


class TestDistributionInfo:
    """Tests for the DistributionInfo class."""

    _builtin = {
        'viperleed': True,
        'ViPErLEED': True,
        'viperleed-jax': False,
        'viperleed_jax': False,
        }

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
        assert not info.is_builtin

    @parametrize('name,expect', _builtin.items(), ids=_builtin)
    def test_is_builtin(self, name, expect):
        """Check detection of the viperleed distribution."""
        assert DistributionInfo(name, '1.0').is_builtin is expect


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
        assert not extension.is_builtin
        assert repr(extension) == (
            "Extension('calc.backend.search.fake' = "
            f"'{module}:Base', from {_PLUGIN} 1.5)"
            )

    @pytest.mark.usefixtures('builtin_env')
    def test_builtin(self):
        """Check that extensions of viperleed are built-in."""
        assert plugins_api.get_extension('gui.window.builtin').is_builtin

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

    @parametrize('source,attribute,match', _load_fails.values(),
                 ids=_load_fails)
    def test_load_fails(self, source, attribute, match, make_extension):
        """Check complaints when the target cannot be loaded."""
        extension = make_extension(source, attribute)
        with pytest.raises(PluginLoadError,
                           match=rf"'calc.backend.search.fake'.*{_PLUGIN} "
                                 rf'1\.5.*{match}') as exc_info:
            extension.load()
        assert exc_info.value.__cause__ is not None
        assert match in exc_info.value.reason
        assert _PLUGIN not in exc_info.value.reason

    def test_load_keyboard_interrupt(self, make_extension):
        """Check that a keyboard interrupt during import propagates."""
        extension = make_extension('raise KeyboardInterrupt\n')
        with pytest.raises(KeyboardInterrupt):
            extension.load()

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
        'one plugin': {_PLUGIN: ('gui.window.Third', 'gui.window.third')},
        'two plugins': {_PLUGIN: ('gui.window.third',),
                        _OTHER_PLUGIN: ('gui.window.Third',)},
        }
    _invalid = {
        'one component': 'nodots',
        'empty component': 'gui..window',
        'trailing dot': 'gui.window.',
        'space': 'gui.window.has space',
        }

    def test_clash_builtin(self, builtin_env, caplog):
        """Check that third-party extensions can't replace built-ins."""
        module = builtin_env.add_module('clash')
        builtin_env.add_distribution(_OTHER_PLUGIN,
                                     {'gui.window.builtin': f'{module}:Base'},
                                     version='4.0')
        extension = plugins_api.get_extension('gui.window.builtin')
        assert extension.is_builtin
        assert f'{_OTHER_PLUGIN} 4.0' in caplog.text
        assert 'built-in' in caplog.text
        assert all(r.levelno == logging.WARNING for r in caplog.records)

    def test_clash_builtin_case(self, builtin_env, caplog):
        """Check that keys differing in case clash with built-ins."""
        module = builtin_env.add_module('clash')
        builtin_env.add_distribution(_OTHER_PLUGIN,
                                     {'gui.window.BuiltIn': f'{module}:Base'},
                                     version='4.0')
        assert _fake_keys() == ['gui.window.builtin', 'gui.window.third']
        assert plugins_api.get_extension('gui.window.builtin').is_builtin
        assert len(caplog.records) == 1
        message = caplog.records[0].getMessage()
        assert 'gui.window.BuiltIn' in message
        assert f'{_OTHER_PLUGIN} 4.0' in message
        assert 'differing only in case' in message

    def test_clash_third_party(self, builtin_env, caplog):
        """Check that clashing third-party extensions are skipped."""
        module = builtin_env.add_module('clash')
        builtin_env.add_distribution(_OTHER_PLUGIN,
                                     {'gui.window.third': f'{module}:Base'},
                                     version='4.0')
        assert _fake_keys() == ['gui.window.builtin']
        assert f'{_PLUGIN} 1.0' in caplog.text
        assert f'{_OTHER_PLUGIN} 4.0' in caplog.text
        assert len(caplog.records) == 1

    @parametrize(providers=_case_clashes.values(), ids=_case_clashes)
    def test_clash_third_party_case(self, providers, env, caplog):
        """Check that third-party keys differing in case are skipped."""
        module = env.add_module('clash')
        for provider, keys in providers.items():
            env.add_distribution(provider,
                                 dict.fromkeys(keys, f'{module}:Base'))
        assert not _fake_keys()
        assert len(caplog.records) == 1
        message = caplog.records[0].getMessage()
        assert "'gui.window.Third', 'gui.window.third'" in message
        assert 'differ only in case' in message
        for provider in providers:
            assert f'{provider} 1.0' in message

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
