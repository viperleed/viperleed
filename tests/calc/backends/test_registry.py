"""Tests for module registry of viperleed.calc.backends.

Third-party backends are registered as fake installed distributions,
via the fake_backend and fake_plugins fixtures. The built-in backends
are those of the installed viperleed distribution.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

import logging
import sys

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.backends import registry
from viperleed.calc.backends import roles as backend_roles
from viperleed.calc.backends.base import SearchBackend
from viperleed.calc.backends.errors import BackendCheckError
from viperleed.calc.backends.errors import UnknownBackendError
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.plugins import _registry
from viperleed.plugins import api as plugins_api


@fixture(name='rpars')
def fixture_rpars():
    """Return an Rparams with the default backends."""
    return Rparams()


class TestAttachPluginLoggers:
    """Tests for the attach_plugin_loggers function."""

    @fixture(name='selected')
    def fixture_selected(self, fake_backend, rpars):
        """Select a fake third-party search backend. Return its logger."""
        backend_cls = fake_backend('search')
        rpars.BACKEND['search'] = 'fake'
        return logging.getLogger(backend_cls.__module__)

    def test_builtin(self, rpars, calc_handler):
        """Check that nothing happens for built-in backends."""
        registry.attach_plugin_loggers(rpars)
        assert not registry._PLUGIN_LOGGERS

    def test_level(self, selected, rpars, calc_handler):
        """Check that the plugin logger gets the level of calc."""
        logging.getLogger('viperleed.calc').setLevel(logging.WARNING)
        registry.attach_plugin_loggers(rpars)
        selected.info('not shown')
        selected.warning('shown')
        assert calc_handler.messages == ['shown']
        assert selected.level == logging.WARNING

    def test_no_duplicates(self, selected, rpars, calc_handler):
        """Check that handlers are not added twice to the same logger."""
        registry.attach_plugin_loggers(rpars)
        registry.attach_plugin_loggers(rpars)
        selected.info('once')
        assert calc_handler.messages == ['once']
        assert selected.handlers.count(calc_handler) == 1

    def test_not_loadable(self, fake_plugins, rpars, calc_handler):
        """Check that a backend that cannot be loaded is skipped."""
        module = fake_plugins.add_module('broken', 'raise ImportError\n')
        fake_plugins.add_distribution('broken-plugin', {
            'calc.backend.search.broken': f'{module}:Search',
            })
        rpars.BACKEND['search'] = 'broken'
        registry.attach_plugin_loggers(rpars)
        assert not registry._PLUGIN_LOGGERS

    def test_not_selected(self, fake_backend, rpars, calc_handler):
        """Check that installed, but not selected, plugins are skipped."""
        backend_cls = fake_backend('search')
        registry.attach_plugin_loggers(rpars)
        plugin_logger = logging.getLogger(backend_cls.__module__)
        plugin_logger.warning('not shown')
        assert not calc_handler.messages
        assert not plugin_logger.handlers

    def test_other_roles(self, selected, rpars, calc_handler):
        """Check that only the backends of the roles given are used."""
        registry.attach_plugin_loggers(rpars, roles=('phaseshifts',))
        selected.warning('not shown')
        assert not calc_handler.messages

    def test_propagate_unchanged(self, selected, rpars, calc_handler):
        """Check that propagation of plugin messages is not changed."""
        registry.attach_plugin_loggers(rpars)
        assert selected.propagate

    def test_selected(self, selected, rpars, calc_handler):
        """Check that messages of a selected plugin reach calc handlers."""
        registry.attach_plugin_loggers(rpars)
        selected.debug('from the plugin')
        assert calc_handler.messages == ['from the plugin']

    def test_top_level_package(self, fake_plugins, rpars, calc_handler):
        """Check that the logger of the whole plugin package is used."""
        package = fake_plugins.path / 'fake_viperleed_plugin_pkg'
        package.mkdir()
        (package / '__init__.py').write_text('', encoding='utf-8')
        (package / 'backend.py').write_text(
            'import logging\n'
            'from viperleed.calc.backends.base import SearchBackend\n'
            'LOGGER = logging.getLogger(__name__)\n'
            'class Search(SearchBackend):\n'
            '    includes_superpos_and_rfactor = True\n'
            '    name = "pkg"\n'
            '    def run(self, slab, rpars):\n'
            '        LOGGER.info("searching")\n',
            encoding='utf-8',
            )
        fake_plugins.add_distribution('pkg-plugin', {
            'calc.backend.search.pkg': f'{package.name}.backend:Search',
            })
        rpars.BACKEND['search'] = 'pkg'
        try:
            registry.attach_plugin_loggers(rpars)
            registry.run_backend('search', None, rpars)
            assert calc_handler.messages == ['searching']
            assert list(registry._PLUGIN_LOGGERS) == [package.name]
        finally:
            registry.detach_plugin_loggers()


class TestAvailableBackends:
    """Tests for the available_backends function."""

    _builtin = {
        'deltas': ['tenserleed'],
        'errorcalc': ['tenserleed'],
        'phaseshifts': ['eeasisss'],
        'refcalc': ['tenserleed'],
        'search': ['tenserleed'],
        }

    @parametrize('role,names', _builtin.items(), ids=_builtin)
    def test_builtin(self, role, names):
        """Check that the built-in backends are registered."""
        backends = registry.available_backends(role)
        assert list(backends) == names
        assert all(e.is_builtin for e in backends.values())

    def test_no_import(self, fake_backend):
        """Check that getting the backends does not import them."""
        module = fake_backend('search', load=False)
        assert 'fake' in registry.available_backends('search')
        assert module not in sys.modules

    def test_only_role(self, fake_plugins):
        """Check that only calc.backend.<role>.<name> keys are found."""
        module = fake_plugins.add_module('deep')
        fake_plugins.add_distribution('deep', {
            'calc.backend.search.deep.name': f'{module}:Base',
            })
        assert 'name' not in registry.available_backends('search')

    def test_third_party(self, fake_backend):
        """Check that a plugin backend is found next to the built-in."""
        fake_backend('search')
        backends = registry.available_backends('search')
        assert list(backends) == ['fake', 'tenserleed']
        assert not backends['fake'].is_builtin

    def test_unknown_role(self):
        """Check complaints for an unknown role."""
        with pytest.raises(ValueError, match='Unknown backend role'):
            registry.available_backends('rfactor')


class TestCheckBackends:
    """Tests for the check_backends function."""

    def test_check_fails(self, fake_backend, rpars):
        """Check that a failing check of a backend is reported."""
        fake_backend('search', check_error='not supported')
        rpars.BACKEND['search'] = 'fake'
        with pytest.raises(BackendCheckError, match='not supported'):
            registry.check_backends(rpars, ['search'])

    def test_clash_not_selected(self, fake_backend, rpars, caplog):
        """Check that clashes are reported also for unused backends."""
        caplog.set_level(logging.WARNING, logger=registry.__name__)
        fake_backend('search', aliases=('tenserleed',))
        registry.check_backends(rpars, ['search'])
        assert "Skipping search backend 'fake'" in caplog.text

    def test_defaults(self, rpars):
        """Check that all built-in backends can be used by default."""
        registry.check_backends(rpars, backend_roles.ROLES, multi_domain=True)

    def test_domains_not_supported(self, fake_backend, rpars):
        """Check complaints for a backend that does not do domains."""
        fake_backend('refcalc')
        rpars.BACKEND['refcalc'] = 'fake'
        registry.check_backends(rpars, ['refcalc'])  # Single domain OK
        with pytest.raises(BackendCheckError,
                           match=r'fake.*fake-backend-refcalc-fake 1\.0.*'
                                 r'multiple structural domains'):
            registry.check_backends(rpars, ['refcalc'], multi_domain=True)

    def test_domains_per_domain_role(self, fake_backend, rpars):
        """Check that phase-shift backends need not support domains."""
        fake_backend('phaseshifts')
        rpars.BACKEND['phaseshifts'] = 'fake'
        registry.check_backends(rpars, ['phaseshifts'], multi_domain=True)

    def test_no_backend_selected(self, rpars):
        """Check complaints when BACKEND lacks a role."""
        del rpars.BACKEND['search']
        with pytest.raises(UnknownBackendError, match='No search backend'):
            registry.check_backends(rpars, ['search'])

    def test_only_roles_given(self, fake_backend, rpars):
        """Check that backends of other roles are not checked."""
        fake_backend('search', check_error='not supported')
        rpars.BACKEND['search'] = 'fake'
        registry.check_backends(rpars, ['refcalc', 'deltas'])

    def test_unknown(self, rpars):
        """Check complaints for a backend that does not exist."""
        rpars.BACKEND['search'] = 'does_not_exist'
        with pytest.raises(UnknownBackendError):
            registry.check_backends(rpars, ['search'])

    def test_unknown_role(self, fake_backend, rpars):
        """Check that roles are validated before checking any backend."""
        fake_backend('search', check_error='not supported')
        rpars.BACKEND['search'] = 'fake'
        with pytest.raises(ValueError, match="Unknown backend role 'bogus'"):
            registry.check_backends(rpars, ['search', 'bogus'])


class TestDetachPluginLoggers:
    """Tests for the detach_plugin_loggers function."""

    @fixture(name='attached')
    def fixture_attached(self, fake_backend, rpars, calc_handler):
        """Attach calc handlers to the logger of a fake plugin."""
        backend_cls = fake_backend('search')
        rpars.BACKEND['search'] = 'fake'
        plugin_logger = logging.getLogger(backend_cls.__module__)
        own_handler = logging.NullHandler()
        plugin_logger.addHandler(own_handler)
        plugin_logger.setLevel(logging.ERROR)
        registry.attach_plugin_loggers(rpars)
        yield plugin_logger, own_handler
        plugin_logger.removeHandler(own_handler)
        plugin_logger.setLevel(logging.NOTSET)

    def test_restored(self, attached, calc_handler):
        """Check that only the calc handlers are removed."""
        plugin_logger, own_handler = attached
        registry.detach_plugin_loggers()
        plugin_logger.warning('not shown')
        assert not calc_handler.messages
        assert plugin_logger.handlers == [own_handler]
        assert plugin_logger.level == logging.ERROR
        assert not registry._PLUGIN_LOGGERS

    def test_twice(self, attached):
        """Check that detaching again does nothing."""
        plugin_logger, own_handler = attached
        registry.detach_plugin_loggers()
        registry.detach_plugin_loggers()
        assert plugin_logger.handlers == [own_handler]


class TestGetBackendClass:
    """Tests for the get_backend_class function."""

    _not_loadable = {  # module source, attribute, match_
        'import fails': ('raise RuntimeError("broken")\n', 'Base',
                         'RuntimeError: broken'),
        'not a subclass': (None, 'Base', 'not a subclass of SearchBackend'),
        }

    def test_found(self, fake_backend):
        """Check that the class of a registered backend is returned."""
        backend_cls = fake_backend('search')
        assert registry.get_backend_class('search', 'fake') is backend_cls

    def test_name_mismatch(self, fake_plugins):
        """Check complaints if names of class and entry point differ."""
        source = ('from viperleed.calc.backends.base import SearchBackend\n'
                  'class Search(SearchBackend):\n'
                  '    name = "other"\n'
                  '    def run(self, slab, rpars):\n'
                  '        pass\n')
        module = fake_plugins.add_module('mismatch', source)
        fake_plugins.add_distribution('mismatch', {
            'calc.backend.search.mismatch': f'{module}:Search',
            })
        with pytest.raises(UnknownBackendError, match="'other'.*differs"):
            registry.get_backend_class('search', 'mismatch')

    @parametrize('source,attribute,match_', _not_loadable.values(),
                 ids=_not_loadable)
    def test_not_loadable(self, source, attribute, match_, fake_plugins):
        """Check complaints for a backend that cannot be loaded."""
        module = fake_plugins.add_module('broken', source)
        fake_plugins.add_distribution('broken-plugin', {
            'calc.backend.search.broken': f'{module}:{attribute}',
            }, version='2.5')
        with pytest.raises(UnknownBackendError,
                           match=rf'broken-plugin 2\.5.*{match_}'):
            registry.get_backend_class('search', 'broken')

    def test_search_without_superpos(self, fake_backend):
        """Check that a search backend must be able to run superpos."""
        fake_backend('search', superpos=False)
        with pytest.raises(UnknownBackendError, match='superpos neither'):
            registry.get_backend_class('search', 'fake')

    def test_skipped(self, fake_backend):
        """Check complaints for a backend whose alias clashes."""
        fake_backend('search', aliases=('TensErLEED',))
        with pytest.raises(UnknownBackendError,
                           match="'tenserleed' clashes.*'tenserleed'"):
            registry.get_backend_class('search', 'fake')

    def test_unknown(self):
        """Check that an unknown name lists the available backends."""
        with pytest.raises(UnknownBackendError,
                           match=('backends: eeasisss.*'
                                  + registry.DOCS_URL.replace('.', r'\.'))):
            registry.get_backend_class('phaseshifts', 'does_not_exist')


class TestGetBaseClass:
    """Tests for the get_base_class function."""

    def test_known(self):
        """Check the base class of a known role."""
        assert registry.get_base_class('search') is SearchBackend

    def test_unknown(self):
        """Check complaints for an unknown role."""
        with pytest.raises(ValueError, match='Unknown backend role'):
            registry.get_base_class('unknown')


class TestGetFilePatterns:
    """Tests for the get_file_patterns function."""

    def test_builtin(self, rpars):
        """Check that built-in backends declare no extra files."""
        assert not registry.get_file_patterns(rpars, 'out_files')
        assert not registry.get_file_patterns(rpars, 'supp_files')

    def test_selected(self, fake_backend, rpars):
        """Check that only files of selected backends are returned."""
        fake_backend('search', out_files=('out_*.txt',),
                     supp_files=('supp.log', 'supp_dir'))
        fake_backend('deltas', out_files=('not_selected',))
        rpars.BACKEND['search'] = 'fake'
        assert registry.get_file_patterns(rpars, 'out_files') == {'out_*.txt'}
        assert registry.get_file_patterns(rpars, 'supp_files') == {
            'supp.log', 'supp_dir',
            }

    def test_skip_unknown(self, rpars):
        """Check that backends that cannot be found are ignored."""
        rpars.BACKEND['search'] = 'does_not_exist'
        assert not registry.get_file_patterns(rpars, 'out_files')


class TestGetSkippedSections:
    """Tests for the get_skipped_sections function."""

    _no_deltas = {  # RUN, expected positions skipped
        'before search': ([0, 1, 2, 3], {2}),
        'before domains': ([2, 4], {0}),
        'no search': ([1, 2], set()),
        'only deltas': ([2], set()),
        'after search': ([3, 2], set()),
        }
    _search_unit = {  # RUN, expected positions skipped
        'after search': ([3, 31, 12], {1, 2}),
        'after domains': ([4, 31], {1}),
        'range': ([0, 1, 2, 3, 31, 12], {4, 5}),
        'alone': ([31, 12], set()),
        'after refcalc': ([3, 1, 31], set()),
        }

    def test_default(self, rpars):
        """Check that the built-in backends skip no section."""
        run = [0, 1, 11, 2, 3, 31, 12, 4, 5, 6]
        assert not registry.get_skipped_sections(rpars, run)

    @parametrize('run,expect', _no_deltas.values(), ids=_no_deltas)
    def test_no_deltas(self, run, expect, fake_backend, rpars):
        """Check that deltas are skipped only before a search."""
        fake_backend('search', requires_deltas=False)
        rpars.BACKEND['search'] = 'fake'
        assert registry.get_skipped_sections(rpars, run) == expect

    @parametrize('run,expect', _search_unit.values(), ids=_search_unit)
    def test_search_unit(self, run, expect, fake_backend, rpars):
        """Check that 31 and 12 are skipped if done by the search."""
        fake_backend('search', includes_superpos_and_rfactor=True)
        rpars.BACKEND['search'] = 'fake'
        assert registry.get_skipped_sections(rpars, run) == expect

    @parametrize(run=([31], [12], [3, 1, 31]))
    def test_search_unit_only(self, run, fake_backend, rpars):
        """Check complaints for 31 or 12 that cannot run on their own."""
        fake_backend('search', includes_superpos_and_rfactor=True,
                     superpos=False)
        rpars.BACKEND['search'] = 'fake'
        with pytest.raises(BackendCheckError, match='cannot run on its own'):
            registry.get_skipped_sections(rpars, run)

    def test_unknown(self, rpars):
        """Check that an unknown search backend skips nothing."""
        rpars.BACKEND['search'] = 'does_not_exist'
        assert not registry.get_skipped_sections(rpars, [0, 1, 2, 3, 31])


class TestLogBackends:
    """Tests for the log_backends function."""

    def test_log(self, fake_backend, rpars, caplog):
        """Check that names and distributions of backends are logged."""
        fake_backend('search')
        rpars.BACKEND['search'] = 'fake'
        with caplog.at_level(logging.INFO):
            registry.log_backends(rpars, ['refcalc', 'search'])
        assert 'refcalc: tenserleed (from viperleed ' in caplog.text
        expect = 'search: fake (from fake-backend-search-fake 1.0)'
        assert expect in caplog.text

    def test_no_roles(self, rpars, caplog):
        """Check that nothing is logged without roles."""
        with caplog.at_level(logging.INFO):
            registry.log_backends(rpars, [])
        assert not caplog.records


class TestPluginLogsShown:
    """Tests for the plugin_logs_shown context manager."""

    def test_keeps_attached(self, fake_backend, rpars, calc_handler):
        """Check that handlers attached for the whole run are kept."""
        backend_cls = fake_backend('search')
        rpars.BACKEND['search'] = 'fake'
        registry.attach_plugin_loggers(rpars)
        with registry.plugin_logs_shown(backend_cls):
            pass
        plugin_logger = logging.getLogger(backend_cls.__module__)
        assert plugin_logger.handlers == [calc_handler]

    def test_shown(self, fake_backend, calc_handler):
        """Check that messages are shown only within the context."""
        backend_cls = fake_backend('search')
        plugin_logger = logging.getLogger(backend_cls.__module__)
        with registry.plugin_logs_shown(backend_cls):
            plugin_logger.debug('shown')
            assert plugin_logger.level == logging.DEBUG
        plugin_logger.warning('not shown')
        assert calc_handler.messages == ['shown']
        assert not plugin_logger.handlers
        assert plugin_logger.level == logging.NOTSET

    def test_viperleed(self, calc_handler):
        """Check that nothing is done for classes of viperleed."""
        viperleed_logger = logging.getLogger('viperleed')
        with registry.plugin_logs_shown(SearchBackend):
            assert calc_handler not in viperleed_logger.handlers


class TestRemoveSkippedSections:
    """Tests for the remove_skipped_sections function."""

    def test_default(self, rpars):
        """Check that the built-in backends run all sections."""
        run = [0, 1, 2, 3, 31, 12]
        assert registry.remove_skipped_sections(rpars, run) == run

    def test_skipped(self, fake_backend, rpars):
        """Check that skipped sections are removed, in order."""
        fake_backend('search',
                     includes_superpos_and_rfactor=True,
                     requires_deltas=False)
        rpars.BACKEND['search'] = 'fake'
        run = [0, 1, 2, 3, 31, 12, 2]
        assert registry.remove_skipped_sections(rpars, run) == [0, 1, 3, 2]


class TestResolveBackendName:
    """Tests for the resolve_backend_name function."""

    _builtin = {  # role, name or alias, expected name
        'name': ('search', 'tenserleed', 'tenserleed'),
        'case': ('refcalc', 'TenserLEED', 'tenserleed'),
        'mixed case': ('deltas', 'TensErLEED', 'tenserleed'),
        'eeasisss': ('phaseshifts', 'EEASiSSS', 'eeasisss'),
        }

    def test_alias(self, fake_backend):
        """Check that a third-party backend is found from its alias."""
        fake_backend('search', aliases=('first', 'Second'))
        assert registry.resolve_backend_name('search', 'second') == 'fake'

    def test_alias_clash_builtin(self, fake_backend, caplog):
        """Check that built-in names and aliases win over others."""
        caplog.set_level(logging.WARNING, logger=registry.__name__)
        fake_backend('phaseshifts', aliases=('EEASiSSS', 'fake_alias'))
        assert registry.resolve_backend_name('phaseshifts',
                                             'eeasisss') == 'eeasisss'
        with pytest.raises(UnknownBackendError):
            registry.resolve_backend_name('phaseshifts', 'fake_alias')
        # The exact name is found, but the backend cannot be used
        assert registry.resolve_backend_name('phaseshifts', 'fake') == 'fake'
        with pytest.raises(UnknownBackendError, match='clashes'):
            registry.get_backend_class('phaseshifts', 'fake')
        assert len(caplog.records) == 1
        assert "phaseshifts backend 'fake'" in caplog.text

    def test_alias_clash_third_party(self, fake_backend, caplog):
        """Check that clashing third-party aliases are skipped."""
        caplog.set_level(logging.WARNING, logger=registry.__name__)
        fake_backend('search', name='one', aliases=('same',))
        fake_backend('search', name='two', aliases=('SAME', 'two_alias'))
        fake_backend('search', name='three', aliases=('three_alias',))
        for skipped_alias in ('same', 'two_alias'):
            with pytest.raises(UnknownBackendError):
                registry.resolve_backend_name('search', skipped_alias)
        assert registry.resolve_backend_name('search',
                                             'three_alias') == 'three'
        for skipped in ('one', 'two'):
            with pytest.raises(UnknownBackendError, match="'same' clashes"):
                registry.get_backend_class('search', skipped)
        warned = sorted(r.getMessage().split("'")[1] for r in caplog.records)
        assert warned == ['one', 'two']

    def test_alias_clash_warned_once(self, fake_backend, caplog):
        """Check that clashes are logged only once."""
        caplog.set_level(logging.WARNING, logger=registry.__name__)
        fake_backend('search', aliases=('tenserleed',))
        for _ in range(2):
            with pytest.raises(UnknownBackendError):
                registry.get_backend_class('search', 'fake')
        assert len(caplog.records) == 1

    def test_alias_skips_broken(self, fake_backend, fake_plugins):
        """Check that backends that cannot be loaded are skipped."""
        module = fake_plugins.add_module('broken', 'raise RuntimeError\n')
        fake_plugins.add_distribution('broken', {
            'calc.backend.search.broken': f'{module}:Base',
            })
        fake_backend('search', aliases=('alias',))
        assert registry.resolve_backend_name('search', 'alias') == 'fake'

    @parametrize('role,name,expect', _builtin.values(), ids=_builtin)
    def test_builtin(self, role, name, expect):
        """Check the names and aliases of built-in backends."""
        assert registry.resolve_backend_name(role, name) == expect

    @parametrize(role=backend_roles.ROLES)
    def test_builtin_unique(self, role):
        """Check that built-in names and aliases are unique.

        Names and aliases are compared ignoring case. Check the entry
        points of the viperleed distribution: discovery hides clashes
        between their keys.
        """
        prefix = f'{plugins_api.CALC_BACKEND}.{role}.'
        builtin = {
            entry_point.name: entry_point
            for entry_point in _registry.entry_points(group=plugins_api.GROUP)
            if entry_point.name.startswith(prefix)
            and plugins_api.DistributionInfo.from_distribution(
                entry_point.dist
                ).is_builtin
            }
        assert builtin  # Otherwise viperleed is not installed
        labels = []
        for key, entry_point in builtin.items():
            aliases = entry_point.load().aliases
            labels.extend({key[len(prefix):].casefold(),
                           *(alias.casefold() for alias in aliases)})
        assert len(labels) == len(set(labels))

    def test_name_clash_third_party(self, fake_backend):
        """Check that third-party aliases may clash with names."""
        fake_backend('search', name='one')
        fake_backend('search', name='two', aliases=('ONE', 'two_alias'))
        assert registry.resolve_backend_name('search', 'one') == 'one'
        with pytest.raises(UnknownBackendError):
            registry.resolve_backend_name('search', 'two_alias')
        for name in ('one', 'two'):
            with pytest.raises(UnknownBackendError, match="'one' clashes"):
                registry.get_backend_class('search', name)

    def test_name_no_import(self, fake_backend):
        """Check that an exact name is resolved without importing."""
        module = fake_backend('search', load=False)
        assert registry.resolve_backend_name('search', 'FAKE') == 'fake'
        assert module not in sys.modules

    def test_unknown(self):
        """Check complaints for unknown backends."""
        with pytest.raises(UnknownBackendError, match='Available search'):
            registry.resolve_backend_name('search', 'unknown')


class TestRunBackend:
    """Tests for the run_backend function."""

    def test_method(self, fake_backend, rpars):
        """Check that another method can be called instead of run."""
        backend_cls = fake_backend('search', result='done')
        rpars.BACKEND['search'] = 'fake'
        slab = object()
        result = registry.run_backend('search', slab, rpars,
                                      method='superpos')
        assert result == 'done'
        assert backend_cls.calls == [
            'enter',
            ('superpos', slab, rpars, {}),
            'exit',
            ]

    def test_run(self, fake_backend, rpars):
        """Check that run executes within the numerical library."""
        backend_cls = fake_backend('refcalc', result='done')
        rpars.BACKEND['refcalc'] = 'fake'
        slab = object()
        result = registry.run_backend('refcalc', slab, rpars, parent_dir='x')
        assert result == 'done'
        assert backend_cls.calls == [
            'enter',
            ('run', slab, rpars, {'parent_dir': 'x'}),
            'exit',
            ]
