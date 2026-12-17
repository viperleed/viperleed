"""Tests for module plugin_parameters of calc.files.parameters."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

import importlib
import logging

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.files.parameters import plugin_parameters as plugin_mod
from viperleed.calc.files.parameters.errors import ParameterConflictError
from viperleed.calc.files.parameters.errors import ParameterNotRecognizedError
from viperleed.calc.files.parameters.interpreter_base import InterpreterBase
from viperleed.calc.files.parameters.known_parameters import _DEPRECATED
from viperleed.calc.files.parameters.plugin_parameters import PluginParameters
from viperleed.calc.files.parameters.utils import Assignment
from viperleed.plugins import api as plugins_api


@fixture(name='fake_plugin')
def fixture_fake_plugin(fake_plugin_parameters):
    """Register a fake plugin, and return the names of its modules."""
    return fake_plugin_parameters()


@fixture(name='fake_cls')
def fixture_fake_cls(fake_plugin):
    """Return the PluginParameters subclass of a fake plugin."""
    return importlib.import_module(fake_plugin['parameters']).FakeParameters


class TestAcceptsMultipleAssignments:
    """Tests for the accepts_multiple_assignments function."""

    _params = {
        'multiple': ('FAKE_LIST', True),
        'single': ('FAKE_BOOL', False),
        'core': ('DOMAIN', False),  # Only plugins are considered
        'unknown': ('UNKNOWN', False),
        }

    @parametrize('param,expect', _params.values(), ids=_params)
    @pytest.mark.usefixtures('fake_plugin')
    def test_accepts(self, param, expect):
        """Check which parameters accept multiple assignments."""
        assert plugin_mod.accepts_multiple_assignments(param) is expect


class TestDidYouMean:
    """Tests for the did_you_mean function."""

    _close = {
        'core': ('THEO_ENERGEIS', 'THEO_ENERGIES'),
        'plugin': ('FAKE_BOOOL', 'FAKE_BOOL'),
        'plugin alias': ('fake_swich', 'FAKE_BOOL'),
        }

    @parametrize('typo,expect', _close.values(), ids=_close)
    @pytest.mark.usefixtures('fake_plugin')
    def test_close_match(self, typo, expect):
        """Check that close matches are found also for plugins."""
        assert plugin_mod.did_you_mean(typo) == expect

    @pytest.mark.usefixtures('fake_plugin')
    def test_no_match(self):
        """Check complaints when there is no close match."""
        with pytest.raises(ParameterNotRecognizedError):
            plugin_mod.did_you_mean('XYZXYZXYZ')


class TestFromAlias:
    """Tests for the from_alias function."""

    _known = {
        'core': ('N_CORES', 'N_CORES'),
        'core alias': ('compiler', 'FORTRAN_COMP'),
        'plugin': ('FAKE_BOOL', 'FAKE_BOOL'),
        'plugin case': ('fake_bool', 'FAKE_BOOL'),
        'plugin no underscores': ('FakeNumber', 'FAKE_NUMBER'),
        'plugin alias': ('FAKE_SWITCH', 'FAKE_BOOL'),
        }

    @parametrize('alias,expect', _known.values(), ids=_known)
    @pytest.mark.usefixtures('fake_plugin')
    def test_known(self, alias, expect):
        """Check that core and plugin parameters are found."""
        assert plugin_mod.from_alias(alias) == expect

    @pytest.mark.usefixtures('fake_plugin')
    def test_no_plugins(self):
        """Check that plugin parameters are unknown if disabled."""
        plugins_api.set_external_plugins_enabled(False)
        with pytest.raises(ParameterNotRecognizedError):
            plugin_mod.from_alias('FAKE_BOOL')

    def test_not_string(self):
        """Check complaints for an invalid argument."""
        with pytest.raises(TypeError):
            plugin_mod.from_alias(5)

    @pytest.mark.usefixtures('fake_plugin')
    def test_unknown(self):
        """Check complaints for an unknown parameter."""
        with pytest.raises(ParameterNotRecognizedError):
            plugin_mod.from_alias('UNKNOWN_PARAMETER')


class TestGetDeclaredParameters:
    """Tests for get_declared_parameters, and for clashes."""

    _core_clash = {  # parameters, aliases, skipped
        'name': (('N_CORES', 'FAKE_B'), {}, 'N_CORES'),
        'alias': (('FAKE_A', 'FAKE_B'), {'n_cores': 'FAKE_A'}, 'FAKE_A'),
        }
    _removed_clash = {  # parameters, aliases, skipped
        'name': (('FAKE_REMOVED', 'FAKE_B'), {}, 'FAKE_REMOVED'),
        'alias': (('FAKE_A', 'FAKE_B'), {'fake_removed': 'FAKE_A'}, 'FAKE_A'),
        }

    @pytest.mark.usefixtures('fake_plugin')
    def test_cached(self, mocker):
        """Check that parameters are not found anew every time."""
        first = plugin_mod.get_declared_parameters()
        load = mocker.patch.object(plugins_api.Extension, 'load')
        assert plugin_mod.get_declared_parameters() == first
        load.assert_not_called()

    @parametrize('params,aliases,skipped', _core_clash.values(),
                 ids=_core_clash)
    def test_clash_with_core(self, params, aliases, skipped,
                             fake_plugin_parameters, caplog):
        """Check that parameters clashing with core ones are skipped."""
        caplog.set_level(logging.WARNING)
        source = _parameters_source('fake', params, aliases)
        fake_plugin_parameters(source=source)
        declared = plugin_mod.get_declared_parameters()
        assert declared == {'FAKE_B': 'fake'}
        assert f'Skipping parameter {skipped}' in caplog.text
        assert 'clashes with ViPErLEED parameter N_CORES' in caplog.text

    @parametrize('params,aliases,skipped', _removed_clash.values(),
                 ids=_removed_clash)
    def test_clash_with_removed(self, params, aliases, skipped,
                                fake_plugin_parameters, mocker, caplog):
        """Check that parameters removed from the core stay reserved."""
        caplog.set_level(logging.WARNING)
        mocker.patch.dict(_DEPRECATED, {'fakeremoved': ('0.1.0', '0.2.0')})
        source = _parameters_source('fake', params, aliases)
        fake_plugin_parameters(source=source)
        declared = plugin_mod.get_declared_parameters()
        assert declared == {'FAKE_B': 'fake'}
        assert f'Skipping parameter {skipped}' in caplog.text
        assert 'clashes with a parameter removed from ViPErLEED' in caplog.text

    def test_core_plugin_wins(self, fake_plugin_parameters, caplog):
        """Check that parameters of core plugins take precedence."""
        caplog.set_level(logging.WARNING)
        fake_plugin_parameters('core', core=True)
        fake_plugin_parameters('external')
        declared = plugin_mod.get_declared_parameters()
        assert declared == dict.fromkeys(('FAKE_BOOL', 'FAKE_LIST',
                                          'FAKE_NUMBER'), 'core')
        assert "parameter FAKE_BOOL of plugin 'external'" in caplog.text
        assert 'clashes with parameters of other plugins' in caplog.text

    @pytest.mark.usefixtures('fake_plugin')
    def test_declared(self):
        """Check the parameters of one plugin."""
        declared = plugin_mod.get_declared_parameters()
        assert list(declared) == ['FAKE_BOOL', 'FAKE_LIST', 'FAKE_NUMBER']
        assert set(declared.values()) == {'fake'}

    def test_external_clash(self, fake_plugin_parameters, caplog):
        """Check that clashing parameters of external plugins are skipped."""
        caplog.set_level(logging.WARNING)
        source = _parameters_source('two', ('FAKE_BOOL', 'OTHER'))
        fake_plugin_parameters('one')
        fake_plugin_parameters('two', source=source)
        declared = plugin_mod.get_declared_parameters()
        assert declared == {'FAKE_LIST': 'one',
                            'FAKE_NUMBER': 'one',
                            'OTHER': 'two'}
        assert "parameter FAKE_BOOL of plugin 'one'" in caplog.text
        assert "parameter FAKE_BOOL of plugin 'two'" in caplog.text

    def test_load_fails(self, fake_plugins, caplog):
        """Check that parameters that cannot be loaded are skipped."""
        caplog.set_level(logging.WARNING)
        module = fake_plugins.add_module('broken', 'raise ImportError("x")')
        fake_plugins.add_distribution(
            'broken-plugin',
            {'calc.parameters.broken': f'{module}:FakeParameters'},
            )
        assert not plugin_mod.get_declared_parameters()
        assert 'Its parameters are not available' in caplog.text

    def test_name_mismatch(self, fake_plugins, caplog):
        """Check skipping of a class whose name differs from its key."""
        caplog.set_level(logging.WARNING)
        source = _parameters_source('other', ())
        module = fake_plugins.add_module('wrong_name', source)
        fake_plugins.add_distribution(
            'wrong-name-plugin',
            {'calc.parameters.fake': f'{module}:FakeParameters'},
            )
        assert not plugin_mod.get_declared_parameters()
        assert 'differs from the one of its entry point' in caplog.text


class TestGetSelectedPlugins:
    """Tests for the get_selected_plugins function."""

    @pytest.mark.usefixtures('fake_plugin')
    def test_not_selected(self):
        """Check that a plugin with no selected backend is not used."""
        assert not plugin_mod.get_selected_plugins(Rparams())

    def test_selected(self, fake_cls):
        """Check selection of a plugin via one of its backends."""
        rpars = Rparams()
        rpars.BACKEND['search'] = 'fakesearch'
        assert plugin_mod.get_selected_plugins(rpars) == {'fake': fake_cls}

    def test_several_per_distribution(self, fake_plugin_parameters,
                                      fake_plugins):
        """Check that all the parameters of a distribution are used."""
        modules = fake_plugin_parameters('one')
        other = fake_plugins.add_module('two_parameters',
                                        _parameters_source('two', ('TWO_A',)))
        backend, parameters = modules['backend'], modules['parameters']
        fake_plugins.add_distribution('fake-plugin-one', {
            'calc.backend.search.onesearch': f'{backend}:Fake',
            'calc.parameters.one': f'{parameters}:FakeParameters',
            'calc.parameters.two': f'{other}:FakeParameters',
            })
        rpars = Rparams()
        rpars.BACKEND['search'] = 'onesearch'
        selected = plugin_mod.get_selected_plugins(rpars)
        assert sorted(selected) == ['one', 'two']
        assert selected['two'].parameters == ('TWO_A',)

    @pytest.mark.usefixtures('fake_plugin')
    def test_unknown_backend(self):
        """Check that unknown backends are ignored."""
        rpars = Rparams()
        rpars.BACKEND['search'] = 'unknown'
        assert not plugin_mod.get_selected_plugins(rpars)


class TestPluginParameters:
    """Tests for the PluginParameters base class."""

    _invalid = {  # class attributes, match_
        'no name': ({'name': ''}, 'no name'),
        'not identifier': ({'parameters': ('A B',)}, 'not a valid name'),
        'lowercase': ({'parameters': ('a',)}, 'not uppercase'),
        'no interpreter': ({'parameters': ('B',)}, 'no interpret_b'),
        'unknown alias target': ({'aliases': {'x': 'B'}}, 'aliases'),
        'unknown multiple': ({'accepts_multiple_assignments': ('B',)},
                             'accepts_multiple'),
        'unknown default': ({'defaults': {'B': 1}}, 'defaults'),
        'same alias': ({'aliases': {'A_': 'A'}}, 'more than once'),
        }

    @fixture(name='rpars')
    def fixture_rpars(self):
        """Return an Rparams selecting the backend of a fake plugin."""
        rpars = Rparams()
        rpars.BACKEND['search'] = 'fakesearch'
        return rpars

    def test_check_parameter_conflicts(self, fake_cls, rpars):
        """Check that _check_ methods are called."""
        interpreter = fake_cls(rpars)
        interpreter.check_parameter_conflicts()  # No conflict
        interpreter.settings['FAKE_NUMBER'] = 3
        with pytest.raises(ParameterConflictError):
            interpreter.check_parameter_conflicts()

    def test_defaults(self, fake_cls, rpars):
        """Check that defaults are stored in rpars, as copies."""
        interpreter = fake_cls(rpars)
        assert interpreter.settings is rpars.backend_settings['fake']
        assert rpars.backend_settings == {
            'fake': {'FAKE_BOOL': False, 'FAKE_LIST': []},
            }
        assert interpreter.settings['FAKE_LIST'] is not fake_cls.defaults[
            'FAKE_LIST'
            ]

    def test_defaults_keep_values(self, fake_cls, rpars):
        """Check that defaults do not replace existing values."""
        rpars.backend_settings['fake'] = {'FAKE_BOOL': True}
        fake_cls(rpars)
        assert rpars.backend_settings['fake'] == {'FAKE_BOOL': True,
                                                  'FAKE_LIST': []}

    @parametrize('attrs,match_', _invalid.values(), ids=_invalid)
    def test_invalid_declarations(self, attrs, match_):
        """Check complaints for invalid declarations."""
        attrs = {'name': 'test',
                 'parameters': ('A',),
                 'interpret_a': lambda self, assignment: None,
                 **attrs}
        with pytest.raises(TypeError, match=match_):
            type('Invalid', (PluginParameters,), attrs)

    def test_is_interpreter(self):
        """Check that plugins get the helpers of the core."""
        assert issubclass(PluginParameters, InterpreterBase)

    def test_iter_aliases(self, fake_cls):
        """Check the normalized names and aliases of a parameter."""
        aliases = tuple(fake_cls.iter_aliases('FAKE_BOOL'))
        assert aliases == ('fakebool', 'fakeswitch')

    def test_set_value(self, fake_cls, rpars):
        """Check that the helpers store values in settings."""
        interpreter = fake_cls(rpars)
        interpreter.interpret_fake_number(Assignment('7', 'FAKE_NUMBER'))
        assert rpars.backend_settings['fake']['FAKE_NUMBER'] == 7
        assert not hasattr(rpars, 'FAKE_NUMBER')


def _parameters_source(name, params, aliases=None):
    """Return the source of a module with a PluginParameters subclass.

    Parameters
    ----------
    name : str
        The name of the plugin.
    params : Sequence of str
        The names of the parameters. Their interpreters do nothing.
    aliases : dict, optional
        The aliases of the parameters. Default is no alias.

    Returns
    -------
    source : str
        The source code of the module, defining FakeParameters.
    """
    lines = [
        'from viperleed.calc.files.parameters import plugin_parameters',
        'class FakeParameters(plugin_parameters.PluginParameters):',
        f'    name = {name!r}',
        f'    parameters = {tuple(params)!r}',
        f'    aliases = {aliases or {}!r}',
        ]
    lines.extend(f'    def interpret_{p.lower()}(self, assignment): pass'
                 for p in params)
    return '\n'.join(lines) + '\n'
