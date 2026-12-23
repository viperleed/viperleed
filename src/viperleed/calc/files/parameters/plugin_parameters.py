"""Module plugin_parameters of viperleed.calc.files.parameters.

Defines the PluginParameters base class, for the parameters that
plugins add to a PARAMETERS file, and functions for finding them.

A plugin registers a subclass of PluginParameters as an entry point
with key 'calc.parameters.<name>' (see viperleed.plugins). The values
of its parameters are stored in the backend_settings['<name>'] dict
of the Rparams of the calculation. The parameters of a plugin are
used only if one of the backends selected (via BACKEND) comes from
the same distribution as its PluginParameters. A distribution may
register more than one PluginParameters, each with its own name:
they are all used if one of its backends is selected.

Finding the parameters of plugins requires importing (only) the
modules that define the PluginParameters subclasses. Plugin authors
must make sure that importing them is cheap.

Only PluginParameters is part of the plugin API. The functions of
this module are used by viperleed.calc for reading and interpreting
PARAMETERS files.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from collections import defaultdict
import copy
from difflib import get_close_matches
import logging

from viperleed import __version__
from viperleed.calc.backends import registry as backends
from viperleed.calc.lib.string_utils import parent_name
from viperleed.plugins import api as plugins_api

from .errors import ParameterNotRecognizedError
from .interpreter_base import InterpreterBase
from .known_parameters import _PARAM_ALIAS as _CORE_ALIASES
from .known_parameters import _make_alias
from .known_parameters import did_you_mean as _core_did_you_mean
from .known_parameters import from_alias as _core_from_alias
from .known_parameters import is_removed

__all__ = ('PluginParameters',)


# Appended to the messages about parameters that nobody knows
UNKNOWN_PARAMETER_HINT = (
    'If this is a parameter of a plugin, make sure that the plugin is '
    'installed, and that external plugins are not disabled via '
    f'{plugins_api.NO_PLUGINS_ARG}. Known plugins are listed in the '
    'documentation of ViPErLEED plugins at '
    f'{backends.DOCS_URL}.'
    )

_LOGGER = logging.getLogger(parent_name(__name__))


def accepts_multiple_assignments(param):
    """Return whether `param` of a plugin may be assigned many times."""
    declarations = _DECLARATIONS.update()
    plugin = declarations.parameters.get(param)
    if plugin is None:
        return False
    return param in declarations.classes[plugin].accepts_multiple_assignments


def did_you_mean(unknown_param):
    """Return a close match for `unknown_param`, also from plugins.

    Parameters
    ----------
    unknown_param : str
        The name of a parameter that is not known.

    Returns
    -------
    close_match : str
        The name of a parameter, either a core one or one of
        a plugin, whose name or alias is close to `unknown_param`.

    Raises
    ------
    TypeError
        If `unknown_param` is not a string.
    ParameterNotRecognizedError
        If there is no close match.
    """
    try:
        return _core_did_you_mean(unknown_param)
    except ParameterNotRecognizedError:
        pass
    aliases = _DECLARATIONS.update().aliases
    close_matches = get_close_matches(_make_alias(unknown_param), aliases)
    if not close_matches:
        raise ParameterNotRecognizedError(unknown_param)
    return aliases[close_matches[0]]


def from_alias(known_param_or_alias):
    """Return a parameter name, possibly from its alias.

    Contrary to known_parameters.from_alias, parameters of plugins
    are also considered.

    Parameters
    ----------
    known_param_or_alias : str
        The name of a parameter or one of its aliases.

    Returns
    -------
    known_param : str
        The name of the known parameter. It may be one of a plugin.

    Raises
    ------
    TypeError
        If known_param_or_alias is not a string.
    ParameterNotRecognizedError
        If known_param_or_alias is neither a core parameter nor
        a parameter of a plugin.
    """
    try:
        return _core_from_alias(known_param_or_alias)
    except ParameterNotRecognizedError:
        pass
    aliases = _DECLARATIONS.update().aliases
    try:
        return aliases[_make_alias(known_param_or_alias)]
    except KeyError:
        raise ParameterNotRecognizedError(known_param_or_alias) from None


def get_declared_parameters():
    """Return the parameters declared by plugins.

    Returns
    -------
    parameters : dict
        Keys are the names of the parameters of all plugins (in the
        order in which they are declared, plugin by plugin), values
        the name of the plugin that declares them.
    """
    return dict(_DECLARATIONS.update().parameters)


def get_plugin_distribution(plugin):
    """Return the DistributionInfo of the provider of `plugin`."""
    return _DECLARATIONS.update().extensions[plugin].distribution


def get_selected_plugins(rpars):
    """Return the PluginParameters of plugins whose backends are used.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.

    Returns
    -------
    selected : dict
        Keys are the names of the plugins that provide at least one
        of the backends selected in `rpars`, values their subclass
        of PluginParameters.
    """
    declarations = _DECLARATIONS.update()
    selected_distributions = []
    for role, name in rpars.BACKEND.items():
        try:
            extension = backends.available_backends(role)[name]
        except KeyError:  # Unknown name
            continue
        selected_distributions.append(extension.distribution)
    return {
        plugin: declarations.classes[plugin]
        for plugin, extension in declarations.extensions.items()
        if extension.distribution in selected_distributions
        }


class PluginParameters(InterpreterBase):
    """Base class for the parameters that a plugin adds to PARAMETERS.

    Register a subclass as an entry point with key 'calc.parameters.
    <name>' in group 'viperleed.plugins'. Importing the module that
    defines it must be cheap. Implement an 'interpret_<param>' method
    (with <param> in lowercase) for each of the parameters declared.
    It receives one Assignment, and stores the interpreted value in
    self.settings, e.g., via the helpers of InterpreterBase (like
    interpret_bool_parameter) or via self.settings[<PARAM>] = value.
    Raise a ParameterError (from viperleed.calc.files.parameters.
    errors) for invalid assignments. Methods whose name starts with
    '_check_' are called without arguments after all the parameters
    have been interpreted. They should raise a ParameterError if the
    values of the parameters (of the plugin or of the core) do not
    fit together.

    An instance is created every time the PARAMETERS of a calculation
    are interpreted, if one of the backends selected is provided by
    the same distribution as the PluginParameters subclass.

    Attributes
    ----------
    accepts_multiple_assignments : tuple of str
        The names of the parameters that may be given more than once,
        each assignment being meaningful (e.g., one per flag). For all
        others, only the last assignment matters. All assignments are
        interpreted in any case, in the order of the PARAMETERS file.
        Default is no parameter.
    aliases : dict
        Other names for the parameters (e.g., a shorter one). Keys are
        aliases, values the corresponding parameter names. Like all
        parameter names, names and aliases are case insensitive, and
        underscores are ignored: do not add aliases that differ from
        a name only in case or underscores (e.g., 'VLJBATCHSIZE' for
        'VLJ_BATCH_SIZE'). Default is no alias.
    defaults : dict
        The default values of the parameters, keyed by their names.
        They are stored in self.settings exactly as given (a deep copy
        of them), without being interpreted: give them in the form in
        which your interpret_<param> methods store values. Parameters
        without a default are not in self.settings (not even as keys)
        unless they are given in PARAMETERS. Default is empty.
    name : str
        The name of the plugin. It must be the same as the last part
        of the key of the entry point. It is the key of the dict of
        settings of this plugin in Rparams.backend_settings.
    parameters : tuple of str
        The names of the parameters, in uppercase. Use a prefix that
        is unique to your plugin (e.g., 'VLJ_' for viperleed-jax), so
        that they do not clash with those of ViPErLEED or of other
        plugins. Parameters that clash are skipped with a warning.
    rpars : Rparams
        The parameters of the calculation.
    settings : dict
        The values of the parameters of this plugin, keyed by their
        name. It is rpars.backend_settings[name]. The values are deep
        copied (e.g., for the domains of a multi-domain calculation),
        and may be pickled, together with rpars: they must support
        both.
    slab : Slab or None
        The structure of the calculation. It is None while the main
        PARAMETERS file of a multi-domain calculation is interpreted.
        The PARAMETERS of each domain are interpreted with its slab.
    """

    accepts_multiple_assignments = ()
    aliases = {}
    defaults = {}
    name = ''
    parameters = ()

    def __init_subclass__(cls, **kwargs):
        """Make sure that the declarations of a subclass are valid."""
        super().__init_subclass__(**kwargs)
        cls._validate_declarations()

    def __init__(self, rpars):
        """Initialize the parameters of this plugin for `rpars`.

        The defaults are stored in rpars.backend_settings for all
        the parameters that have no value yet.

        Parameters
        ----------
        rpars : Rparams
            The parameters of the calculation.
        """
        super().__init__(rpars)
        settings = rpars.backend_settings.setdefault(self.name, {})
        for param, value in self.defaults.items():
            settings.setdefault(param, copy.deepcopy(value))

    @property
    def settings(self):
        """Return the values of the parameters of this plugin."""
        return self.rpars.backend_settings[self.name]

    @classmethod
    def iter_aliases(cls, param):
        """Yield the normalized names and aliases of `param`."""
        yield _make_alias(param)
        yield from (_make_alias(alias) for alias, target in cls.aliases.items()
                    if target == param)

    def check_parameter_conflicts(self):
        """Call all the methods whose name starts with '_check_'."""
        checkers = (name for name in dir(self) if name.startswith('_check_'))
        for checker in checkers:
            getattr(self, checker)()

    @classmethod
    def _validate_declarations(cls):
        """Raise TypeError if the declarations of cls are invalid."""
        def _complain(reason):
            raise TypeError(f'Invalid parameters in {cls.__qualname__}: '
                            f'{reason}.')
        if cls.parameters and not cls.name:
            _complain('no name')
        for param in cls.parameters:
            if not isinstance(param, str) or not param.isidentifier():
                _complain(f'{param!r} is not a valid name')
            if param != param.upper():
                _complain(f'{param!r} is not uppercase')
            if not callable(getattr(cls, f'interpret_{param.lower()}', None)):
                _complain(f'no interpret_{param.lower()} method')
        declared = {
            'accepts_multiple_assignments': cls.accepts_multiple_assignments,
            'aliases': cls.aliases.values(),
            'defaults': cls.defaults,
            }
        for attr, params in declared.items():
            unknown = set(params).difference(cls.parameters)
            if unknown:
                _complain(f'{attr} contains undeclared parameters '
                          + ', '.join(sorted(unknown)))
        all_aliases = [a for p in cls.parameters for a in cls.iter_aliases(p)]
        if len(all_aliases) != len(set(all_aliases)):
            _complain('the same name or alias is used more than once')

    def _set_parameter_value(self, param, value):
        """Store `value` for `param` in self.settings."""
        self.settings[param.upper()] = value


# Just a container of process-wide state, with discovery logic
# pylint: disable-next=too-few-public-methods
class _Declarations:
    """The parameters declared by the plugins found in this process.

    Attributes
    ----------
    aliases : dict
        Keys are the normalized names and aliases of all the usable
        parameters of plugins, values the names of the parameters.
    classes : dict
        Keys are the names of the plugins, values their subclasses
        of PluginParameters.
    extensions : dict
        Keys are the names of the plugins, values the corresponding
        viperleed.plugins.api.Extension handles.
    parameters : dict
        Keys are the names of all the usable parameters of plugins,
        values the names of the plugins that declare them.
    """

    def __init__(self):
        """Initialize an empty instance."""
        self._found = None  # The extensions the others come from
        self.aliases = {}
        self.classes = {}
        self.extensions = {}
        self.parameters = {}

    def update(self):
        """Find the parameters of plugins, if not done yet. Return self.

        The parameters are found anew every time the extensions found
        by viperleed.plugins change (e.g., after clearing its cache,
        or after enabling or disabling external plugins).

        Returns
        -------
        self : _Declarations
            This instance, with up-to-date attributes.
        """
        point = plugins_api.CALC_PARAMETERS
        found = tuple(
            extension
            for extension in plugins_api.iter_extensions(point)
            if extension.extension_point == point
            )
        if found == self._found:
            return self
        self._found = found
        self.extensions, self.classes = self._load(found)
        self.aliases, self.parameters = {}, {}
        skipped = self._find_clashes()
        for plugin, cls in self.classes.items():
            for param in cls.parameters:
                if (plugin, param) in skipped:
                    continue
                self.parameters[param] = plugin
                self.aliases.update(dict.fromkeys(cls.iter_aliases(param),
                                                  param))
        return self

    def _find_clashes(self):
        """Return the (plugin, param) pairs that clash with others.

        A parameter of a plugin clashes with a core parameter (i.e., one
        of known_parameters, including those removed from ViPErLEED,
        which are refused when reading PARAMETERS), or with one of
        another plugin, if one of their names or aliases is the same.
        Parameters of plugins never take the place of core parameters.
        Parameters of core plugins (i.e., those registered by the
        viperleed distribution itself) take precedence over those of
        external plugins. When parameters of two external plugins clash,
        both are skipped. A warning is logged for all skipped
        parameters.

        Returns
        -------
        skipped : set
            The (plugin, param) pairs that should not be used.
        """
        skipped = {}  # {(plugin, param): reason}
        claims = defaultdict(set)  # {alias: {(plugin, param), ...}}
        for plugin, cls in self.classes.items():
            for param in cls.parameters:
                for alias in cls.iter_aliases(param):
                    claims[alias].add((plugin, param))
        for alias, claimants in sorted(claims.items()):
            if alias in _CORE_ALIASES:
                reason = f'ViPErLEED parameter {_CORE_ALIASES[alias]}'
                skipped.update(dict.fromkeys(claimants, reason))
                continue
            if is_removed(alias, __version__):
                reason = 'a parameter removed from ViPErLEED'
                skipped.update(dict.fromkeys(claimants, reason))
                continue
            if len({plugin for plugin, _ in claimants}) <= 1:
                continue
            core = {(plugin, param) for plugin, param in claimants
                    if self.extensions[plugin].is_core}
            winners = core if len(core) == 1 else set()
            reason = 'parameters of other plugins'
            for claimant in claimants - winners:
                skipped.setdefault(claimant, reason)
        for (plugin, param), reason in sorted(skipped.items()):
            _LOGGER.warning(
                f'Skipping parameter {param} of plugin {plugin!r} (from '
                f'{self.extensions[plugin].distribution}): its name or one '
                f'of its aliases clashes with {reason}.'
                )
        return set(skipped)

    @staticmethod
    def _load(found):
        """Return extensions and classes of the plugins that load."""
        loaded, classes = {}, {}
        for extension in found:
            try:
                cls = extension.load(base=PluginParameters)
            except plugins_api.PluginLoadError as exc:
                _LOGGER.warning(f'{exc} Its parameters are not available.')
                continue
            if cls.name != extension.name:
                _LOGGER.warning(
                    f'Cannot use parameters {extension.key!r} from '
                    f'{extension.distribution}: the name of its class '
                    f'({cls.name!r}) differs from the one of its entry point.'
                    )
                continue
            loaded[extension.name] = extension
            classes[extension.name] = cls
        return loaded, classes


_DECLARATIONS = _Declarations()
