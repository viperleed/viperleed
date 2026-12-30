"""Module api of viperleed.plugins.

The plugin API of ViPErLEED: discovery and loading of extensions to
ViPErLEED, both from core and from external plugins. This is the
only module of viperleed.plugins meant to be imported by users and by
plugins: see the "Plugins" page of the documentation for details.

Extensions are registered as entry points in a single group, GROUP.
The name of each entry point is a dotted key of the form
'<component>.<extension point...>.<name>', e.g.,
'calc.backend.search.viperleed-jax'. Its value is the target object,
e.g., 'viperleed_jax.backend:JaxSearch'. Entry points of the viperleed
distribution itself come from core plugins, i.e., the parts of
ViPErLEED that are implemented as plugins. All other ones come from
external plugins, i.e., separately installed distributions. Keys
must be unique, ignoring case: keys that differ only in case clash
(extensions of core plugins win, all clashing ones of external
plugins are skipped).

Discovery only reads the metadata of the installed distributions.
It never imports plugin code. The target of an extension is imported
only when it is explicitly loaded (via Extension.load, or via
load_extensions).

Besides the functions and the NO_PLUGINS_ARG constant defined here, the
public API comprises the constants CALC_BACKEND, CALC_PARAMETERS,
GUI_WINDOW (the known extension points), EXTENSION_POINTS, GROUP, and
PLUGIN_CODE_EXCEPTIONS, and the classes DistributionInfo, Extension,
PluginLoadError, and SkippedExtension. They are defined in the private
module _registry: always import them from this module.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

__all__ = (
    'CALC_BACKEND',
    'CALC_PARAMETERS',
    'EXTENSION_POINTS',
    'GROUP',
    'GUI_WINDOW',
    'NO_PLUGINS_ARG',
    'PLUGIN_CODE_EXCEPTIONS',
    'DistributionInfo',
    'Extension',
    'PluginLoadError',
    'SkippedExtension',
    'clear_cache',
    'get_extension',
    'iter_extensions',
    'iter_skipped_extensions',
    'load_extensions',
    'set_external_plugins_enabled',
    'external_plugins_enabled',
    )

import logging

from viperleed.plugins._registry import _REGISTRY
from viperleed.plugins._registry import CALC_BACKEND
from viperleed.plugins._registry import CALC_PARAMETERS
from viperleed.plugins._registry import EXTENSION_POINTS
from viperleed.plugins._registry import GROUP
from viperleed.plugins._registry import GUI_WINDOW
from viperleed.plugins._registry import PLUGIN_CODE_EXCEPTIONS
from viperleed.plugins._registry import DistributionInfo
from viperleed.plugins._registry import Extension
from viperleed.plugins._registry import PluginLoadError
from viperleed.plugins._registry import SkippedExtension

LOGGER = logging.getLogger(__name__)

# The command-line argument that disables external plugins. It is
# accepted by every ViPErLEED command-line interface. Pass it on to
# ViPErLEED subprocesses when external_plugins_enabled() is False.
NO_PLUGINS_ARG = '--no-plugins'


def clear_cache():
    """Forget all discovered extensions.

    The next call to any of the functions of this module discovers
    extensions anew. This is mostly useful for tests, or after
    installing a plugin while ViPErLEED is running.

    Returns
    -------
    None.
    """
    _REGISTRY.extensions = None
    _REGISTRY.skipped = None


def get_extension(key):
    """Return the extension registered with `key`.

    Parameters
    ----------
    key : str
        The full dotted key of the extension, e.g.,
        'calc.backend.search.viperleed-jax'.

    Returns
    -------
    extension : Extension
        A handle to the extension. Its target is not loaded yet.

    Raises
    ------
    KeyError
        If no valid extension is registered for `key`.
    """
    try:
        return _REGISTRY.get_extensions()[key]
    except KeyError:
        raise KeyError(f'No extension {key!r} found in the installed '
                       'distributions.') from None


def iter_extensions(prefix=''):
    """Yield the extensions whose key starts with `prefix`.

    Parameters
    ----------
    prefix : str, optional
        Select only the extensions whose key is `prefix`, or starts
        with `prefix` followed by a dot. For example, 'calc.backend'
        matches 'calc.backend.search.viperleed-jax', but not
        'calc.backend_extra.viperleed-jax'. A trailing dot in `prefix` is
        ignored. If empty, all extensions are yielded. Default is
        an empty string.

    Yields
    ------
    extension : Extension
        Handles to the selected extensions, sorted by key. Their
        targets are not loaded.
    """
    prefix = prefix.rstrip('.')
    for key, extension in _REGISTRY.get_extensions().items():
        if not prefix or key == prefix or key.startswith(f'{prefix}.'):
            yield extension


def iter_skipped_extensions(prefix=''):
    """Yield the extensions that were found, but cannot be used.

    Extensions are skipped if their key is invalid, if their key
    clashes with the one of another extension, or if they come from
    an external plugin when external plugins are disabled. Each
    skipped extension is reported only here: it is not available
    via get_extension, iter_extensions, or load_extensions.

    Parameters
    ----------
    prefix : str, optional
        Which skipped extensions to yield. See iter_extensions.
        Default is an empty string, i.e., yield all of them.

    Yields
    ------
    skipped : SkippedExtension
        The selected skipped extensions, and the reason why they
        were skipped, sorted by key.
    """
    prefix = prefix.rstrip('.')
    for skipped in _REGISTRY.get_skipped():
        key = skipped.extension.key
        if not prefix or key == prefix or key.startswith(f'{prefix}.'):
            yield skipped


def load_extensions(prefix='', base=None):
    """Load all the extensions whose key starts with `prefix`.

    Extensions that cannot be loaded are skipped, and a warning
    naming distribution, version, key, and reason is logged.

    Parameters
    ----------
    prefix : str, optional
        Which extensions to load. See iter_extensions.
        Default is an empty string, i.e., load all extensions.
    base : type, optional
        If given, the targets of all extensions must be subclasses
        of `base`. Those that are not are skipped. Default is None.

    Returns
    -------
    loaded : dict
        Keys are the keys of the extensions that were loaded
        successfully, values the targets.
    """
    loaded = {}
    for extension in iter_extensions(prefix):
        try:
            loaded[extension.key] = extension.load(base=base)
        except PluginLoadError as exc:
            LOGGER.warning(f'{exc} Skipping it.')
    return loaded


def set_external_plugins_enabled(enabled):
    """Enable or disable the discovery of external plugins.

    The extensions of core plugins, i.e., the entry points of the
    viperleed distribution itself, are always available. The --no-plugins
    command-line argument calls set_external_plugins_enabled(False).

    The setting holds for the current process only. Processes
    started with the 'spawn' method of multiprocessing (the default
    on Windows and macOS) do not inherit it: they discover all
    plugins anew. Pass NO_PLUGINS_ARG on the command line of
    ViPErLEED subprocesses to disable plugins there too. The worker
    processes of viperleed.calc do not use the extensions of this
    module, hence they are not affected.

    Parameters
    ----------
    enabled : bool
        Whether extensions from external plugins should be
        discovered.

    Returns
    -------
    None.
    """
    enabled = bool(enabled)
    if enabled != _REGISTRY.external_plugins_enabled:
        _REGISTRY.external_plugins_enabled = enabled
        clear_cache()


def external_plugins_enabled():
    """Return whether external plugins are discovered."""
    return _REGISTRY.external_plugins_enabled
