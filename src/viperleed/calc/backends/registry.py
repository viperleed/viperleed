"""Module registry of viperleed.calc.backends.

Functions for finding, selecting, checking, and running the backends
of viperleed.calc, and for showing the log messages of external
ones. Backends are registered as entry points with keys
'calc.backend.<role>.<name>' (see viperleed.plugins). The backends
selected for a calculation are in the BACKEND attribute of its Rparams
(a Backends, i.e., a {role: name} dict).
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from collections import defaultdict
from contextlib import contextmanager
import logging

from viperleed.calc.backends import roles as backend_roles
from viperleed.calc.backends.base import DeltasBackend
from viperleed.calc.backends.base import ErrorcalcBackend
from viperleed.calc.backends.base import PhaseshiftsBackend
from viperleed.calc.backends.base import RefcalcBackend
from viperleed.calc.backends.base import SearchBackend
from viperleed.calc.backends.errors import BackendCheckError
from viperleed.calc.backends.errors import UnknownBackendError
from viperleed.plugins import api as plugins_api


# Where users find the documentation, including that of plugins.
# Not the URL of a page, which may move between versions.
DOCS_URL = 'https://www.viperleed.org'

# Names and aliases of the backends of each role, and the external
# backends skipped because of clashes: {role: (backends found, result)}
_ALIAS_TABLES = {}
_BASES = {
    backend_roles.DELTAS: DeltasBackend,
    backend_roles.ERRORCALC: ErrorcalcBackend,
    backend_roles.PHASESHIFTS: PhaseshiftsBackend,
    backend_roles.REFCALC: RefcalcBackend,
    backend_roles.SEARCH: SearchBackend,
    }
_CALC_LOGGER = logging.getLogger('viperleed.calc')
_LOGGER = logging.getLogger(__name__)

# The loggers of plugins that attach_plugin_loggers gave the handlers
# of viperleed.calc: {logger name: (handlers added, previous level)}
_PLUGIN_LOGGERS = {}


def attach_plugin_loggers(rpars, roles=backend_roles.ROLES):
    """Show the log messages of the external backends selected.

    viperleed.calc writes to its log file and to the console only the
    messages of its own loggers. Give the logger of the top-level
    package of each external backend selected for `roles` (e.g.,
    'viperleed_jax') the same handlers as the viperleed.calc logger,
    and its effective level. Core backends, which log under
    viperleed.calc, and backends that cannot be loaded are skipped.
    Whether the loggers propagate their messages is not changed.
    Call detach_plugin_loggers to undo.

    It is safe to call this function more than once (e.g., again for
    a backend selected only for one structural domain): handlers are
    never added twice to the same logger, so messages are never
    duplicated, and detach_plugin_loggers restores the state before
    the first call.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    roles : Iterable of str, optional
        The roles whose backends should be considered. Default is
        all the roles.

    Returns
    -------
    None.
    """
    for package in _get_plugin_packages(rpars, roles):
        plugin_logger = logging.getLogger(package)
        added, _ = _PLUGIN_LOGGERS.setdefault(package,
                                              ([], plugin_logger.level))
        added.extend(_share_calc_handlers(plugin_logger))


def available_backends(role):
    """Return the backends registered for `role`.

    Getting the backends does not import any of them.

    Parameters
    ----------
    role : str
        One of roles.ROLES.

    Returns
    -------
    backends : dict
        Keys are the names of the backends, values the corresponding
        viperleed.plugins.api.Extension handles, sorted by name.

    Raises
    ------
    ValueError
        If `role` is not one of roles.ROLES.
    """
    extension_point = _get_extension_point(role)
    return {extension.name: extension
            for extension in plugins_api.iter_extensions(extension_point)
            if extension.extension_point == extension_point}


def check_backends(rpars, roles, multi_domain=False):
    """Make sure that the backends selected for `roles` can be used.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    roles : Iterable of str
        The roles whose backends should be checked.
    multi_domain : bool, optional
        Whether this is a calculation with multiple structural domains.
        If True, the backends of roles other than those in
        roles.PER_DOMAIN_ROLES must support domains. Default is False.

    Also log a warning for each external backend of `roles` that
    is skipped because its name or one of its aliases clashes with
    those of other backends (see get_backend_class), even if it is
    not selected. Each clash is logged only once.

    Raises
    ------
    ValueError
        If any of `roles` is not one of roles.ROLES.
    UnknownBackendError
        If a backend selected is not available.
    BackendCheckError
        If a backend selected cannot be used for this calculation.
    """
    roles = tuple(roles)
    for role in roles:
        _get_extension_point(role)  # Raises for unknown roles
    for role in roles:
        _get_alias_table(role)  # Warns about clashes
        name = rpars.BACKEND[role]
        backend_cls = get_backend_class(role, name)
        needs_domains = (multi_domain
                         and role not in backend_roles.PER_DOMAIN_ROLES)
        if needs_domains and not backend_cls.supports_domains:
            raise BackendCheckError(
                f'The {role} backend {_describe(role, name)} does not '
                'support calculations with multiple structural domains. '
                f'Select another one via BACKEND {role} = <name>.'
                )
        backend_cls().check(rpars)


def detach_plugin_loggers():
    """Undo attach_plugin_loggers: remove handlers, restore levels."""
    while _PLUGIN_LOGGERS:
        package, (added, level) = _PLUGIN_LOGGERS.popitem()
        plugin_logger = logging.getLogger(package)
        for handler in added:
            plugin_logger.removeHandler(handler)
        plugin_logger.setLevel(level)


def get_backend_class(role, name):
    """Return the class of the backend called `name` for `role`.

    Parameters
    ----------
    role : str
        One of roles.ROLES.
    name : str
        The unique name of the backend, not one of its aliases.
        See also resolve_backend_name.

    Returns
    -------
    backend_cls : type
        The backend class, a subclass of the base class of `role`.

    Raises
    ------
    ValueError
        If `role` is not one of roles.ROLES.
    UnknownBackendError
        If there is no backend `name` for `role`, if it cannot be
        loaded, or if it is an external backend whose name or one
        of whose aliases clashes with those of another backend.
    """
    try:
        extension = available_backends(role)[name]
    except KeyError:
        message = _unknown_backend_message(role, name)
        raise UnknownBackendError(message) from None
    backend_cls = _load_backend(role, name, extension)
    if extension.is_core:  # Never skipped
        return backend_cls
    _, skipped = _get_alias_table(role)
    if name in skipped:
        raise UnknownBackendError(
            f'Cannot use {role} backend {_describe(role, name)}: '
            f'{skipped[name]}.'
            )
    return backend_cls


def get_base_class(role):
    """Return the base class of the backends for `role`.

    Raises
    ------
    ValueError
        If `role` is not one of roles.ROLES.
    """
    _get_extension_point(role)  # Raises for unknown roles
    return _BASES[role]


def get_file_patterns(rpars, kind):
    """Return the glob patterns of files declared by selected backends.

    Backends that cannot be loaded are silently skipped.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    kind : {'out_files', 'supp_files'}
        Which files to return.

    Returns
    -------
    patterns : set of str
        The glob patterns declared by all the backends selected.
    """
    return {pattern
            for backend_cls in _iter_selected_classes(rpars)
            for pattern in getattr(backend_cls, kind)}


def get_skipped_sections(rpars, run):
    """Return the sections in `run` that the selected backends skip.

    Which sections are skipped depends on the search backend selected:
    - Section 2 (delta amplitudes), if the search backend does not
      require it, and a search (section 3 or 4) comes after it in
      `run`. Without a search after it (e.g., RUN = 1-2), section 2
      runs: users may want the delta amplitudes for later.
    - Sections 31 and 12 that directly follow a search, if the search
      backend also does their work (i.e., if its attribute
      includes_superpos_and_rfactor is True).
    Nothing is skipped if the search backend cannot be loaded: the
    checks performed before the calculation starts report this.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    run : Sequence of int
        The indices of the sections to be run (e.g., rpars.RUN).

    Returns
    -------
    skipped : set of int
        The positions in `run` of the sections that should not run.

    Raises
    ------
    BackendCheckError
        If `run` contains a section 31 or 12 that does not directly
        follow a search, and the search backend can run superpos only
        as part of the search.
    """
    search = (3, 4)
    search_tail = (31, 12)
    try:
        search_cls = rpars.BACKEND.get_class(backend_roles.SEARCH)
    except UnknownBackendError:
        return set()
    skipped = set()
    after_search = False
    for position, section in enumerate(run):
        if section in search_tail and after_search:
            if search_cls.includes_superpos_and_rfactor:
                skipped.add(position)
            continue
        after_search = section in search
        if section in search_tail and not search_cls.can_run_superpos():
            raise BackendCheckError(
                f'Section {section} cannot run on its own with search '
                f'backend {search_cls.name!r}: this backend calculates '
                'superpos and the R factor as part of the search (section '
                f'3). Remove {section} from RUN, or select another search '
                'backend.'
                )
        if (section == 2
                and not search_cls.requires_deltas
                and any(s in search for s in run[position+1:])):
            skipped.add(position)
    return skipped


def log_backends(rpars, roles, logger=_LOGGER):
    """Log which backends are used for `roles`, and who provides them.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    roles : Iterable of str
        The roles whose backends should be logged.
    logger : logging.Logger, optional
        The logger to use. Default is the logger of this module.

    Returns
    -------
    None.
    """
    lines = []
    for role in roles:
        name = rpars.BACKEND[role]
        distribution = available_backends(role)[name].distribution
        lines.append(f'    {role}: {name} (from {distribution})')
    if lines:
        text = '\n'.join(lines)
        logger.info(f'Backends that may be used in this run:\n{text}')


@contextmanager
def plugin_logs_shown(plugin_cls, level_from=_CALC_LOGGER):
    """Temporarily show the log messages of the package of `plugin_cls`.

    Like attach_plugin_loggers, but only while in this context, and
    for the logger of the top-level package of the module defining
    `plugin_cls` (e.g., a subclass of PluginParameters). Nothing is
    done for classes of viperleed itself.

    Parameters
    ----------
    plugin_cls : type
        A class defined by a plugin.
    level_from : logging.Logger, optional
        The logger whose effective level the logger of the plugin
        takes, e.g., one silenced in the context of the caller.
        Default is the viperleed.calc logger.

    Yields
    ------
    None.
    """
    package = plugin_cls.__module__.split('.')[0]
    if package == _CALC_LOGGER.name.split('.')[0]:
        yield
        return
    plugin_logger = logging.getLogger(package)
    level = plugin_logger.level
    added = _share_calc_handlers(plugin_logger)
    plugin_logger.setLevel(level_from.getEffectiveLevel())
    try:
        yield
    finally:
        for handler in added:
            plugin_logger.removeHandler(handler)
        plugin_logger.setLevel(level)


def remove_skipped_sections(rpars, run):
    """Return the sections in `run` that the selected backends run.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    run : Sequence
        The sections to be run (e.g., rpars.RUN).

    Returns
    -------
    sections : list
        The items of `run`, without those that the selected backends
        skip (see get_skipped_sections).

    Raises
    ------
    BackendCheckError
        If `run` contains a section 31 or 12 that does not directly
        follow a search, and the search backend can run superpos only
        as part of the search.
    """
    skipped = get_skipped_sections(rpars, run)
    return [s for i, s in enumerate(run) if i not in skipped]


def resolve_backend_name(role, name_or_alias):
    """Return the unique name of a backend from its name or alias.

    Names and aliases are case-insensitive. Names and aliases of
    core backends take precedence. Exact names of external
    backends are then found without importing any plugin code.
    Finding their aliases requires loading the backends registered
    for `role`. Those that cannot be loaded are skipped, as are the
    external backends whose name or aliases clash with those of
    other backends (see get_backend_class).

    Parameters
    ----------
    role : str
        One of roles.ROLES.
    name_or_alias : str
        The name, or one of the aliases, of a backend for `role`.

    Returns
    -------
    name : str
        The unique name of the backend.

    Raises
    ------
    ValueError
        If `role` is not one of roles.ROLES.
    UnknownBackendError
        If no backend for `role` has `name_or_alias` as its name or
        as one of its aliases.
    """
    wanted = name_or_alias.casefold()
    backends = available_backends(role)
    core = {name: extension for name, extension in backends.items()
            if extension.is_core}
    for name in core:
        if name.casefold() == wanted:
            return name
    for name, backend_cls in _load_backends(role, core).items():
        if wanted in (alias.casefold() for alias in backend_cls.aliases):
            return name
    for name in backends:
        if name.casefold() == wanted:
            return name
    labels, _ = _get_alias_table(role)
    try:
        return labels[wanted]
    except KeyError:
        message = _unknown_backend_message(role, name_or_alias)
        raise UnknownBackendError(message) from None


def run_backend(role, slab, rpars, method='run', **kwargs):
    """Run the backend selected for `role` in its numerical library.

    Parameters
    ----------
    role : str
        One of roles.ROLES.
    slab : Slab
        The structure of the calculation, passed on to `method`.
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    method : str, optional
        The name of the method of the backend to be called (e.g.,
        'superpos' for a search backend). Default is 'run'.
    **kwargs : object
        Other keyword arguments for `method`.

    Returns
    -------
    result : object
        Whatever `method` returns.
    """
    backend = rpars.BACKEND.get_backend(role)
    with backend.numerical_library():
        return getattr(backend, method)(slab, rpars, **kwargs)


def _describe(role, name):
    """Return the name of a backend with the package that provides it."""
    extension = available_backends(role).get(name)
    if extension is None:
        return repr(name)
    return f'{name!r} (from {extension.distribution})'


def _get_alias_table(role):
    """Return names and aliases of the backends of `role`, and clashes.

    An external backend is skipped if its name or one of its
    aliases is, ignoring case, also the name or an alias of another
    backend for `role`. Core backends are never skipped. A
    warning is logged for each skipped backend, only once until the
    extensions found by viperleed.plugins change. Backends that
    cannot be loaded keep their name, but have no aliases.

    Parameters
    ----------
    role : str
        One of roles.ROLES.

    Returns
    -------
    labels : dict
        Keys are the case-folded names and aliases of the backends
        that are not skipped, values the corresponding backend names.
        Names and aliases of core backends come first.
    skipped : dict
        Keys are the names of the external backends skipped,
        values the reason.
    """
    backends = available_backends(role)
    found = tuple(backends.values())
    cached_found, cached = _ALIAS_TABLES.get(role, ((), None))
    if cached is not None and cached_found == found:
        return cached
    classes = _load_backends(role, backends)
    claims = defaultdict(set)  # {case-folded name or alias: {names}}
    for name in backends:
        claims[name.casefold()].add(name)
    for name, backend_cls in classes.items():
        for alias in backend_cls.aliases:
            claims[alias.casefold()].add(name)
    skipped = {}
    for label, claimants in sorted(claims.items()):
        for name in sorted(claimants):
            if len(claimants) < 2 or backends[name].is_core:
                continue
            others = ', '.join(repr(n) for n in sorted(claimants - {name}))
            skipped.setdefault(
                name,
                f'its name or alias {label!r} clashes with the one of '
                f'backend {others}'
                )
    for name, reason in skipped.items():
        _LOGGER.warning(f'Skipping {role} backend {_describe(role, name)}: '
                        f'{reason}.')
    # Names before aliases, core before external backends
    usable = sorted((n for n in backends if n not in skipped),
                    key=lambda n: (not backends[n].is_core, n))
    labels = {}
    for name in usable:
        labels.setdefault(name.casefold(), name)
    for name in usable:
        for alias in getattr(classes.get(name), 'aliases', ()):
            labels.setdefault(alias.casefold(), name)
    _ALIAS_TABLES[role] = (found, (labels, skipped))
    return labels, skipped


def _get_extension_point(role):
    """Return the extension point for the backends of `role`."""
    if role not in _BASES:
        raise ValueError(f'Unknown backend role {role!r}. Roles are '
                         + ', '.join(backend_roles.ROLES) + '.')
    return f'{plugins_api.CALC_BACKEND}.{role}'


def _get_plugin_packages(rpars, roles):
    """Return the top-level packages of selected external backends.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    roles : Iterable of str
        The roles whose backends should be considered.

    Returns
    -------
    packages : set of str
        The names of the top-level packages of the modules defining
        the classes of the external backends selected for `roles`
        that can be loaded. Never includes 'viperleed', as messages
        of its loggers would otherwise reach viperleed.calc twice.
    """
    own_package = _CALC_LOGGER.name.split('.')[0]
    packages = {backend_cls.__module__.split('.')[0]
                for backend_cls in _iter_selected_classes(rpars, roles)}
    packages.discard(own_package)
    return packages


def _iter_selected_classes(rpars, roles=None):
    """Yield the classes of the backends selected in `rpars`.

    Parameters
    ----------
    rpars : Rparams
        The parameters of the calculation. Its BACKEND attribute
        holds the names of the backends selected.
    roles : Iterable of str, optional
        The roles whose backends should be considered. Default is
        all the roles in rpars.BACKEND.

    Yields
    ------
    backend_cls : type
        The class of each backend selected for `roles` that can be
        loaded. Backends that cannot be loaded, and unknown roles, are
        silently skipped.
    """
    selected = getattr(rpars, 'BACKEND', {})
    if roles is None:
        roles = tuple(selected)
    for role in roles:
        try:
            yield get_backend_class(role, selected[role])
        except (KeyError, ValueError, UnknownBackendError):
            continue


def _load_backend(role, name, extension):
    """Return the class of backend `name` for `role` from `extension`.

    Parameters
    ----------
    role : str
        One of roles.ROLES.
    name : str
        The name of the backend, i.e., the last part of the key of
        `extension`.
    extension : viperleed.plugins.api.Extension
        The handle of the entry point of the backend.

    Returns
    -------
    backend_cls : type
        The backend class, a subclass of the base class of `role`.

    Raises
    ------
    UnknownBackendError
        If the backend cannot be loaded, if the name of its class
        differs from `name`, or if it is a search backend that cannot
        run superpos (neither on its own nor as part of the search).
    """
    try:
        backend_cls = extension.load(base=get_base_class(role))
    except plugins_api.PluginLoadError as exc:
        raise UnknownBackendError(
            f'Cannot use {role} backend {name!r}. {exc}'
            ) from exc
    if backend_cls.name != name:
        raise UnknownBackendError(
            f'Cannot use {role} backend {name!r} from '
            f'{extension.distribution}: the name of its class '
            f'({backend_cls.name!r}) differs from the one of its entry point.'
            )
    if (role == backend_roles.SEARCH
            and not backend_cls.includes_superpos_and_rfactor
            and not backend_cls.can_run_superpos()):
        raise UnknownBackendError(
            f'Cannot use {role} backend {name!r} from '
            f'{extension.distribution}: it runs superpos neither on its '
            'own nor as part of the search.'
            )
    return backend_cls


def _load_backends(role, backends):
    """Return the classes of the `backends` of `role` that load.

    Parameters
    ----------
    role : str
        One of roles.ROLES.
    backends : dict
        Keys are names of backends, values their Extension handles.

    Returns
    -------
    classes : dict
        Keys are the names of the backends that can be loaded, are
        subclasses of the base class of `role`, and whose class has
        the same name as their entry point. Values are the classes.
    """
    classes = {}
    for name, extension in backends.items():
        try:
            classes[name] = _load_backend(role, name, extension)
        except UnknownBackendError:
            continue
    return classes


def _share_calc_handlers(plugin_logger):
    """Give `plugin_logger` the handlers and level of viperleed.calc.

    Parameters
    ----------
    plugin_logger : logging.Logger
        The logger that should get the handlers it does not have yet.

    Returns
    -------
    added : list of logging.Handler
        The handlers that were added to `plugin_logger`.
    """
    added = [handler for handler in _CALC_LOGGER.handlers
             if handler not in plugin_logger.handlers]
    for handler in added:
        plugin_logger.addHandler(handler)
    plugin_logger.setLevel(_CALC_LOGGER.getEffectiveLevel())
    return added


def _unknown_backend_message(role, name):
    """Return an error message for an unknown backend for `role`."""
    available = ', '.join(available_backends(role)) or 'none'
    return (f'No {role} backend named {name!r} is available. Available '
            f'{role} backends: {available}. Other backends may be provided '
            'by plugins: see the documentation of ViPErLEED plugins at '
            f'{DOCS_URL}.')
