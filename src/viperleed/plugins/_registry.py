"""Module _registry of viperleed.plugins.

Discovery of extensions to ViPErLEED, and its state in the current
process: the extensions found, those skipped, and whether
external plugins are enabled. This module is private: the plugin
API is module api of this package, which makes available the public
classes and constants defined here.

Module api imports from this module, never the other way round: do
not import api here, to prevent cyclic imports.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from collections import defaultdict
from dataclasses import dataclass
from dataclasses import field
import inspect
import logging
from operator import attrgetter
import re
import sys

if sys.version_info < (3, 10):
    # importlib.metadata of Python 3.8 and 3.9 has neither the group
    # keyword of entry_points nor the EntryPoint.dist attribute. The
    # backport also covers Python 3.7, which has no importlib.metadata.
    from importlib_metadata import entry_points
else:
    from importlib.metadata import entry_points


# The extension points, i.e., the key prefixes, used by this version
# of ViPErLEED. Code that uses extensions refers to these constants
# rather than repeating the strings.
CALC_BACKEND = 'calc.backend'
CALC_PARAMETERS = 'calc.parameters'
GUI_WINDOW = 'gui.window'

# All the known extension points. Keys with other prefixes are
# accepted, as plugins may target a newer ViPErLEED, but are logged.
EXTENSION_POINTS = (
    CALC_BACKEND,
    CALC_PARAMETERS,
    GUI_WINDOW,
    )

# The only entry-point group in which ViPErLEED looks for extensions
GROUP = 'viperleed.plugins'

LOGGER = logging.getLogger(__name__)

# The exceptions that ViPErLEED catches when it runs code of plugins
# (e.g., importing or instantiating their objects). Plugin code may
# raise anything, even SystemExit (e.g., via sys.exit or argparse).
# A plugin should never take the whole of ViPErLEED down with it.
# KeyboardInterrupt still propagates: users must be able to
# interrupt hanging plugin code.
PLUGIN_CODE_EXCEPTIONS = (Exception, SystemExit)

_CORE_DISTRIBUTION = 'viperleed'
# Labels of Project-URL metadata that point to the documentation of a
# distribution, normalized (see DistributionInfo.find_url). They are
# the 'documentation' well-known labels of the Python packaging
# specification "Well-known Project URLs in Metadata".
_DOCUMENTATION_URL_LABELS = (
    'docs',
    'documentation',
    )
# Keys keep their case: they are the names of entry points, which
# are case sensitive, and are reported as the plugin wrote them.
# Keys differing only in case clash, though (see _Registry), as
# names may be compared case-insensitively where they are used.
_KEY_PATTERN = re.compile(r'[\w-]+(\.[\w-]+)+')


class PluginLoadError(Exception):
    """An extension could not be loaded."""

    def __init__(self, message, reason=''):
        """Initialize the exception.

        Parameters
        ----------
        message : str
            The full message, naming the extension and the reason.
        reason : str, optional
            Only why the extension could not be loaded. If not given,
            `message` is used. Default is an empty string.
        """
        super().__init__(message)
        self.reason = reason or message


@dataclass(frozen=True)
class DistributionInfo:
    """Information about the distribution that provides extensions.

    All information is read from the metadata of the installed
    distribution: getting it does not import any plugin code.

    Attributes
    ----------
    name : str
        The name of the distribution, e.g., 'viperleed-jax'.
    version : str
        The version of the distribution installed.
    summary : str
        The one-line description of the distribution. May be empty.
    authors : str
        Authors (and their e-mail addresses), comma-separated.
        May be empty.
    urls : dict
        The URLs of the distribution, keyed by their label (e.g.,
        'Homepage', 'Issues'). May be empty. See also find_url.
    """

    name: str
    version: str
    summary: str = ''
    authors: str = ''
    urls: dict = field(default_factory=dict, compare=False, hash=False)

    @property
    def documentation_url(self):
        """Return the URL of the documentation, or an empty string.

        It is the first of the URLs labelled 'Documentation' or 'Docs',
        ignoring case, punctuation, and white space (see find_url).
        """
        return self.find_url(*_DOCUMENTATION_URL_LABELS)

    @property
    def is_core(self):
        """Return whether this is the viperleed distribution itself."""
        return _normalize(self.name) == _CORE_DISTRIBUTION

    def __str__(self):
        """Return a string with name and version."""
        return f'{self.name} {self.version}'

    @classmethod
    def from_distribution(cls, dist):
        """Return a DistributionInfo from an importlib Distribution."""
        if dist is None:
            return cls(name='<unknown distribution>', version='')
        metadata = dist.metadata
        authors = (metadata.get(tag) for tag in ('Author', 'Author-email'))
        urls = {}
        home_page = metadata.get('Home-page')
        if home_page:
            urls['Homepage'] = home_page
        for label_and_url in metadata.get_all('Project-URL') or ():
            label, _, url = label_and_url.partition(',')
            urls[label.strip()] = url.strip()
        return cls(name=metadata.get('Name') or '<unnamed distribution>',
                   version=metadata.get('Version') or '',
                   summary=metadata.get('Summary') or '',
                   authors=', '.join(a for a in authors if a),
                   urls=urls)

    def find_url(self, label, *more_labels):
        """Return the first URL that has one of the labels given.

        Labels of URLs are free text. They are compared after removing
        all characters that are not letters or digits, and converting
        to lowercase. For example, 'Bug Tracker', 'bug-tracker', and
        'BugTracker' all become 'bugtracker'. For ASCII labels, this is
        the normalization of the Python packaging specification
        "Well-known Project URLs in Metadata".

        Parameters
        ----------
        label, *more_labels : str
            The normalized labels that the URL wanted may have. The
            order in which they are given does not matter: none has
            priority over the others.

        Returns
        -------
        url : str
            The first of self.urls, in the order of the metadata, whose
            normalized label is `label` or one of `more_labels`. An
            empty string if there is none.
        """
        labels = {label, *more_labels}
        for url_label, url in self.urls.items():
            if _normalize_url_label(url_label) in labels:
                return url
        return ''


class Extension:
    """A lazy handle to an extension registered as an entry point.

    Creating, or getting information from, an Extension does not
    import the code of its target. The target is imported only by
    the load method.
    """

    def __init__(self, entry_point):
        """Initialize a handle to `entry_point`."""
        self._entry_point = entry_point
        self._distribution = None
        self._target = None
        self._loaded = False

    @property
    def distribution(self):
        """Return a DistributionInfo for the provider of this one."""
        if self._distribution is None:
            self._distribution = DistributionInfo.from_distribution(
                getattr(self._entry_point, 'dist', None)
                )
        return self._distribution

    @property
    def entry_point(self):
        """Return the importlib EntryPoint of this extension."""
        return self._entry_point

    @property
    def extension_point(self):
        """Return the key of this extension without its name.

        Returns
        -------
        extension_point : str
            For example, 'calc.backend.search' for an extension with
            key 'calc.backend.search.viperleed-jax'.
        """
        return self.key.rpartition('.')[0]

    @property
    def is_core(self):
        """Return whether this extension comes from a core plugin."""
        return self.distribution.is_core

    @property
    def key(self):
        """Return the full dotted key of this extension."""
        return self._entry_point.name

    @property
    def name(self):
        """Return the last part of the key of this extension."""
        return self.key.rpartition('.')[2]

    @property
    def value(self):
        """Return the target, as a 'module:attribute' string."""
        return self._entry_point.value

    def __repr__(self):
        """Return a representation of this extension."""
        return (f'{type(self).__name__}({self.key!r} = {self.value!r}, '
                f'from {self.distribution})')

    def load(self, base=None):
        """Import and return the target of this extension.

        Parameters
        ----------
        base : type, optional
            If given, the target must be a subclass of `base`.
            Default is None.

        Returns
        -------
        target : object
            The object referenced by the entry point.

        Raises
        ------
        PluginLoadError
            If the target cannot be imported for any reason, or if
            it is not a subclass of `base`. The message names the
            distribution, its version, the key, and the reason.
        """
        if not self._loaded:
            # Log before importing: if the import hangs, the last
            # message says which extension it is
            LOGGER.debug(f'Loading extension {self.key!r} ({self.value}) '
                         f'from {self.distribution}')
            try:
                self._target = self._entry_point.load()
            # Importing plugin code may raise anything
            except PLUGIN_CODE_EXCEPTIONS as exc:
                self._raise_load_error(f'{type(exc).__name__}: {exc}', exc)
            self._loaded = True
        target = self._target
        if base is not None and not _is_subclass(target, base):
            self._raise_load_error(f'{target!r} is not a subclass '
                                   f'of {base.__qualname__}.')
        return target

    def _raise_load_error(self, reason, cause=None):
        """Raise PluginLoadError for this extension, giving `reason`."""
        raise PluginLoadError(
            f'Cannot load extension {self.key!r} ({self.value}) '
            f'from {self.distribution}. {reason}',
            reason=reason,
            ) from cause


@dataclass(frozen=True)
class SkippedExtension:
    """An extension that was found, but cannot be used.

    Attributes
    ----------
    extension : Extension
        The extension skipped. Its target is not loaded.
    reason : str
        Why the extension was skipped.
    """

    extension: Extension
    reason: str


def _is_subclass(obj, base):
    """Return whether `obj` is a class and a subclass of `base`."""
    return inspect.isclass(obj) and issubclass(obj, base)


def _normalize(dist_name):
    """Return a normalized version of `dist_name` as per PEP 503."""
    return re.sub(r'[-_.]+', '-', dist_name).lower()


def _normalize_url_label(label):
    """Return `label` in lowercase, with only letters and digits."""
    return ''.join(c for c in label.lower() if c.isalnum())


def _skipped_sort_key(skipped):
    """Return a key for sorting SkippedExtension objects."""
    extension = skipped.extension
    return extension.key, _normalize(extension.distribution.name)


class _Registry:
    """The extensions of the current process, and their discovery."""

    def __init__(self):
        """Initialize an empty registry with external plugins on."""
        self.extensions = None
        self.skipped = None
        self.external_plugins_enabled = True

    def get_extensions(self):
        """Return a sorted {key: Extension} dict of valid extensions."""
        if self.extensions is None or self.skipped is None:
            self.extensions, skipped = self._discover()
            self.skipped = sorted(skipped, key=_skipped_sort_key)
        return self.extensions

    def get_skipped(self):
        """Return a list of SkippedExtension sorted by key."""
        self.get_extensions()
        return self.skipped

    def _discover(self):
        """Return the extensions found.

        Returns
        -------
        extensions : dict
            Keys are the keys of the valid extensions, values the
            corresponding Extension objects. Sorted by key.
        skipped : list
            SkippedExtension objects for the extensions found that
            cannot be used.
        """
        candidates = defaultdict(list)  # Keys that differ only in case
        skipped = []
        for entry_point in entry_points(group=GROUP):
            extension = Extension(entry_point)
            if not self.external_plugins_enabled and not extension.is_core:
                skipped.append(SkippedExtension(
                    extension,
                    'external plugins are disabled'
                    ))
                continue
            if not _KEY_PATTERN.fullmatch(extension.key):
                LOGGER.warning(
                    f'Skipping extension {extension.key!r} from '
                    f'{extension.distribution}: invalid key. Keys must be '
                    'of the form <component>.<extension point>.<name>.'
                    )
                skipped.append(SkippedExtension(extension, 'invalid key'))
                continue
            candidates[extension.key.casefold()].append(extension)
        extensions = {}
        for _, clashing in sorted(candidates.items()):
            extension, skipped_here = self._resolve_clash(clashing)
            skipped.extend(skipped_here)
            if not extension:
                continue
            key = extension.key
            if not any(key.startswith(f'{point}.')
                       for point in EXTENSION_POINTS):
                LOGGER.debug(f'Extension {key!r} from '
                             f'{extension.distribution} is for an unknown '
                             'extension point. It may be used by a newer '
                             'version of ViPErLEED or by another plugin.')
            extensions[key] = extension
        return dict(sorted(extensions.items())), skipped

    @staticmethod
    def _resolve_clash(extensions):
        """Return the one extension to be used, and the skipped ones.

        Parameters
        ----------
        extensions : list of Extension
            All the extensions whose keys are equal, ignoring case.

        Returns
        -------
        extension : Extension or None
            The extension of a core plugin, if there is one,
            otherwise the only one of an external plugin. None if
            there are more, from different external plugins
            or with keys that differ in case.
        skipped : list
            SkippedExtension objects for all the other extensions.
        """
        cores = sorted((e for e in extensions if e.is_core),
                       key=attrgetter('key'))
        external = [e for e in extensions if not e.is_core]
        if cores:
            # other_cores is empty: the keys of core plugins are unique,
            # ignoring case, as test_core_keys_unique makes sure
            core, *other_cores = cores
            skipped = [
                SkippedExtension(e,
                                 f'clashes with {core.key!r} of a core plugin')
                for e in (*other_cores, *external)
                ]
            for extension in external:
                same_key = (
                    'this key' if extension.key == core.key
                    else f'a key differing only in case ({core.key!r})'
                    )
                LOGGER.warning(
                    f'Skipping extension {extension.key!r} from '
                    f'{extension.distribution}: {same_key} is used by a '
                    'core plugin.'
                    )
            return core, skipped
        providers = {_normalize(e.distribution.name): str(e.distribution)
                     for e in external}
        # Sorted: the order in which plugins are found depends on the
        # order in which the file system lists directories
        provided_by = ', '.join(providers[name] for name in sorted(providers))
        keys = sorted({e.key for e in external})
        if len(keys) > 1:
            clashing = ', '.join(repr(k) for k in keys)
            reason = f'keys differ only in case: {clashing}'
            LOGGER.warning(
                f'Skipping extensions {clashing} from {provided_by}: their '
                'keys differ only in case. Keys must be unique, ignoring '
                'case.'
                )
            return None, [SkippedExtension(e, reason) for e in external]
        if len(providers) > 1:
            reason = f'provided by more than one plugin: {provided_by}'
            LOGGER.warning(
                f'Skipping extension {keys[0]!r}: it is provided by more '
                f'than one plugin ({provided_by}). Uninstall all but one of '
                'them to use it.'
                )
            return None, [SkippedExtension(e, reason) for e in external]
        return external[0], []


_REGISTRY = _Registry()
