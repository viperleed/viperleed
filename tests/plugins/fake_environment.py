"""Fake installed plugins for the tests that discover extensions.

A fake environment is a temporary folder, prepended to sys.path, that
contains fake installed distributions (a <name>-<version>.dist-info
folder with METADATA and entry_points.txt) and fake plugin modules
and packages. Discovery finds only the fake distributions, and,
optionally, the real built-in extensions: all other distributions that
are installed, i.e., any real plugin, are hidden.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-11'
__license__ = 'GPLv3+'

import importlib
from pathlib import Path
import shutil
import sys

from viperleed.plugins import _registry
from viperleed.plugins import api as plugins_api

BASE_MODULE = (
    'class Base:\n'
    '    pass\n'
    )
MODULE_PREFIX = 'fake_viperleed_plugin_'

_FAKE_MARKER = 'VIPERLEED_TEST_FAKE'  # A file in each fake dist-info


def fake_environment(path, monkeypatch, *, keep_builtin=False):
    """Yield a FakeEnvironment in `path`, then clean up.

    Use it in a fixture with ``yield from``.

    Parameters
    ----------
    path : Path
        The (empty, temporary) folder of the environment.
    monkeypatch : MonkeyPatch
        The fixture of the test, used for undoing changes.
    keep_builtin : bool, optional
        Whether the built-in extensions of the real viperleed are
        discovered. If False, a fake 'viperleed' distribution without
        extensions hides the real one. Default is False.

    Yields
    ------
    env : FakeEnvironment
        The environment. Third-party plugins are enabled.
    """
    real_entry_points = _registry.entry_points

    def _is_visible(entry_point):
        dist = entry_point.dist
        if dist is None:
            return False
        if dist.read_text(_FAKE_MARKER) is not None:
            return True
        info = plugins_api.DistributionInfo.from_distribution(dist)
        return keep_builtin and info.is_builtin

    def _fake_entry_points(**kwargs):
        return [ep for ep in real_entry_points(**kwargs) if _is_visible(ep)]

    monkeypatch.setattr(_registry, 'entry_points', _fake_entry_points)
    monkeypatch.syspath_prepend(str(path))
    plugins_api.set_third_party_enabled(True)
    plugins_api.clear_cache()
    env = FakeEnvironment(path)
    if not keep_builtin:
        env.add_distribution('viperleed', {}, version='0.0.0')
    yield env
    plugins_api.set_third_party_enabled(True)
    plugins_api.clear_cache()
    for module in [m for m in sys.modules if m.startswith(MODULE_PREFIX)]:
        del sys.modules[module]
    importlib.invalidate_caches()


class FakeEnvironment:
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
        (dist_info / _FAKE_MARKER).touch()
        eps = (f'{key} = {value}' for key, value in entry_points.items())
        (dist_info / 'entry_points.txt').write_text(
            f'[{plugins_api.GROUP}]\n' + '\n'.join(eps) + '\n',
            encoding='utf-8',
            )
        importlib.invalidate_caches()
        if clear_cache:
            plugins_api.clear_cache()

    def add_module(self, name, source=BASE_MODULE):
        """Write a fake plugin module and return its importable name."""
        module = MODULE_PREFIX + name
        (self.path / f'{module}.py').write_text(source, encoding='utf-8')
        self._invalidate()
        return module

    def add_package(self, name, files):
        """Write a fake plugin package and return its importable name.

        Parameters
        ----------
        name : str
            The name of the package, without MODULE_PREFIX.
        files : dict
            Keys are paths relative to the package folder. Values are
            either the source of a module (a str) or the Path of a file
            to copy. The package always gets an empty __init__.py.

        Returns
        -------
        package : str
            The importable name of the package.
        """
        package = MODULE_PREFIX + name
        folder = self.path / package
        folder.mkdir()
        (folder / '__init__.py').touch()
        for relative_path, contents in files.items():
            file = folder / relative_path
            file.parent.mkdir(parents=True, exist_ok=True)
            if isinstance(contents, Path):
                shutil.copy(contents, file)
            else:
                file.write_text(contents, encoding='utf-8')
        self._invalidate()
        return package

    @staticmethod
    def _invalidate():
        """Make the changes visible to importlib and to plugins."""
        importlib.invalidate_caches()
        plugins_api.clear_cache()
