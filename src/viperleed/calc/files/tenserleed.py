"""Handling of TensErLEED Fortran source code files.

Checks for the presence of the TensErLEED source code in a given path,
deals with versioning, and provides the path to the TensErLEED source
code.
"""

__authors__ = (
    'Alexandra Mia Imre (@alexmiame)',
    'Michele Riva (@michele-riva)',
    'Florian Kraushofer (@fkraushofer)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2024-04-09'
__license__ = 'GPLv3+'

import logging
import os
from pathlib import Path
import zipfile

from viperleed import VIPERLEED_TENSORLEED_ENV
from viperleed.calc.lib.version import Version

logger = logging.getLogger(__name__)

TENSERLEED_FOLDER_NAME = 'TensErLEED'

# TensErLEED Versions
KNOWN_TL_VERSIONS = (
    '1.6.0',
    '1.6.1',
    '1.7.1',
    '1.7.2',
    '1.7.3',
    '1.7.4',
    '1.7.5',
    '1.7.6',
    '2.0.0',
    '2.1.0',
    '2.1.1',
    )

OLD_TL_VERSION_NAMES = {
    '1.6': '1.6.0',
    '1.61': '1.6.1',
    '1.71': '1.7.1',
    '1.72': '1.7.2',
    '1.73': '1.7.3',
    '1.74': '1.7.4',
    '1.75': '1.7.5',
    '1.76': '1.7.6',
    }

CURRENT_TL_VERSION = max([Version(v) for v in KNOWN_TL_VERSIONS])

# Versions whose ADREF2T (lib.tleed) computes wrong top-layer tensors
# (AMP0(N) instead of AMP0(I)). Fixed in v2.1.0.
TL_VERSIONS_WITH_WRONG_TENSORS = (
    '1.7.2',
    '1.7.3',
    '1.7.4',
    '1.7.5',
    '1.7.6',
    '2.0.0',
    )

# First version whose ref-calc and rfactor are built once with the
# Makefile of the TensErLEED tree (no PARAM, no run-time compilation)
FIRST_TL_VERSION_PREBUILT = Version('3.0.0')

VERSION_FILE_NAME = 'version'

_KNOWN_TENSORLEED_TOP_FOLDERS = {
    'viperleed-tensorleed',
    'tensorleed',  # For backwards compatibility
    }

def has_prebuilt_executables(version):
    """Return whether TensErLEED `version` has prebuilt ref-calc and rfactor.

    From FIRST_TL_VERSION_PREBUILT on, ref-calc and rfactor read
    their array sizes from the input rather than from a PARAM file.
    They are compiled once, with the Makefile of the TensErLEED tree,
    instead of at each run.

    Parameters
    ----------
    version : Version or str
        The TensErLEED version, e.g., Rparams.TL_VERSION.

    Returns
    -------
    bool
        True if `version` is FIRST_TL_VERSION_PREBUILT or later.
    """
    return Version(version) >= FIRST_TL_VERSION_PREBUILT


def get_prebuilt_executable(tl_source, name):
    """Return the path to a prebuilt executable of a TensErLEED tree.

    Only for versions for which has_prebuilt_executables is True.
    The executables are expected in the 'bin' folder of the tree.

    Parameters
    ----------
    tl_source : TensErLEEDSource
        The TensErLEED tree.
    name : str
        The name of the executable, e.g., 'ref-calc'. '.exe' is
        appended on Windows.

    Returns
    -------
    Path
        The full path to the executable.

    Raises
    ------
    FileNotFoundError
        If the executable does not exist, i.e., most likely
        the tree was not built, or if it lacks the permission
        to be executed (not checked on Windows).
    """
    if os.name == 'nt':
        name += '.exe'
    executable = tl_source.path / 'bin' / name
    if (not executable.is_file()
            or (os.name != 'nt' and not os.access(executable, os.X_OK))):
        raise FileNotFoundError(
            f'TensErLEED {tl_source.version} at {tl_source.path} has no '
            f'prebuilt {name} that can be executed (expected {executable}). '
            f"Run 'make' in {tl_source.path} to build it."
            )
    return executable


def get_tensorleed_path(tensorleed_path=None):
    """Return the path to the TensErLEED source code.

    Parameters
    ----------
    tensorleed_path : pathlike, optional
        Path to the viperleed-tensorleed source code, by default None.
        If not given, the VIPERLEED_TENSORLEED environment variable
        is used, if defined. As a last resort, the current directory
        is used. In all cases, the path given may be the top-level tree
        containing the tensor-LEED code, its parent, or a first-level
        subfolder.

    Returns
    -------
    Path
        Path to the TensErLEED source code, that is, the directory
        that contains, e.g., potentially multiple TensErLEED sources
        as well as the EEASiSSS source code and compiled binaries.

    Raises
    ------
    ValueError
        If neither the tensorleed_path argument nor the
        VIPERLEED_TENSORLEED environment variable are set.
    FileNotFoundError
        If neither tensorleed_path (or VIPERLEED_TENSORLEED), its
        parent, or any of its children, point to one of the known
        tensor-LEED directory structures.
    """
    if tensorleed_path is not None:
        path_ = Path(tensorleed_path)
        return _verify_tensorleed_path(path_)

    # Check environment variable $VIPERLEED_TENSORLEED
    try:
        path_ = Path(os.environ[VIPERLEED_TENSORLEED_ENV])
    except KeyError:  # Environment variable not set. Try CWD below.
        pass
    else:
        return _verify_tensorleed_path(path_)

    # Last resort: try with the current directory
    try:
        return _verify_tensorleed_path(Path.cwd())
    except ValueError:
        raise ValueError(
            'TensErLEED path not specified.\n'
            'Either pass a path to the TensErLEED source code with the '
            '--tensorleed command-line argument, or set the environment '
            f'variable {VIPERLEED_TENSORLEED_ENV}.'
            ) from None


def _verify_tensorleed_path(path_):
    """Return the path to the tensor-LEED folder, starting from `path_`.

    Parameters
    ----------
    path_ : Path
        Path where the tensor-LEED code is looked up.

    Returns
    -------
    verified_path : Path
        Path to the folder that contains tensor-LEED code. The
        following places are checked: `path_`, its containing
        folder, and all of its direct subfolders. `verified_path`
        is identified as a tensor-LEED containing folder if its
        name is one of the known tensor-LEED repository names
        or if it contains any subfolder or zip file whose name starts with
        'TensErLEED'.

    Raises
    ------
    FileNotFoundError
        If `path_` is not the path to an existing directory,
        or if finding a verified tensor-LEED path failed.
    ValueError
        If the version of the TensErLEED source code can not be determined.
    """
    source = path_.resolve()
    if not source.is_dir():
        raise FileNotFoundError(f'Tensor-LEED directory {path_} not found.')

    # Collect various potential source-code places: the given path_,
    # its containing folder, and all of the path_'s direct subfolders
    potential_sources = (
        source,
        source.parent,
        *(d for d in source.iterdir() if d.is_dir())
        )

    # First look for an exact name match with
    # the known top-level tensor-LEED folders
    try:
        source_by_name = next(d for d in potential_sources
                              if d.name in _KNOWN_TENSORLEED_TOP_FOLDERS)
    except StopIteration:  # Not a known folder name
        pass
    else:
        if source_by_name != source:
            logger.warning(
                f'{source_by_name.name!r} directory found in '
                f'{source_by_name.parent}. Using {source_by_name} '
                f'instead of {source}.'
                )
        return source_by_name

    # Not found by name. Try to find if one contains a
    # TensErLEED directory instead. In principle here we
    # could use Rparams.get_tenserleed_directory() but we
    # do not care about versions and globbing is enough.
    try:
        with_tenserleed = next(
            d for d in potential_sources
            if any(d.glob(f'{TENSERLEED_FOLDER_NAME}*'))
            )
    except StopIteration:
        raise FileNotFoundError('Could not find a known tensor-LEED '
                                f'source directory at {source}.') from None
    if with_tenserleed != source:
        logger.warning(
            f'TensErLEED code found in {with_tenserleed}. '
            f'Using the latter instead of {source}.'
            )
    return with_tenserleed


class TensErLEEDSource:

    def __init__(self, path):
        self.path = Path(path).resolve()
        # Check that the path is a directory or a zip file
        if self.path.is_dir():
            self.is_zipped = False
        elif self.path.is_file() and self.path.suffix == '.zip':
            self.is_zipped = True
        else:
            raise FileNotFoundError(
                f'TensErLEED path {self.path} is not a directory or a zip file')
        # make sure we can determine a version
        try:
            self.version = self._detect_version()
        except ValueError:
            msg = ("Unable to detect Version for TensErLEED source at "
                   f"{self.path}.")
            logger.error(msg)
            raise ValueError(msg)
        if self.is_zipped:
            # we don't support zipped source code yet (Issue #34).
            raise NotImplementedError(
                f"Please unzip {self.path} before using it.")

    def _detect_version(self):
        """Return the version of the TensErLEED source code.

        Returns
        -------
        Version
            Version of the TensErLEED source code.
        """
        # check if "-v" is in the name
        if '-v' in self.path.name:
            version_str = self.path.name.split('-v')[-1]
            version_str = version_str.replace('.zip','')
            version_str = OLD_TL_VERSION_NAMES.get(version_str, version_str)
            return Version(version_str)
        elif (self.path / VERSION_FILE_NAME).is_file():
            return version_from_version_file(self.path / VERSION_FILE_NAME)
        else:
            raise ValueError(f"TensErLEED source at {self.path} is missing"
                             "a version identifier.")


def version_from_version_file(path):
    """Return the version of the TensErLEED source code from a version file."""
    # if passed a dir, try to find the version file
    if path.is_dir():
        version_file = path / VERSION_FILE_NAME
        if not version_file.is_file():
            raise FileNotFoundError(f'No valid version file found in {path}.')
    else:
        version_file = path
    version_str = version_file.read_text().strip()
    return Version(version_str.replace('v', ''))


def get_tenserleed_sources(path):
    path = Path(path)
    sources = []
    for directory in path.glob(f'*{TENSERLEED_FOLDER_NAME}*'):
        sources.append(TensErLEEDSource(directory))
    if not sources:
        raise FileNotFoundError('No TensErLEED source directories found in '
                                f'{path}.')
    return sources
