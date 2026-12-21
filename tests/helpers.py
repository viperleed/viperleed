"""Module helpers of viperleed.tests.

Contains some useful general definitions that can be used when creating
or running tests.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-02-28'
__license__ = 'GPLv3+'

from contextlib import contextmanager
import copy
from dataclasses import dataclass, fields
import functools
import importlib
import inspect
import itertools
from pathlib import Path
import random
import shutil
import sys

import fortranformat as ff
import pytest
from pytest_cases import case as case_decorator
from pytest_cases import fixture
from pytest_cases.case_funcs import CASE_FIELD
from pytest_cases.case_funcs import get_case_tags
from pytest_cases.case_funcs import is_case_class
from pytest_cases.case_funcs import is_case_function
from pytest_cases.filters import CaseFilter

from viperleed.calc.files import tenserleed
from viperleed.calc.lib.leedbase import HARTREE_TO_EV
from viperleed.calc.lib.leedbase import HARTREE_TO_EV_V16
from viperleed.calc.lib.version import Version
from viperleed.plugins import api as plugins_api


# Think about a decorator for injecting fixtures.
# Some ideas at
# https://github.com/pytest-dev/pytest/issues/2424
# https://github.com/pytest-dev/pytest/issues/6322
# https://github.com/nteract/testbook/issues/4


# The folder of package tests, and the root of the repository, which
# contains it. The repository root is therefore also the folder from
# which package tests can be imported (e.g., via PYTHONPATH).
TESTS_ROOT = Path(__file__).resolve().parent
REPO_ROOT = TESTS_ROOT.parent
TEST_DATA = TESTS_ROOT / '_test_data'
POSCAR_PATH = TEST_DATA / 'POSCARs'
# Seed for the random choice of atoms that carry mixed elements in
# psgen. Some draws give eeasisss inputs that make it crash (SIGSEGV),
# seen with poscar_lsmo_001_rt2. This seed gives a working input.
PSGEN_SEED = 0

# ##############################   EXCEPTIONS   ###############################

class CustomTestException(BaseException):
    """A custom exception for checking try...except blocks."""


# ##############################   DECORATORS   ###############################

def fixture_factory(*args, **fixture_kwargs):                                   # TODO: does not work for a callable with arguments
    """Return a decorator for fixtures, turning functions into factories.

    Decorating a function with this decorator will turn its body
    into a fixture factory. This means that the decorated functions
    can then be used in tests like so:

    @fixture_factory       # or @fixture(scope=..., name=...)
    def fixture(arguments):
        # ... do stuff ...
        return values

    def test(fixture):
        return_value = fixture(arguments)

    Parameters
    ----------
    *args : object
        Positional arguments. Only one positional argument is
        acceptable, i.e., the function to be turned into a
        fixture factory. If a single argument is given, there
        must be no fixture_kwargs.
    **fixture_kwargs : object
        The keyword arguments to give to pytest.fixture.
        The default is scope='session'.

    Returns
    -------
    decorator
    """

    def _fixture_wrapper(func):
        # We need an extra layer of wrapping because pytest will call
        # the fixture and pass its return value(s) to tests using it:
        # The one that will be called by pytest is _fixture.
        fixture_kwargs.setdefault('scope', 'session')
        fixture_kwargs.setdefault('name', f'make_{func.__name__}')

        @fixture(**fixture_kwargs)
        @functools.wraps(func)
        def _fixture(*__args, **__kwargs):
            def _factory(*func_args, **func_kwargs):
                return func(*func_args, **func_kwargs)
            return _factory
        return _fixture

    if len(args) > 1:
        raise ValueError
    if len(args) == 1 and (fixture_kwargs or not callable(args[0])):
        raise ValueError
    if len(args) == 1:
        # Decorated as @fixture_factory
        return _fixture_wrapper(args[0])
    # Decorated as @fixture_factory(**kwargs)
    return _fixture_wrapper


def with_case_tags(*tags):
    """Attach `tags` to all cases defined in the decorated class."""
    def _decorator(cls):
        if is_case_function(cls):
            raise ValueError(
                'Cannot use with_case_tags on a case '
                'function. Use the @case decorator instead'
                )
        if not is_case_class(cls):
            raise ValueError('with_case_tags can only be applied to classes '
                             'defining a collection of cases')
        for case_name in dir(cls):
            case_ = getattr(cls, case_name)
            if not is_case_function(case_):  # Not a case
                continue
            try:
                case_info = getattr(case_, CASE_FIELD)
            except AttributeError:
                # Not explicitly decorated with @case. Do so now.
                case_ = case_decorator(case_)
                case_info = getattr(case_, CASE_FIELD)
            tags_to_add = tuple(t for t in tags if t not in case_info.tags)
            case_info.add_tags(tags_to_add)
        return cls
    return _decorator


# ##############################   FUNCTIONS   ################################

def duplicate_all(*sequence):
    """Return a deepcopy of all arguments passed."""
    return [copy.deepcopy(item) for item in sequence]


def inject_fixture(factory, *args, **kwargs):
    """Inject the return of factory in the caller's namespace.

    Parameters
    ----------
    factory : callable
        Should return a string and a fixture. The former
        is used as the name of the fixture to be injected
    *args : object
        Positional arguments for fixture_factory
    **kwargs : object
        Keyword arguments for fixture_factory

    Returns
    -------
    name : str
        The named of the injected fixture
    fixture : pytest.fixture
        The injected fixture
    """
    caller_globals = inspect.stack()[1][0].f_globals
    name, fixture_func = factory(*args, **kwargs)
    caller_globals[name] = fixture_func
    return name, fixture_func


def filesystem_from_dict(as_dict, root):
    """Create files and directories from a dictionary version of a tree.

    Parameters
    ----------
    as_dict : dict
        A dictionary representation of a file-system tree. Directories
        are dictionaries, whose keys are (relative) paths. File
        contents are dictionary values: they may be strings or
        None. In the latter case empty files are created.
    root : Path
        The path to the real file-system root directory where `as_dict`
        contents should be created.

    Returns
    -------
    created : set of Path
        Paths to all files/folders created.
    """
    created = set()
    for entry, contents in as_dict.items():
        path = root / entry
        created.add(path)
        # Directory:
        if isinstance(contents, dict):
            path.mkdir(parents=True, exist_ok=True)
            sub_paths = filesystem_from_dict(contents, path)
            created.update(sub_paths)
            continue
        # File:
        if contents is None:
            path.touch()
        else:
            path.write_text(contents, encoding='utf-8')
    return created


def filesystem_to_dict(root, skip=None):
    """Return a dictionary of the contents of the `root` directory.

    Parameters
    ----------
    root : Path
        The path to the file-system directory to be converted.
    skip : Sequence or None, optional
        Names of files/folders to be excluded from the collection.

    Returns
    -------
    contents : dict
        Keys are names (as strings) of the (relative) paths to the
        contents of `root`, values are dictionaries for folders,
        and strings containing the contents for files.
    """
    contents = {}
    for path in root.iterdir():
        if skip and path.name in skip:
            continue
        if path.is_file():
            try:
                file_contents = path.read_text(encoding='utf-8')
            except UnicodeDecodeError:  # A binary file
                file_contents = f'{path.name} is a binary file'
            contents[path.name] = file_contents
        elif path.is_dir():
            contents[path.name] = filesystem_to_dict(path, skip=skip)
    return contents


def flat_fixture(func, **fixture_args):                                         # TODO: better name. Parameters must be fixtures or @parametrize'd
    """Turn a function into a fixture with fixture_args.

    For use without decoration, like so:
    >>> fixture_from_func = flat_fixture(func, name='some_name')

    Parameters
    ----------
    func : function or method
        The function to be turned into a fixture. May be a bound
        method, e.g., a method of a case-class instance.
    **fixture_args : object
        Argument to pass to the @fixture decorator.

    Returns
    -------
    fixture
    """
    if inspect.ismethod(func):
        func = _wrap_method(func)
    _decorator = fixture(**fixture_args)
    return _decorator(func)


def _wrap_method(method):
    """Return a plain function that calls a bound `method`."""
    # pytest-cases removes the pytestmark attribute of a fixture
    # function on pytest >= 8. This is impossible on a bound method.
    # functools.wraps shares the pytestmark list of the method with
    # the wrapper. This is safe: pytest-cases only deletes the
    # attribute of the wrapper, so the method keeps its marks.
    @functools.wraps(method)
    def _wrapper(*args, **kwargs):
        return method(*args, **kwargs)
    return _wrapper


def fail_if_tl_version_missing(source, version):
    """Fail the current test/fixture if `source` lacks TL `version`.

    The tests that call this are in the 'tensorleed' tier, where a
    missing TensErLEED version is an error rather than a reason to skip.

    Parameters
    ----------
    source : path-like
        Folder with TensErLEED sources (e.g., $VIPERLEED_TENSORLEED).
    version : Version or str
        The TensErLEED version that is needed.

    Raises
    ------
    Failed
        If `version` is not among the TensErLEED sources in `source`.
    Exception
        Any error from looking up the TensErLEED sources in `source`
        (e.g., an entry without a version).
    """
    version = Version(str(version))
    available = [s.version
                 for s in tenserleed.get_tenserleed_sources(source)]
    if version not in available:
        pytest.fail(f'TensErLEED v{version} is not available in {source}. '
                    'Set VIPERLEED_TENSORLEED to a folder that contains it.')


# ######################   CONTEXT MANAGERS   #########################

@contextmanager
def not_raises(exc):
    """Fail a test if a specific exception is raised."""
    # Exclude this function when reporting the exception trace
    __tracebackhide__ = True  # pylint: disable=unused-variable
    try:
        yield
    except exc:
        pytest.fail(f'DID RAISE {exc.__name__}')


@contextmanager
def private_random(module, seed):
    """Temporarily make `module` draw from its own, seeded, generator.

    The attribute `random` of `module` (i.e., the `random` module it
    imported) is replaced by a random.Random instance. The state of the
    global generator, as well as that of any other module, is neither
    used nor changed.

    Parameters
    ----------
    module : module
        The module whose draws from `random` are to be seeded.
    seed : int
        The seed of the private generator.

    Yields
    ------
    rng : random.Random
        The private generator.
    """
    # S311: not for cryptography; only makes a test reproducible
    rng = random.Random(seed)  # noqa: S311
    with pytest.MonkeyPatch.context() as patcher:
        patcher.setattr(module, 'random', rng)
        yield rng


@contextmanager
def make_obj_raise(obj_or_dotted_name, exc, attr=None):
    """Temporarily make obj_or_dotted_name.attr raise exc.

    This is a wrapper around the pytest.monkeypatch fixture used
    as a context.

    Parameters
    ----------
    obj_or_dotted_name : object or str
        The object whose attribute should be set. May also be
        the dotted name of a module[.submodules][.class].attribute.
    exc : BaseException
        The exception to be raised.
    attr : str, optional
        The name of the attribute to be modified. May be omitted if
        a full dotted name is given as the first argument.

    Yields
    ------
    patch : fixture
        The pytest monkeypatch context.
    """
    # Exclude this function when reporting the exception trace
    __tracebackhide__ = True  # pylint: disable=unused-variable
    if inspect.ismodule(obj_or_dotted_name):
        obj_name = obj_or_dotted_name.__name__
    elif isinstance(obj_or_dotted_name, str):  # Likely a dotted name
        obj_name = obj_or_dotted_name
    elif inspect.isclass(obj_or_dotted_name):
        obj_name = obj_or_dotted_name.__name__
    else:
        obj_name = type(obj_or_dotted_name).__name__

    _err = ('When using the one-argument form, the argument must be a string '
            'corresponding to the dotted name of the attribute to set.')
    if attr is None and not isinstance(obj_or_dotted_name, str):
        raise TypeError(_err)
    if attr is not None and not isinstance(attr, str):
        raise TypeError('attribute name to be patched must be a string')
    # pylint: disable-next=magic-value-comparison  # OK for the dot
    if isinstance(obj_or_dotted_name, str) and not '.' in obj_or_dotted_name:
        raise ValueError(_err)
    if not issubclass(exc, BaseException):
        raise TypeError('exc must be a BaseException subclass')

    def _replaced(*args, **kwargs):
        patched = f'Replaced {obj_name}'
        if attr is not None:
            patched += f'.{attr}'
        raise exc(f'{patched} was called with args={args}, kwargs={kwargs}')

    monkeypatch = pytest.MonkeyPatch
    with monkeypatch.context() as patch:
        if attr is None:
            patch.setattr(obj_or_dotted_name, _replaced)
        else:
            patch.setattr(obj_or_dotted_name, attr, _replaced)
        yield patch


@contextmanager
def raises_exception(obj_or_dotted_name, exc, attr=None):
    """Make obj_or_dotted_name.attr raise exc, and ensure code raises it.

    This context manager is commonly used to test that a certain
    piece of code correctly catches specific exceptions.

    Parameters
    ----------
    obj_or_dotted_name : object or str
        The object whose attribute should be set. May also be
        the dotted name of a module[.submodules][.class].attribute.
    exc : BaseException
        The exception to be raised.
    attr : str, optional
        The name of the attribute to be modified. May be omitted if
        a full dotted name is given as the first argument.

    Yields
    ------
    patch : fixture
        The pytest monkeypatch context.
    raises : fixture
        The pytest.raises context.
    """
    # Exclude this function when reporting the exception trace
    __tracebackhide__ = True  # pylint: disable=unused-variable
    obj = obj_or_dotted_name  # Just to have 'with' fit one line
    with make_obj_raise(obj, exc, attr) as patch, pytest.raises(exc) as raises:
        yield patch, raises


@contextmanager
def raises_test_exception(obj_or_dotted_name, attr=None):
    """Temporarily make obj.attr raise CustomTestException.

    This context manager is commonly used to test that a certain
    piece of code does not use catch-all try...except blocks in
    either try...except or try...except Exception forms.

    Parameters
    ----------
    obj_or_dotted_name : object or str
        The object whose attribute should be set. May also be
        the dotted name of a module[.submodules][.class].attribute.
    attr : str, optional
        The name of the attribute to be modified. May be omitted if
        a full dotted name is given as the first argument.

    Yields
    ------
    patch : fixture
        The pytest monkeypatch context.
    raises : fixture
        The pytest.raises context.
    """
    # Exclude this function when reporting the exception trace
    __tracebackhide__ = True  # pylint: disable=unused-variable
    exc = CustomTestException
    with raises_exception(obj_or_dotted_name, exc, attr) as context:
        yield context


# ###########################   FILTERS   #############################

def exclude_tags(*tags):
    """Return a filter that excludes cases with given tags."""
    def _filter(case):
        """Return False if case has any of the tags."""
        case_tags = get_case_tags(case)
        return not any(tag in case_tags for tag in tags)
    return CaseFilter(_filter)


def has_any_tag(*tags):
    """Return a filter selecting cases with at least one of these tags."""
    def _filter(case):
        case_tags = set(get_case_tags(case))
        return any(t in case_tags for t in tags)

    if not tags:
        raise ValueError('Must select at least one tag')
    return CaseFilter(_filter)


# ###########################   DRAWS   ###############################

def check_draws(draws, check):
    """Call check for each draw; fail if any of them fails.

    All draws are checked, even after a failure, so that a single
    test reports every draw that fails.

    Parameters
    ----------
    draws : Sequence
        The draws to be checked, as given by the `draws` fixture.
        Each one has `index` and `seed` attributes.
    check : callable
        Called with a single draw. Should raise AssertionError if
        the draw does not pass. Any other exception (including
        pytest skip/xfail outcomes) is not caught.

    Raises
    ------
    AssertionError
        If `check` raised AssertionError for at least one draw. The
        message gives the number of failing draws, and the index,
        seed, and first line of the message of each failure.
    """
    failures = []
    for draw in draws:
        try:
            check(draw)
        except AssertionError as exc:
            lines = str(exc).strip().splitlines()
            failures.append((draw, lines[0] if lines else ''))
    if not failures:
        return
    report = '\n'.join(
        f'  draw {draw.index} (seed {draw.seed}): {message}'
        for draw, message in failures
        )
    raise AssertionError(
        f'{len(failures)} of {len(draws)} draws failed:\n{report}'
        )


# ###########################   CLASSES   #############################

@dataclass
class InfoBase:
    """Base class for all test-information classes."""

    def __iter__(self):
        """Yield values of the fields of this InfoBase."""
        for field_ in fields(self):
            yield getattr(self, field_.name)

    def __repr__(self):
        """Return a string representation of this InfoBase."""
        non_empty = []
        for field_ in fields(self):
            value = getattr(self, field_.name)
            if value is None:
                continue
            if (not isinstance(value, bool)
                    and not isinstance(value, InfoBase) and not value):
                continue
            if isinstance(value, InfoBase) and value.empty():
                continue
            non_empty.append((field_.name, value))
        return (f'{self.__class__.__name__}('
                + ', '.join(f'{n}={v}' for n, v in non_empty)
                + ')')

    def set(self, *args, **kwargs):
        """Set a bunch of values without recreating self."""
        for value, field_ in zip(args, fields(self)):
            setattr(self, field_.name, value)
        for name, value in kwargs.items():
            if not hasattr(self, name):
                raise AttributeError(name)
            setattr(self, name, value)
        try:
            self.__post_init__()
        except AttributeError:
            pass

    def empty(self):
        """Return whether any of the fields have truethy values."""
        return not any(self)


class FakePluginEnvironment:
    """Fake installed distributions and plugin modules in a folder.

    The folder is expected to be on sys.path. Distributions are
    <name>-<version>.dist-info folders with METADATA and
    entry_points.txt, found by the real discovery mechanism of
    viperleed.plugins. A fake 'viperleed' distribution (see
    add_core) hides the real one, and provides the extensions of the
    core plugins. Without it, the real viperleed distribution and the
    extensions of its core plugins are found. Other distributions installed in
    the environment, i.e., real plugins, are hidden from all the tests
    (see is_fake_or_core). Use it via the fake_plugins fixture.
    """

    # The default source of the modules created by add_module
    base_source = (
        'class Base:\n'
        '    pass\n'
        )
    # The version of the fake viperleed distribution
    core_version = '0.0.0'
    # A file in the dist-info folder of each fake distribution
    marker = 'VIPERLEED_TEST_FAKE'
    # The prefix of the names of all the modules created
    module_prefix = 'fake_viperleed_plugin_'

    def __init__(self, path):
        """Initialize an environment in `path`, which is on sys.path."""
        self.path = path

    @classmethod
    def is_fake_or_core(cls, distribution):
        """Return whether `distribution` is fake or the real viperleed."""
        if distribution is None:
            return False
        if distribution.read_text(cls.marker) is not None:
            return True
        return plugins_api.DistributionInfo.from_distribution(
            distribution
            ).is_core

    def add_core(self, entry_points):
        """Write a fake viperleed distribution with `entry_points`."""
        self.add_distribution('viperleed', entry_points,
                              version=self.core_version)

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
        (dist_info / self.marker).touch()
        eps = (f'{key} = {value}' for key, value in entry_points.items())
        (dist_info / 'entry_points.txt').write_text(
            f'[{plugins_api.GROUP}]\n' + '\n'.join(eps) + '\n',
            encoding='utf-8',
            )
        importlib.invalidate_caches()
        if clear_cache:
            plugins_api.clear_cache()

    def add_module(self, name, source=None):
        """Write a fake plugin module and return its importable name.

        Parameters
        ----------
        name : str
            The name of the module, without module_prefix.
        source : str, optional
            The source code of the module. Default is base_source.

        Returns
        -------
        module : str
            The name with which the module can be imported.
        """
        module = self.module_prefix + name
        source = self.base_source if source is None else source
        (self.path / f'{module}.py').write_text(source, encoding='utf-8')
        importlib.invalidate_caches()
        plugins_api.clear_cache()
        return module

    def add_package(self, name, files):
        """Write a fake plugin package and return its importable name.

        Parameters
        ----------
        name : str
            The name of the package, without module_prefix.
        files : dict
            Keys are paths relative to the package folder. Values are
            either the source of a module (a str) or the Path of a file
            to copy. The package always gets an empty __init__.py.

        Returns
        -------
        package : str
            The name with which the package can be imported.
        """
        package = self.module_prefix + name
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
        importlib.invalidate_caches()
        plugins_api.clear_cache()
        return package

    def clean_up(self):
        """Forget all the fake modules and distributions."""
        plugins_api.set_external_plugins_enabled(True)
        plugins_api.clear_cache()
        for module in [m for m in sys.modules
                       if m.startswith(self.module_prefix)]:
            del sys.modules[module]
        importlib.invalidate_caches()


def write_delta_stub(path, energies, inner_potential=0.5, *,
                     old_format=False):
    """Write a delta-amplitude file with given energies.

    The file has the layout written by TensErLEED, with four beams,
    one atom, and 11 displacement steps, and zero amplitudes.

    Parameters
    ----------
    path : Path
        The file to be written.
    energies : Iterable
        Energies (eV, relative to the inner potential) of the energy
        blocks. Each block has a header line (E, VPI, VV in Hartree)
        followed by the reference and delta amplitudes.
    inner_potential : float, optional
        The real part of the inner potential (Hartree). Default is 0.5.
    old_format : bool, optional
        Whether to write the file as TensErLEED v1.6 does: three-digit
        integers in the header, E, VPI, VO, VV in the header of each
        energy block, and energies converted with the Hartree value
        of TensErLEED v1.6. Default is False.
    """
    n_beams, n_atoms, n_steps = 4, 1, 11
    write_header = ff.FortranRecordWriter('10F7.4').write
    write_amplitudes = ff.FortranRecordWriter('6E13.7').write
    header = (
        write_amplitudes([0.0, 0.0, 1.15, 0.0, 0.0, 1.15]),
        ff.FortranRecordWriter('3I3' if old_format else '3I5').write(
            [n_beams, n_atoms, n_steps]
            ),
        ff.FortranRecordWriter('10F10.5').write([1.0] * 2 * n_beams),
        write_header([0.0] * 3 * n_atoms),
        write_header([0.1] * 3 * n_atoms * n_steps),
        write_header([0.0] * n_steps),
        )
    amplitudes = (
        write_amplitudes([0.1] * 2 * n_beams),
        write_amplitudes([0.2] * 2 * n_beams * n_steps),
        )
    potentials = ([-0.2, 0.0, inner_potential] if old_format
                  else [-0.2, inner_potential])
    hartree_to_ev = HARTREE_TO_EV_V16 if old_format else HARTREE_TO_EV
    blocks = (
        (write_amplitudes([e / hartree_to_ev + inner_potential,
                           *potentials]),
         *amplitudes)
        for e in energies
        )
    lines = itertools.chain(header, itertools.chain.from_iterable(blocks))
    path.write_text(''.join(f'{line}\n' for line in lines), encoding='utf-8')
