"""Test configuration for viperleed.tests.calc.

Defines fixtures and fixture factories used in multiple tests.

Fixtures
--------
ag100
    A Ag(100) slab, an Rparams, and a TestInfo.
ag100_with_displacements_and_offsets
    A Ag(100) Slab and an Rparams, after reading a DISPLACEMENTS block.
calc_handler
    A handler of the viperleed.calc logger (at DEBUG level) that
    stores the messages it handles in its `messages` attribute.
fake_backend (factory)
    Register a fake external backend, and return its class.
fake_plugin_parameters (factory)
    Register a fake plugin with parameters and a search backend.
make_poscar (factory)
    Return a Slab from POSCAR, an Rparams and a TestInfo from a TestInfo.
mock_path
    A fake path-like object.
poscars_path
    Path to the data directory containing POSCAR files.
run_phaseshift
    An Rparams, a Slab, and the results of generating phaseshifts
    with them, with the real eeasisss or with its stored outputs.
tensorleed_path
    Path to the top-level tree with tensor-LEED source code.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Alexandra Mia Imre (@alexmiame)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-02-28'
__license__ = 'GPLv3+'

import importlib
import logging
from pathlib import Path
from string import Template

import pytest
import pytest_cases

from viperleed.calc import psgen
from viperleed.calc.backends import registry
from viperleed.calc.files import displacements
from viperleed.calc.files import vibrocc
from viperleed.calc.files.tenserleed import get_tensorleed_path
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.log_utils import at_level

from ..helpers import POSCAR_PATH
from ..helpers import PSGEN_SEED
from ..helpers import exclude_tags
from ..helpers import private_random
from . import poscar_slabs
from .stored_inputs import stored_eeasisss
from .tags import CaseTag


@pytest.fixture(scope='session')
def poscars_path():
    """Return the Path to the directory containing POSCAR files."""
    return POSCAR_PATH


@pytest.fixture(scope='session', name='tensorleed_path')
def fixture_tensorleed_path():
    """Return the Path to the top-level tree with tensor-LEED source code."""
    return get_tensorleed_path()


@pytest.fixture(name='make_poscar', scope='session')
def factory_make_poscar():
    """Return a POSCAR from a TestInfo."""
    def _make(info):
        return poscar_slabs.CasePOSCARSlabs().case_poscar(info)
    return _make


@pytest.fixture(name='ag100')
def fixture_ag100():
    """Return a Ag(100) slab, an Rparams, and a TestInfo."""
    return poscar_slabs.CasePOSCARSlabs().case_poscar_ag100()


@pytest.fixture
def ag100_with_displacements_and_offsets(ag100, data_path):
    """Return a Slab and Rparams after reading a DISPLACEMENTS block."""
    slab, param, *_ = ag100

    inputs_path = data_path / 'Ag(100)/mergeDisp'
    vibrocc_path = inputs_path / 'VIBROCC'
    displacements_path = inputs_path / 'DISPLACEMENTS_mixed'
    vibrocc.readVIBROCC(param, slab, str(vibrocc_path))
    displacements.readDISPLACEMENTS(param, str(displacements_path))
    displacements.readDISPLACEMENTS_block(param, slab, param.disp_blocks[0])
    return slab, param


@pytest_cases.fixture(name='calc_handler')
def fixture_calc_handler():
    """Give the viperleed.calc logger a real handler, and a level."""
    calc_logger = logging.getLogger('viperleed.calc')
    handler = _ListHandler()
    calc_logger.addHandler(handler)
    with at_level(calc_logger, logging.DEBUG):
        yield handler
    calc_logger.removeHandler(handler)
    handler.close()


_FAKE_BACKEND_SOURCE = '''\
from contextlib import contextmanager

from viperleed.calc.backends import base
from viperleed.calc.backends import errors


class Fake(base.{base}):
{attributes}
    calls = []

    def check(self, rpars):
        if self.check_error:
            raise errors.BackendCheckError(self.check_error)

    @contextmanager
    def numerical_library(self):
        self.calls.append('enter')
        yield
        self.calls.append('exit')

    def run(self, slab, rpars, **kwargs):
        self.calls.append(('run', slab, rpars, kwargs))
        return self.result
{methods}'''

_FAKE_SUPERPOS_SOURCE = '''
    def superpos(self, slab, rpars, **kwargs):
        self.calls.append(('superpos', slab, rpars, kwargs))
        return self.result
'''


@pytest_cases.fixture(name='fake_backend')
def factory_fake_backend(fake_plugins):
    """Return a factory that registers a fake external backend.

    The backend records the calls to its run method, and entering and
    exiting its numerical library, in its `calls` list attribute. Its
    check method raises BackendCheckError if `check_error` is given.
    A search backend also implements superpos, unless `superpos` is
    False. Calls to superpos are also recorded. At teardown, loggers
    of plugins that were given the handlers of viperleed.calc (see
    registry.attach_plugin_loggers) are restored.
    """
    def _make(role, name='fake', *, load=True, superpos=True, **attributes):
        module = _add_fake_backend_module(fake_plugins, role, name,
                                          superpos=superpos, **attributes)
        fake_plugins.add_distribution(
            f'fake-backend-{role}-{name}',
            {f'calc.backend.{role}.{name}': f'{module}:Fake'},
            )
        if not load:
            return module
        return importlib.import_module(module).Fake
    yield _make
    registry.detach_plugin_loggers()  # In case a test attached them


# The parameters of a fake plugin: $name is the name of the plugin,
# ${prefix} the prefix of its parameters (e.g., 'FAKE_'), and
# ${lower_prefix} the same prefix in lowercase.
_FAKE_PLUGIN_PARAMETERS_SOURCE = Template("""\
from viperleed.calc.files.parameters.errors import ParameterConflictError
from viperleed.calc.files.parameters.plugin_parameters import PluginParameters
from viperleed.calc.files.parameters.utils import NumericBounds


class FakeParameters(PluginParameters):
    name = '$name'
    parameters = ('${prefix}BOOL', '${prefix}LIST', '${prefix}NUMBER')
    aliases = {'${prefix}SWITCH': '${prefix}BOOL'}
    accepts_multiple_assignments = ('${prefix}LIST',)
    defaults = {'${prefix}BOOL': False, '${prefix}LIST': []}

    def interpret_${lower_prefix}bool(self, assignment):
        self.interpret_bool_parameter(assignment, no_flags=True)

    def interpret_${lower_prefix}list(self, assignment):
        self._ensure_single_flag_and_value_assignment(assignment)
        self.settings['${prefix}LIST'].append((assignment.flag,
                                               assignment.value))

    def interpret_${lower_prefix}number(self, assignment):
        bounds = NumericBounds(type_=int, range_=(0, 10))
        self.interpret_numerical_parameter(assignment, bounds=bounds,
                                           no_flags=True)

    def _check_number_needs_bool(self):
        settings = self.settings
        if ('${prefix}NUMBER' in settings
                and not settings['${prefix}BOOL']):
            raise ParameterConflictError('${prefix}NUMBER',
                                         '${prefix}BOOL')
""")


@pytest_cases.fixture(name='fake_plugin_parameters')
def factory_fake_plugin_parameters(fake_plugins):
    """Return a factory that registers a fake plugin with parameters.

    The plugin provides parameters <prefix>BOOL (with alias
    <prefix>SWITCH, default False), <prefix>LIST (multiple flag-value
    assignments, default empty), and <prefix>NUMBER (an integer in
    [0, 10], no default). <prefix>NUMBER requires <prefix>BOOL to be
    True. The same distribution also provides search backend
    <name>search (as made by fake_backend), which is not imported by
    the factory. `source`, if given, is the whole source code of the
    module of the parameters, used as it is. Other keyword arguments
    are metadata of the distribution of an external plugin (see
    FakePluginEnvironment.add_distribution).
    """
    def _make(name='fake', prefix='FAKE_', dist=None, *, source=None,
              core=False, **meta):
        if source is None:
            source = _FAKE_PLUGIN_PARAMETERS_SOURCE.substitute(
                name=name,
                prefix=prefix,
                lower_prefix=prefix.lower(),
                )
        backend = f'{name}search'
        modules = {
            'parameters': fake_plugins.add_module(f'{name}_parameters',
                                                  source),
            'backend': _add_fake_backend_module(fake_plugins, 'search',
                                                backend),
            }
        entry_points = {
            f'calc.backend.search.{backend}': '{backend}:Fake',
            f'calc.parameters.{name}': '{parameters}:FakeParameters',
            }
        entry_points = {key: value.format(**modules)
                        for key, value in entry_points.items()}
        if core:
            fake_plugins.add_core(entry_points)
        else:
            fake_plugins.add_distribution(dist or f'fake-plugin-{name}',
                                          entry_points,
                                          **meta)
        return modules
    return _make


@pytest_cases.fixture
def mock_path(mocker):
    """Return a fake pathlib.Path."""
    return mocker.MagicMock(spec=Path)


# Notice that we need to exclude POSCARs without information as some
# are known to make this fail because of "too small interlayer spacing"
# For Fe3O4 this is because parameter presets are needed. For graphene,
# only one layer is present in the POSCAR. The cases of
# CASES_MOCKED_EEASISSS run psgen with stored eeasisss outputs (see
# stored_inputs/stored_eeasisss.py): these slabs take long with the
# real eeasisss.
_PHASESHIFT_SETTINGS = {'cases': (poscar_slabs.CasePOSCARSlabs,
                                  *stored_eeasisss.CASES_MOCKED_EEASISSS),
                        'filter': exclude_tags(CaseTag.NO_INFO),
                        'scope': 'session'}


@pytest_cases.fixture(scope='session')
@pytest_cases.parametrize_with_cases('args', **_PHASESHIFT_SETTINGS)
def run_phaseshift(args, request, tmp_path_factory):
    """Execute a PHASESHIFTS calculation.

    The tensorleed_path fixture is requested only for the cases that
    run the real eeasisss, so that the mocked ones need no TensErLEED
    tree. tests/harness/tiers.py marks the tests accordingly.

    Parameters
    ----------
    args : pytest_cases.Case
        Slab, Rparams and other (unused) info, or a MockedSlab.
    request : pytest.fixture
        To get the TensErLEED tree for the cases that need it.
    tmp_path_factory : pytest.fixture
        To run the PHASESHIFTS calculation in a fresh directory.

    Yields
    ------
    rpars : Rparams
        The PARAMETERS used during the PHASESHIFTS calculation.
    slab : Slab
        The Slab for which PHASESHIFTS were calculated.
    tmp_path : Path
        Path to the directory in which the calculation was executed.
    firstline : str
        The first line of the PHASESHIFTS file, that contains the
        coefficients for the real part of the inner potential.
    phaseshift : list
        The PHASESHIFTS that were generated.
    """
    slab, rpars, *_ = args
    tmp_path = tmp_path_factory.mktemp(basename='phaseshifts', numbered=True)
    if isinstance(args, stored_eeasisss.MockedSlab):
        yield (rpars, slab, *stored_eeasisss.run_mocked(args, tmp_path))
        return
    rpars.paths.tensorleed = request.getfixturevalue('tensorleed_path')
    rpars.initTheoEnergies()
    executable = 'eeasisss'

    # run eeasisss in the temporary directory
    with execute_in_dir(tmp_path):
        with private_random(psgen, PSGEN_SEED):
            results = psgen.runPhaseshiftGen_old(
                slab,
                rpars,
                psgensource=executable,
                )
        yield (rpars, slab, tmp_path, *results)


def _add_fake_backend_module(fake_plugins, role, name, superpos=True,
                             **attributes):
    """Add the module of a fake backend (see fake_backend). Return it."""
    attributes = {'check_error': '',
                  'name': name,
                  'result': None,
                  **attributes}
    base = registry.get_base_class(role).__name__
    lines = (f'    {attr} = {value!r}'
             for attr, value in sorted(attributes.items()))
    has_superpos = role == 'search' and superpos
    source = _FAKE_BACKEND_SOURCE.format(
        base=base,
        attributes='\n'.join(lines),
        methods=_FAKE_SUPERPOS_SOURCE if has_superpos else '',
        )
    return fake_plugins.add_module(f'{role}_{name}', source)


class _ListHandler(logging.Handler):
    """A logging handler that stores the messages it handles."""

    def __init__(self):
        """Initialize an empty handler."""
        super().__init__()
        self.messages = []

    def emit(self, record):
        """Store the message of `record`."""
        self.messages.append(record.getMessage())
