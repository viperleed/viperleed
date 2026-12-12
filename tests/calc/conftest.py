"""Test configuration for viperleed.tests.calc.

Defines fixtures and fixture factories used in multiple tests.

Fixtures
--------
ag100
    A Ag(100) slab, an Rparams, and a TestInfo.
ag100_with_displacements_and_offsets
    A Ag(100) Slab and an Rparams, after reading a DISPLACEMENTS block.
fake_backend (factory)
    Register a fake third-party backend, and return its class.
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
from pathlib import Path

import pytest
import pytest_cases

from viperleed.calc import psgen
from viperleed.calc.backends import registry
from viperleed.calc.files import displacements
from viperleed.calc.files import vibrocc
from viperleed.calc.files.tenserleed import get_tensorleed_path
from viperleed.calc.lib.context import execute_in_dir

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
    """Return a factory that registers a fake third-party backend.

    The backend records the calls to its run method, and entering and
    exiting its numerical library, in its `calls` list attribute. Its
    check method raises BackendCheckError if `check_error` is given.
    A search backend also implements superpos, unless `superpos` is
    False. Calls to superpos are also recorded. At teardown, loggers
    of plugins that were given the handlers of viperleed.calc (see
    registry.attach_plugin_loggers) are restored.
    """
    def _make(role, name='fake', *, load=True, superpos=True, **attributes):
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
        module = fake_plugins.add_module(f'{role}_{name}', source)
        fake_plugins.add_distribution(
            f'fake-backend-{role}-{name}',
            {f'calc.backend.{role}.{name}': f'{module}:Fake'},
            )
        if not load:
            return module
        return importlib.import_module(module).Fake
    yield _make
    registry.detach_plugin_loggers()  # In case a test attached them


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
