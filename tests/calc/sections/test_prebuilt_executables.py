"""Tests for viperleed.calc with a TensErLEED tree built by 'make'.

A reference calculation and an R-factor calculation are executed end to
end with the ref-calc and rfactor executables of the tree, as done for
TensErLEED >= 3.0.0. Set the environment variable
VIPERLEED_TENSORLEED_PREBUILT to a tree in which these were built
(bin/ref-calc and bin/rfactor in its TensErLEED folder); any path that
is accepted by get_tensorleed_path works. The tests are skipped if the
variable is not set or the executables are missing. The version that
the tree reports is ignored: it is used as TensErLEED 3.0.0. Run with
pytest -m tensorleed.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

import os
import shutil

from pytest_cases import fixture
from pytest_cases import parametrize
import pytest

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.files.tenserleed import get_prebuilt_executable
from viperleed.calc.files.tenserleed import get_tenserleed_sources
from viperleed.calc.files.tenserleed import get_tensorleed_path
from viperleed.calc.lib.version import Version

from .conftest import BaseCalcFilesSetup

pytestmark = pytest.mark.tensorleed

_ENV_VAR = 'VIPERLEED_TENSORLEED_PREBUILT'
_VERSION = Version('3.0.0')
# The LMAX chosen for each energy, and so the R factor, depend on the
# number of cores. It is therefore fixed.
_N_CORES = 2
# R factor of the reference calculation of the same case, obtained with
# TensErLEED 2.1.1 on 2 cores
_R_FACTOR_TL_2_1_1 = 0.1698


@fixture(scope='module', name='prebuilt_tree')
def fixture_prebuilt_tree(tmp_path_factory):
    """Return a copy of the prebuilt tree that counts as version 3.0.0."""
    path = os.environ.get(_ENV_VAR)
    if not path:
        pytest.skip(f'{_ENV_VAR} is not set')
    source = max(get_tenserleed_sources(get_tensorleed_path(path)),
                 key=lambda s: s.version)
    try:
        for name in ('ref-calc', 'rfactor'):
            get_prebuilt_executable(source, name)
    except FileNotFoundError as exc:
        pytest.skip(str(exc))
    # The version is taken from the folder name
    tree = tmp_path_factory.mktemp('prebuilt')
    shutil.copytree(source.path, tree / f'TensErLEED-v{_VERSION}')
    return tree


@fixture(scope='module', name='prebuilt_run')
def fixture_prebuilt_run(prebuilt_tree, make_section_tempdir, module_mocker):
    """Run a reference and an R-factor calculation for Ag(100)."""
    compiler_lookup = module_mocker.spy(Rparams, 'getFortranComp')
    files = BaseCalcFilesSetup(
        surface_dir='Ag(100)',
        tmp_test_path=make_section_tempdir('Ag(100)', 'prebuilt'),
        required_files=['PHASESHIFTS',],
        copy_dirs=['initialization'],
        )
    files.run_calc_from_setup(
        source=prebuilt_tree,
        preset_params={'RUN': [0, 1],
                       'TL_VERSION': _VERSION,
                       'TL_IGNORE_CHECKSUM': True,
                       'N_CORES': _N_CORES},
        )
    # A failed run is recorded, not raised. Without this check, the
    # tests for what a run must not do would pass for it.
    assert files.section_ran('refcalc')
    return files, compiler_lookup


def test_refcalc_ran(prebuilt_run):
    """Check that the reference calculation gave spectra."""
    files, _ = prebuilt_run
    assert files.section_ran('refcalc')
    assert files.expected_file_exists('refcalc-fd.out')
    assert files.expected_file_exists('THEOBEAMS.csv')


def test_rfactor_ran(prebuilt_run):
    """Check that the R factor is the one of TensErLEED 2.1.1."""
    files, _ = prebuilt_run
    # Both versions give the same spectra. The tolerance only covers
    # rounding: the R factor is logged with 4 decimals.
    assert files.final_r_factor('refcalc') == pytest.approx(
        _R_FACTOR_TL_2_1_1, abs=1e-4,
        )


def test_nothing_compiled(prebuilt_run):
    """Check that no compiler was looked up."""
    _, compiler_lookup = prebuilt_run
    compiler_lookup.assert_not_called()


@parametrize(name=('PARAM', 'refcalc-PARAM', 'rfactor-PARAM'))
def test_no_param_written(prebuilt_run, name):
    """Check that no PARAM file was written."""
    files, _ = prebuilt_run
    assert not list(files.test_path.rglob(name))
