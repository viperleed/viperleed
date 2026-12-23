"""Tests for viperleed.calc section refcalc.

This module contains tests for the choice between compiling ref-calc
(older TensErLEED versions) and running the prebuilt executable of
the TensErLEED tree, and for editing the FIN input of the latter. No
reference calculation is truly executed.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

from pathlib import Path
import pickle
from types import SimpleNamespace

from pytest_cases import fixture
from pytest_cases import parametrize
import pytest

from viperleed.calc.files.tenserleed import TensErLEEDSource
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.version import Version
from viperleed.calc.sections.refcalc import edit_fin_energy_lmax
from viperleed.calc.sections.refcalc import refcalc

from ....helpers import TEST_DATA
from ....helpers import assert_asks_to_run_make
from ....helpers import executable_name
from ....helpers import make_fake_executable

_MODULE = 'viperleed.calc.sections.refcalc'
_FIN = 'comment\nenergies\nsomething\n 12   LMAX\nrest\n'
# LMAX at each of the energies of the calculation
_LMAX = {10.0: 8, 11.0: 9, 12.0: 9}
_ONE_LMAX = {10.0: 9, 11.0: 9, 12.0: 9}


class _StopAfterRunError(Exception):
    """Raised to stop refcalc where the results would be read."""


@fixture(name='make_tree')
def factory_tree(tmp_path):
    """Return a function that makes a fake TensErLEED tree."""
    def _make(version, built=True):
        tree = tmp_path / f'TensErLEED-v{version}'
        tree.mkdir()
        if built:
            (tree / 'bin').mkdir()
            make_fake_executable(tree / 'bin', 'ref-calc')
        return TensErLEEDSource(tree)
    return _make


@fixture(name='mocks')
def fixture_mocks(mocker):
    """Replace everything refcalc does besides running ref-calc."""
    mocker.patch(f'{_MODULE}._warn_if_wrong_bravais_tensors')
    iorefcalc = mocker.patch(f'{_MODULE}.iorefcalc')
    iorefcalc.collectFIN.return_value = _FIN
    iorefcalc.writePARAM.return_value = 'PARAM contents'
    iorefcalc.readFdOut.side_effect = _StopAfterRunError
    mocker.patch(f'{_MODULE}._select_lmax', return_value=_LMAX)

    def _serial_pool(_, __, function, tasks, **___):
        for task in tasks:
            pickle.dumps(task)  # As needed by a real pool
            assert not function(task)

    runs = []

    def _fake_run(executable, stdin, **_):
        runs.append((executable, stdin.read()))
        Path('fd.out').touch()

    mocker.patch('subprocess.run', side_effect=_fake_run)
    return {
        'iorefcalc': iorefcalc,
        'runs': runs,
        'pool': mocker.patch(f'{_MODULE}.parallelization.monitoredPool',
                             side_effect=_serial_pool),
        'compile_batch': mocker.patch(
            'viperleed.calc.lib.leedbase.fortran_compile_batch'
            ),
        'compile_log': mocker.patch(f'{_MODULE}.leedbase.copy_compile_log'),
        'checksums': mocker.patch(f'{_MODULE}.validate_multiple_files'),
        }


@fixture(name='make_rpars')
def factory_rpars(mocker):
    """Return a function that makes fake Rparams."""
    def _make(source, n_cores):
        rpars = mocker.MagicMock(
            domainParams=[],
            FORTRAN_COMP=['', ''],
            N_CORES=n_cores,
            STOP=False,
            SUPPRESS_EXECUTION=False,
            THEO_ENERGIES=mocker.MagicMock(start=10, stop=12, step=1),
            TL_IGNORE_CHECKSUM=False,
            TL_VERSION=source.version,
            timestamp='now',
            )
        rpars.get_tenserleed_directory.return_value = source
        return rpars
    return _make


def _run_refcalc_section(rpars, folder, mocker):
    """Execute refcalc in folder."""
    with execute_in_dir(folder):
        refcalc(mocker.MagicMock(), rpars)


@parametrize(n_cores=(1, 4))
@parametrize(lmax=(_LMAX, _ONE_LMAX), ids=('two LMAX', 'one LMAX'))
def test_prebuilt_runs_tree_executable(n_cores, lmax, make_tree, make_rpars,
                                       mocks, tmp_path, mocker):
    """Check that TL 3.0.0 runs <tree>/bin/ref-calc without compiling."""
    mocker.patch(f'{_MODULE}._select_lmax', return_value=lmax)
    source = make_tree('3.0.0')
    rpars = make_rpars(source, n_cores)
    work = tmp_path / 'work'
    work.mkdir()
    with pytest.raises(_StopAfterRunError):
        _run_refcalc_section(rpars, work, mocker)

    mocks['iorefcalc'].writePARAM.assert_not_called()
    assert not (work / 'refcalc-PARAM').exists()
    rpars.getFortranComp.assert_not_called()
    mocks['compile_batch'].assert_not_called()
    mocks['compile_log'].assert_not_called()
    mocks['checksums'].assert_not_called()

    executables, fins = zip(*mocks['runs'])
    executable = source.path / 'bin' / executable_name('ref-calc')
    assert set(executables) == {str(executable)}
    if n_cores == 1:
        assert fins == (_FIN,)
        return
    # One run per energy, in descending order, each with its own LMAX
    lmax_run = [int(line.split()[0]) for fin in fins
                for line in fin.splitlines() if line.endswith('LMAX')]
    assert lmax_run == [lmax[energy] for energy in sorted(lmax, reverse=True)]


def test_prebuilt_missing_executable(make_tree, make_rpars, mocks,
                                     tmp_path, mocker):
    """Check that a tree that was not built stops before any run."""
    source = make_tree('3.0.0', built=False)
    rpars = make_rpars(source, n_cores=4)
    with pytest.raises(FileNotFoundError) as exc_info:
        _run_refcalc_section(rpars, tmp_path, mocker)
    assert_asks_to_run_make(exc_info.value, source.path)
    assert not mocks['runs']
    mocks['pool'].assert_not_called()
    assert not list(tmp_path.glob('refcalc-*.log'))


def test_prebuilt_domains_need_no_compiler(mocker):
    """Check that no compiler is looked up for domains with TL 3.0.0."""
    run_one = mocker.patch(f'{_MODULE}.run_refcalc_for_one_domain')
    mocker.patch(f'{_MODULE}.parallelization.log_blas_thread_env')
    domain = mocker.MagicMock(refcalc_required=True)
    domain.name = 'domain'
    # A second domain without refcalc: no averaging of the beams
    other = mocker.MagicMock(refcalc_required=False)
    rpars = mocker.MagicMock(domainParams=[domain, other],
                             FORTRAN_COMP=['', ''],
                             TL_VERSION=Version('3.0.0'))
    refcalc(mocker.MagicMock(), rpars)
    run_one.assert_called_once_with(domain)
    rpars.getFortranComp.assert_not_called()


@parametrize(case=('ag100', 'ptrh_100_1x3_o'))
def test_edit_fin_energy_lmax(case):
    """Check that only the energy and LMAX lines of a FIN are edited."""
    fin_path = TEST_DATA / f'stored_inputs/refcalc/{case}/3.0.0/refcalc-FIN'
    fin = fin_path.read_text()
    task = SimpleNamespace(fin=fin,
                           tl_version=Version('3.0.0'),
                           energy=123.0,
                           comptask=SimpleNamespace(lmax=9))
    original = fin.split('\n')
    edited = edit_fin_energy_lmax(task).split('\n')

    assert len(edited) == len(original)
    changed = [new for old, new in zip(original, edited) if old != new]
    energy, lmax = changed
    assert edited[1] == energy
    assert energy.split() == ['123.00', '123.01', '1.00', 'EI,EF,DE']
    assert lmax.split() == ['9', 'LMAX']
    # The records that only TensErLEED >= 3.0.0 reads are untouched
    assert sum(line.endswith('(TL >= 3.0.0)') for line in edited) == 3


@parametrize(n_cores=(1, 4))
@parametrize(lmax=(_LMAX, _ONE_LMAX), ids=('two LMAX', 'one LMAX'))
def test_older_version_compiles(n_cores, lmax, make_tree, make_rpars,
                                mocks, tmp_path, mocker):
    """Check that older versions write PARAM and compile ref-calc."""
    mocker.patch(f'{_MODULE}._select_lmax', return_value=lmax)
    source = make_tree('2.1.1', built=False)
    rpars = make_rpars(source, n_cores)
    rpars.TL_IGNORE_CHECKSUM = True
    compile_ = mocker.patch(f'{_MODULE}.compile_refcalc', return_value='')
    run = mocker.patch(f'{_MODULE}.run_refcalc', return_value='')
    with pytest.raises(_StopAfterRunError):
        _run_refcalc_section(rpars, tmp_path, mocker)

    n_lmax = len(set(lmax.values()))
    rpars.getFortranComp.assert_called_once()
    assert mocks['iorefcalc'].writePARAM.call_count == n_lmax
    assert 'PARAM contents' in (tmp_path / 'refcalc-PARAM').read_text()
    n_compiled = 1 if n_cores == 1 else n_lmax
    assert compile_.call_count == n_compiled
    for (task,), _ in run.call_args_list:
        assert task.comptask.foldername.startswith('refcalc-compile_LMAX')
    assert run.call_count == (1 if n_cores == 1 else len(lmax))
