"""Tests for viperleed.calc section rfactor, legacy R-factor.

This module contains tests for run_legacy_rfactor, i.e., for how the
TensErLEED rfactor program is built and run, and for
run_prebuilt_rfactor, which runs it from the TensErLEED tree. Neither
compilation nor R-factor calculation are truly executed.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

import os
from pathlib import Path

from pytest_cases import fixture
from pytest_cases import parametrize
import pytest

from viperleed.calc.files.tenserleed import TensErLEEDSource
from viperleed.calc.sections.rfactor import run_legacy_rfactor
from viperleed.calc.sections.rfactor import run_prebuilt_rfactor

_MODULE = 'viperleed.calc.sections.rfactor'
_FD_OUT = 'contents of fd.out\n'
_R_PER_BEAM = [0.1, 0.2]
_EXE = 'rfactor.exe' if os.name == 'nt' else 'rfactor'


@fixture(name='make_tree')
def factory_tree(tmp_path):
    """Return a function that makes a fake TensErLEED tree."""
    def _make(version, built=False):
        tree = tmp_path / f'TensErLEED-v{version}'
        for file in ('lib/rfacsb.f90', 'src/rfactor.f90'):
            path = tree / file
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f'! {file}\n')
        if built:
            (tree / 'bin').mkdir()
            (tree / 'bin' / _EXE).touch()
            (tree / 'bin' / _EXE).chmod(0o755)
        return TensErLEEDSource(tree)
    return _make


@fixture(name='work')
def fixture_work(tmp_path, monkeypatch):
    """Return an empty folder, used as the current directory."""
    work = tmp_path / 'work'
    work.mkdir()
    monkeypatch.chdir(work)
    return work


@fixture(name='mocks')
def fixture_mocks(mocker):
    """Replace input writers, compilation, execution and ROUT reading."""
    iorfactor = mocker.patch(f'{_MODULE}.iorfactor')
    iorfactor.writeWEXPEL.side_effect = (
        lambda *_, **__: Path('WEXPEL').touch()
        )
    iorfactor.writeRfactPARAM.side_effect = (
        lambda *_, **__: Path('PARAM').touch()
        )
    iorfactor.readROUT.return_value = ((0.3, 0.2, 0.4), 1.5, _R_PER_BEAM)

    return {
        'iorfactor': iorfactor,
        'compile_batch': mocker.patch(
            f'{_MODULE}.leedbase.fortran_compile_batch'
            ),
        'compile_log': mocker.patch(f'{_MODULE}.leedbase.copy_compile_log'),
        'checksums': mocker.patch(f'{_MODULE}.validate_multiple_files'),
        'run': mocker.patch('subprocess.run',
                            side_effect=lambda *_, **__: Path('ROUT').touch()),
        }


@fixture(name='make_rpars')
def factory_rpars(mocker):
    """Return a function that makes fake Rparams."""
    def _make(source):
        rpars = mocker.MagicMock(
            FORTRAN_COMP=['', ''],
            PLOT_IV={'plot': False},
            SUPPRESS_EXECUTION=False,
            TL_IGNORE_CHECKSUM=False,
            TL_VERSION=source.version,
            expbeams=[mocker.MagicMock() for _ in _R_PER_BEAM],
            refcalc_fdout=_FD_OUT,
            stored_R={},
            timestamp='now',
            )
        rpars.get_tenserleed_directory.return_value = source

        def _find_compiler():
            rpars.FORTRAN_COMP = ['fc -O2', '-lblas']
        rpars.getFortranComp.side_effect = _find_compiler
        return rpars
    return _make


def _run_legacy(rpars, mocker):
    """Execute run_legacy_rfactor for a reference calculation."""
    return run_legacy_rfactor(mocker.MagicMock(), rpars, False, 'refcalc',
                              mocker.MagicMock(), 11, None)


def _run_prebuilt(rpars, mocker):
    """Execute run_prebuilt_rfactor for a reference calculation."""
    return run_prebuilt_rfactor(mocker.MagicMock(), rpars, False, 'refcalc',
                                mocker.MagicMock(), 11)


def test_legacy_compiles_and_runs(make_tree, make_rpars, mocks,
                                  work, mocker):
    """Check that older versions write PARAM, compile and run rfactor."""
    rpars = make_rpars(make_tree('2.1.1'))
    assert _run_legacy(rpars, mocker) == _R_PER_BEAM

    mocks['iorfactor'].writeRfactPARAM.assert_called_once()
    assert (work / 'rfactor-PARAM').is_file()
    assert (work / 'rfactor-WEXPEL').is_file()
    for source in ('rfacsb.f90', 'rfactor.f90'):
        assert (work / source).is_file()
    (tasks,), _ = mocks['compile_batch'].call_args
    assert tasks == [
        ('fc -O2 -o rfacsb.o -c', 'rfacsb.f90', '-lblas'),
        ('fc -O2 -o main.o -c', 'rfactor.f90', '-lblas'),
        ('fc -O2 -o rfactor-now', 'rfacsb.o main.o', '-lblas'),
        ]
    mocks['run'].assert_called_once()
    args, kwargs = mocks['run'].call_args
    assert args == (str(work.resolve() / 'rfactor-now'),)
    assert kwargs['input'] == _FD_OUT
    assert kwargs['encoding'] == 'ascii'
    assert Path(kwargs['stdout'].name) == Path('rfactor-now.log')
    assert kwargs['stderr'] is kwargs['stdout']


@parametrize(ignore=(False, True))
def test_legacy_checksums(ignore, make_tree, make_rpars, mocks,
                          work, mocker):
    """Check the checksum validation of the rfactor sources."""
    source = make_tree('2.1.1')
    rpars = make_rpars(source)
    rpars.TL_IGNORE_CHECKSUM = ignore
    _run_legacy(rpars, mocker)

    if ignore:
        mocks['checksums'].assert_not_called()
        return
    mocks['checksums'].assert_called_once()
    files, *_ = mocks['checksums'].call_args.args
    assert files == (source.path / 'lib' / 'rfacsb.f90',
                     source.path / 'src' / 'rfactor.f90')


def test_prebuilt_runs_tree_executable(make_tree, make_rpars, mocks,
                                       work, mocker, caplog):
    """Check that TL 3.0.0 runs <tree>/bin/rfactor without compiling."""
    source = make_tree('3.0.0', built=True)
    rpars = make_rpars(source)
    assert _run_prebuilt(rpars, mocker) == _R_PER_BEAM

    mocks['iorfactor'].writeWEXPEL.assert_called_once()
    mocks['iorfactor'].writeRfactPARAM.assert_not_called()
    rpars.getFortranComp.assert_not_called()
    mocks['compile_batch'].assert_not_called()
    mocks['compile_log'].assert_not_called()
    mocks['checksums'].assert_not_called()
    assert 'PARAM' not in caplog.text

    mocks['run'].assert_called_once()
    args, kwargs = mocks['run'].call_args
    assert args == (str(source.path / 'bin' / _EXE),)
    assert kwargs['input'] == _FD_OUT
    assert kwargs['encoding'] == 'ascii'
    assert Path(kwargs['stdout'].name) == Path('rfactor-now.log')
    assert kwargs['stderr'] is kwargs['stdout']
    # Neither PARAM nor sources in the work folder
    assert (work / 'rfactor-WEXPEL').is_file()
    assert not list(work.glob('*PARAM'))
    assert not list(work.glob('*.f90'))


def test_prebuilt_missing_executable(make_tree, make_rpars, mocks,
                                     work, mocker):
    """Check that a tree that was not built stops before any run."""
    source = make_tree('3.0.0')
    rpars = make_rpars(source)
    with pytest.raises(FileNotFoundError) as exc_info:
        _run_prebuilt(rpars, mocker)
    message = str(exc_info.value)
    assert str(source.path) in message
    assert "Run 'make'" in message
    mocks['run'].assert_not_called()
    assert not list(work.glob('rfactor-*.log'))


def test_prebuilt_suppressed_execution(make_tree, make_rpars, mocks,
                                       work, mocker):
    """Check that SUPPRESS_EXECUTION does not need the executable."""
    rpars = make_rpars(make_tree('3.0.0'))
    rpars.SUPPRESS_EXECUTION = True
    assert not _run_prebuilt(rpars, mocker)
    mocks['run'].assert_not_called()
