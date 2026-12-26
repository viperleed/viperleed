"""Tests for viperleed.calc section refcalc.

This module contains tests for the implementation of the run_refcalc
function and of the refcalc section function up to compilation. No
reference calculation is truly executed.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-07-28'
__license__ = 'GPLv3+'

import logging
import os
from pathlib import Path

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.version import Version
from viperleed.calc.sections.refcalc import refcalc
from viperleed.calc.sections.refcalc import run_refcalc

from ....helpers import filesystem_from_dict
from ....helpers import filesystem_to_dict


_MODULE = 'viperleed.calc.sections.refcalc'


# User environment and BLAS variables expected in run_refcalc
_BLAS_USER_ENV = {
    'default': ({},  # No variable set: limit is 1
                {'OPENBLAS_NUM_THREADS': '1',
                 'GOTO_NUM_THREADS': None,
                 'MKL_NUM_THREADS': '1',
                 'OMP_NUM_THREADS': '1'}),
    'blank': ({'OPENBLAS_NUM_THREADS': '', 'OMP_NUM_THREADS': ' '},
              {'OPENBLAS_NUM_THREADS': '1',
               'GOTO_NUM_THREADS': None,
               'MKL_NUM_THREADS': '1',
               'OMP_NUM_THREADS': '1'}),
    'manual': ({'OPENBLAS_NUM_THREADS': '', 'OMP_NUM_THREADS': '8'},
               {'OPENBLAS_NUM_THREADS': '',
                'GOTO_NUM_THREADS': None,
                'MKL_NUM_THREADS': None,
                'OMP_NUM_THREADS': '8'}),
    'library': ({'MKL_NUM_THREADS': '2'},  # Other libraries get 1
                {'OPENBLAS_NUM_THREADS': '1',
                 'GOTO_NUM_THREADS': None,
                 'MKL_NUM_THREADS': '2',
                 'OMP_NUM_THREADS': '1'}),
    }


class TestRunRefcalc:
    """Tests for the run_refcalc function."""

    @fixture(name='runtask')
    def factory_runtask(self, mocker):
        """Return a fake RefcalcRunTask."""
        comptask = mocker.MagicMock(
            exename='test_exe',
            foldername='test_folder',
            )
        runtask = mocker.MagicMock(
            collect_at=None,
            comptask=comptask,
            energy=5.0,
            fin='test input',
            foldername='test_run_folder',
            logname='test.log',
            single_threaded=False,
            tl_version=mocker.MagicMock(return_value='1.7.3'),
            )
        runtask.name = 'test_name'
        return runtask

    @fixture(name='mock_implementation')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details of run_refcalc with mocks."""
        def _fake_edit_fin(task):
            return task.fin
        def _make(**kwargs):
            to_mock = {
                # NB: We purposely DO NOT mock os.chdir and os.mkdir
                # as we want to make sure to run things in a dedicated
                # folder! This would also mess around with the
                # execute_in_dir context that we use in the tests
                'pathlib.Path.open': ('open_raises', None),
                'pathlib.Path.read_text': ('path_read', None),
                'pathlib.Path.write_text': ('path_write', None),
                'shutil.copy2': ('copy_raises', None),
                'shutil.rmtree': ('rmtree_raises', None),
                'subprocess.run': ('subprocess_raises', None),
                f'{_MODULE}.edit_fin_energy_lmax': ('fin_raises',
                                                    _fake_edit_fin),
                }
            return {
                target: mocker.patch(target, side_effect=kwargs.get(*fails))
                for target, fails in to_mock.items()
                }
        return _make

    @fixture(name='run')
    def fixture_run(self, runtask, mock_implementation, tmp_path):
        """Execute run_refcalc, potentially mocking before."""
        def _run(fails=False, mock=True, **mocks):
            if mock or mocks:
                mock_implementation(**mocks)
            with execute_in_dir(tmp_path):
                error = run_refcalc(runtask)
            assert error if fails else not error
            return error
        return _run

    _amp_missing = {
        '2.0': 'Refcalc output file amp.out not found.',
        '1.7.3': 'Refcalc output file amp.out not found.',
        '1.7': None,
        }

    @parametrize('version,expect_log', _amp_missing.items(), ids=_amp_missing)
    # pylint: disable-next=too-many-arguments  # 3/6 fixtures
    def test_amp_out_missing(self, version, expect_log, runtask, run, caplog):
        """Check logging messages when failing to copy amp.out."""
        def _amp_not_found(src, _):
            # pylint: disable-next=magic-value-comparison
            if Path(src).name == 'amp.out':
                raise FileNotFoundError
        runtask.tl_version = version
        run(fails=False, copy_raises=_amp_not_found)
        assert expect_log in caplog.text if expect_log else not caplog.text

    @parametrize(dest=(None, 'another_place'))
    # pylint: disable-next=too-many-arguments  # 4/6 are fixtures
    def test_collects_files(self, dest, runtask, run, tmp_path, mocker):
        """Check that files are collected in the right place."""
        work_files = {  # Files that will be moved
            'T_1': 'tensor one',
            'T_2': 'tensor two',
            'fd.out': 'fd.out contents',
            'amp.out': 'amp.out contents',
            }
        root_files = {
            runtask.foldername: work_files,
            runtask.comptask.foldername: {  # A fake refcalc executable
                runtask.comptask.exename: '',
                },
            }
        # And the place where stuff is to be collected
        dest_path = tmp_path/dest if dest else tmp_path
        if dest:
            runtask.collect_at = dest_path
            root_files[dest] = {}
        filesystem_from_dict(root_files, tmp_path)

        mocker.patch(f'{_MODULE}.edit_fin_energy_lmax', lambda task: task.fin)
        mocker.patch('subprocess.run')
        run(fails=False, mock=False)

        expect_files = {} if dest else root_files.copy()
        # All the work files should have been
        # moved to dest_path and renamed there
        try:
            del expect_files[runtask.foldername]
        except KeyError:
            pass
        for fname, contents in work_files.items():
            file = Path(fname)
            expect_files[f'{file.stem}_5.00eV{file.suffix}'] = contents
        assert filesystem_to_dict(dest_path) == expect_files

    @parametrize('user_env,expect', _BLAS_USER_ENV.values(),
                 ids=_BLAS_USER_ENV)
    def test_blas_thread_env(self, user_env, expect,
                             run, mock_implementation, mocker):
        """Check that the executable runs with a BLAS thread limit."""
        mocker.patch.dict(os.environ, user_env, clear=True)
        mocks = mock_implementation()
        run(mock=False)
        _, kwargs = mocks['subprocess.run'].call_args
        env = kwargs['env']
        assert {var: env.get(var) for var in expect} == expect

    def test_fails_log_append(self, run, mock_implementation, caplog, mocker):
        """Check warnings when failing to extend the main log file."""
        def _open_log_fails(path, mode, *args, **kwargs):
            # pylint: disable-next=magic-value-comparison
            if path.suffix == '.log' and mode == 'a':
                raise OSError
            if path.name == 'refcalc-FIN' and not path.is_file():
                path.touch()
            # pylint: disable-next=unspecified-encoding  # In **kwargs
            return open(path, mode, *args, **kwargs)
        mock_implementation()  # BEFORE replacing Path.open again
        mocker.patch('pathlib.Path.open', _open_log_fails)
        run(fails=False, mock=False)
        expect_log = 'Error writing refcalc log part'
        assert expect_log in caplog.text

    # pylint: disable-next=too-many-arguments  # All fixtures
    def test_fails_move_tensors(self, runtask, run, tmp_path, mocker, caplog):
        """Check failure when moving tensor files fails."""
        # Make sure there are some Tensor files
        filesystem_from_dict({runtask.foldername: {'T_1': None}}, tmp_path)
        mocker.patch(f'{_MODULE}.fs_utils.move', side_effect=OSError)

        result = run(fails=True, mock=True)
        expect_error = 'Failed to copy Tensor file out'
        expect_log = 'Failed to copy refcalc output file T_1'
        assert expect_error in result
        assert expect_log in caplog.text

    def test_fails_to_cleanup(self, run, caplog):
        """Check that failing to remove the work folder is not a failure."""
        run(fails=False, rmtree_raises=OSError)
        expect_log = 'Error deleting folder'
        assert expect_log in caplog.text

    def test_fails_to_copy_executable(self, run, caplog):
        """Check failure when copying the refcalc executable fails."""
        result = run(fails=True, copy_raises=OSError)
        expect_error = 'Failed to get refcalc executable'
        expect_log = 'Error getting refcalc executable'
        assert expect_error in result
        assert expect_log in caplog.text

    _copy_fails = {  # file: expect_error
        'fd.out': 'Failed to copy fd.out file out.',
        'amp.out': None,  # No error, only logging
        }

    @parametrize('file,expect_error', _copy_fails.items(), ids=_copy_fails)
    def test_fails_to_copy_output_file(self, file, expect_error, run, caplog):
        """Check complaints when failing to copy a refcalc output file."""
        def _copy_file_fails(src, _):
            if Path(src).name == file:
                raise OSError
        error = run(fails=expect_error, copy_raises=_copy_file_fails)
        expect_log = f'Failed to copy refcalc output file {file}'
        assert expect_error in error if expect_error else not error
        assert expect_log in caplog.text

    def test_fails_to_exec_refcalc(self, run, caplog):
        """Check failure when execution of the compiled refcalc fails."""
        result = run(fails=True, subprocess_raises=Exception)
        expect_error = 'Error during refcalc execution'
        expect_log = 'Error while executing reference calculation'
        assert expect_error in result
        assert expect_log in caplog.text

    def test_fails_to_mkdir(self, run, mocker):
        """Check complaints when failing to create work."""
        mocker.patch('pathlib.Path.mkdir', side_effect=OSError)
        with pytest.raises(OSError):
            run()

    def test_fails_to_write_local_fin(self, run, mock_implementation,
                                      caplog, mocker):
        """Check that failures to write FIN raise."""
        def _write_fin_fails(file, *_, **__):
            # pylint: disable-next=magic-value-comparison
            if 'FIN' in file.name:
                raise OSError('failed FIN')
        mock_implementation()
        mocker.patch('pathlib.Path.write_text', _write_fin_fails)
        with pytest.raises(OSError, match='failed FIN'):
            run(fails=False, mock=False)
        assert not caplog.text

    def test_log_read_fails(self, run, caplog):
        """Check warnings when failing to read the local log file."""
        run(fails=False, path_read=OSError)
        expect_log = 'Could not read local refcalc log'
        assert expect_log in caplog.text

    def test_single_threaded_shortcut(self, runtask, run,
                                      mock_implementation, mocker):
        """Check that a single-threaded run executes fewer calls."""
        def _fail_copy_except_refcalc_exe(src, dst):
            if Path(src).name != runtask.comptask.exename:
                pytest.fail('copy2 was unexpectedly called. Arguments '
                            f'were src={src} and dst={dst}')
        mocks = mock_implementation(
            copy_raises=_fail_copy_except_refcalc_exe,
            path_read=OSError,
            path_write=OSError,
            )
        mocks['os.mkdir'] = mocker.patch('os.mkdir')
        mocks['os.chdir'] = mocker.patch('os.chdir')
        runtask.single_threaded = True
        run(fails=False, mock=False)
        not_called = (
            'os.mkdir',
            'shutil.rmtree',
            f'{_MODULE}.edit_fin_energy_lmax',
            )
        for mocked in not_called:
            mock = mocks[mocked]
            mock.assert_not_called()

    def test_success(self, run, mock_implementation, caplog):
        """Check expected result of a successful execution."""
        mocks = mock_implementation()
        run(mock=False)
        assert not caplog.text
        for mock in mocks.values():
            mock.assert_called()

    def test_work_exists_warning(self, run, runtask, caplog, tmp_path):
        """Check that warnings are emitted if work exists already."""
        work = tmp_path / runtask.foldername
        work.mkdir()
        run(fails=False, mock=True)
        expect_log = 'Contents may get overwritten.'
        assert expect_log in caplog.text


class _StopBeforeCompileError(Exception):
    """Raised to stop refcalc where executables would be compiled."""


@fixture(name='rpars')
def fixture_rpars(mocker):
    """Return fake Rparams for a single-domain, serial refcalc."""
    return mocker.MagicMock(
        domainParams=[],
        FORTRAN_COMP=['compiler', ''],
        N_CORES=1,
        SUPPRESS_EXECUTION=False,
        THEO_ENERGIES=mocker.MagicMock(start=10, stop=12, step=1),
        TL_IGNORE_CHECKSUM=True,
        TL_VERSION=Version('2.0.0'),
        )


@fixture(name='slab')
def fixture_slab(mocker):
    """Return a fake slab."""
    return mocker.MagicMock()


@fixture(name='call_refcalc')
def fixture_call_refcalc(slab, rpars, mocker, tmp_path, caplog):
    """Call refcalc in tmp_path, stopping before compiling."""
    caplog.set_level(logging.DEBUG)
    for name in ('RefcalcCompileTask', 'RefcalcRunTask',
                 '_warn_if_wrong_bravais_tensors',
                 '_warn_if_wrong_partial_tensors'):
        mocker.patch(f'{_MODULE}.{name}')
    iorefcalc = mocker.patch(f'{_MODULE}.iorefcalc')
    iorefcalc.collectFIN.return_value = 'FIN contents'
    iorefcalc.writePARAM.return_value = 'PARAM contents'
    mocker.patch(f'{_MODULE}._select_lmax', return_value={10: 8})
    mocker.patch(f'{_MODULE}.compile_refcalc',
                 side_effect=_StopBeforeCompileError)
    mocker.patch(f'{_MODULE}.leedbase.copy_compile_log')

    def _call(**kwargs):
        with execute_in_dir(tmp_path):
            refcalc(slab, rpars, **kwargs)
    return _call


class TestRefcalcLogsBlasThreadLimit:
    """Tests for logging the BLAS thread limit in section refcalc."""

    _expect_log = 'BLAS thread limit for reference calculations'

    def test_logs_before_run(self, call_refcalc, caplog):
        """Check that the limit is logged before running."""
        with pytest.raises(_StopBeforeCompileError):
            call_refcalc()
        assert self._expect_log in caplog.text

    def test_subdomain_not_logged(self, call_refcalc, caplog):
        """Check that a domain's refcalc does not log the limit."""
        with pytest.raises(_StopBeforeCompileError):
            call_refcalc(subdomain=True)
        assert self._expect_log not in caplog.text

    def test_suppressed_not_logged(self, rpars, call_refcalc, caplog):
        """Check that nothing is logged when execution is suppressed."""
        rpars.SUPPRESS_EXECUTION = True
        call_refcalc()
        assert self._expect_log not in caplog.text

    @parametrize(required=((True, False), (False, False)))
    def test_domains(self, required, mocker, caplog):
        """Check one message if any domain needs a refcalc."""
        caplog.set_level(logging.DEBUG)
        run_one = mocker.patch(f'{_MODULE}.run_refcalc_for_one_domain')
        domains = [mocker.MagicMock(refcalc_required=r) for r in required]
        for i, domain in enumerate(domains):
            domain.name = f'domain {i}'
        rpars = mocker.MagicMock(domainParams=domains,
                                 FORTRAN_COMP=['compiler', ''])
        refcalc(mocker.MagicMock(), rpars)
        n_logged = caplog.text.count(self._expect_log)
        assert n_logged == (1 if run_one.called else 0)
        assert run_one.called == any(required)


class TestRefcalcWarnsWrongTensors:
    """Tests for the warnings about wrong tensors in section refcalc."""

    @parametrize(name=('_warn_if_wrong_bravais_tensors',
                       '_warn_if_wrong_partial_tensors'))
    # pylint: disable-next=too-many-arguments  # 4/6 are fixtures
    def test_called_after_writeauxgeo(self, name, slab, rpars,
                                      call_refcalc, mocker):
        """Check a call with the slab and rpars, after writeAUXGEO.

        The warnings need TENSOR_OUTPUT as completed by writeAUXGEO.
        """
        calls = mocker.MagicMock()  # Records the order of calls
        calls.attach_mock(
            mocker.patch(f'{_MODULE}.iorefcalc.writeAUXGEO'),
            'writeAUXGEO',
            )
        calls.attach_mock(mocker.patch(f'{_MODULE}.{name}'), 'warn')
        with pytest.raises(_StopBeforeCompileError):
            call_refcalc()
        assert calls.mock_calls == [mocker.call.writeAUXGEO(slab, rpars),
                                    mocker.call.warn(slab, rpars)]
