"""Tests for module deltas of viperleed.calc.sections.

This module collects tests for the run_delta function.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-07-28'
__license__ = 'GPLv3+'

from pathlib import Path
from subprocess import CompletedProcess

from pytest_cases import fixture

from viperleed.calc.constants import DEFAULT_TENSORS
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.sections.deltas import run_delta

from ....helpers import filesystem_from_dict
from ....helpers import filesystem_to_dict
from ..refcalc.test_run_refcalc import TestRunRefcalc as _TestRefcalc


class TestRunDelta:
    """Tests for the run_delta function."""

    @fixture(name='runtask')
    def factory_runtask(self, mocker, tmp_path):
        """Return a fake DeltaRunTask."""
        comptask = mocker.MagicMock(
            exename='test_exe',
            foldername='test_folder',
            )
        comptask.exec_dir = tmp_path/comptask.foldername
        runtask = mocker.MagicMock(
            comptask=comptask,
            deltaname='test_delta',
            tensorname='test_tensor',
            deltalogname='test_delta.log',
            din='test input',
            foldername='calculating_test_delta',
            io_dir=tmp_path,
            )
        runtask.name = 'test_name'
        return runtask

    @fixture(name='mock_implementation')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details of run_delta with mocks."""
        def _make(**kwargs):
            to_mock = {
                # NB: We purposely DO NOT mock os.chdir and os.mkdir
                # as we want to make sure to run things in a dedicated
                # folder! This would also mess around with the
                # execute_in_dir context that we use in the tests
                'pathlib.Path.open': ('open_raises', None),
                'pathlib.Path.read_text': ('path_read', None),
                'shutil.copy2': ('copy_raises', None),
                'shutil.rmtree': ('rmtree_raises', None),
                'subprocess.run': ('subprocess_raises', None),
                }
            return {
                target: mocker.patch(target, side_effect=kwargs.get(*fails))
                for target, fails in to_mock.items()
                }
        return _make

    @fixture(name='run')
    def fixture_run(self, runtask, mock_implementation, tmp_path):
        """Execute run_delta, potentially mocking before."""
        def _run(fails=False, mock=True, **mocks):
            with execute_in_dir(tmp_path):
                if mock or mocks:
                    mock_implementation(**mocks)
                error = run_delta(runtask)
            assert error if fails else not error
            return error
        return _run

    # Here are tests that are common to run_delta and run_refcalc.
    # They may help highlighting how to generalize the functions
    # in #43. Notice that many of the tests below are implemented
    # only because of slight differences in the error messages
    # returned/logged (typically 'delta' and variations instead
    # of 'refcalc' and such).
    test_blas_thread_env = _TestRefcalc.test_blas_thread_env
    test_fails_to_mkdir = _TestRefcalc.test_fails_to_mkdir
    test_fails_to_cleanup = _TestRefcalc.test_fails_to_cleanup
    test_success = _TestRefcalc.test_success
    test_work_exists_warning = _TestRefcalc.test_work_exists_warning

    def test_collects_files(self, runtask, run, tmp_path, mocker):
        """Check that files are collected in the right place."""
        root_files = {
            DEFAULT_TENSORS : {runtask.tensorname: 'tensor contents'},
            runtask.comptask.foldername: {  # A fake delta executable
                runtask.comptask.exename: '',
                },
            runtask.foldername: {'DELWV': 'delta contents'},  # OUTPUT
            }
        filesystem_from_dict(root_files, tmp_path)

        mocker.patch('subprocess.run')
        with execute_in_dir(tmp_path):
            run(fails=False, mock=False)

        expect_files = root_files.copy()
        # All the work files should have been
        # moved to tmp_path and renamed there
        outputs = expect_files.pop(runtask.foldername)
        expect_files[runtask.deltaname] = outputs['DELWV']
        assert filesystem_to_dict(tmp_path) == expect_files

    def test_fails_log_append(self, run, mock_implementation, caplog, mocker):
        """Check warnings when failing to extend the main log file."""
        def _open_log_fails(path, mode, *args, **kwargs):
            # pylint: disable-next=magic-value-comparison
            if path.suffix == '.log' and mode == 'a':
                raise OSError
            # pylint: disable-next=unspecified-encoding  # In **kwargs
            return open(path, mode, *args, **kwargs)
        mock_implementation()  # BEFORE replacing Path.open again
        mocker.patch('pathlib.Path.open', _open_log_fails)
        run(fails=False, mock=False)
        expect_log = 'Error writing delta log part'
        assert expect_log in caplog.text

    def test_fails_on_tensor_not_found(self, run, caplog):
        """Check failure when no tensor file is available."""
        result = run(fails=True, copy_raises=FileNotFoundError)
        expect_error = 'Tensors not found'
        expect_log = 'Tensors file not found'
        assert expect_error in result
        assert expect_log in caplog.text

    def test_fails_to_collect_tensor(self, run, caplog):
        """Check failure when failing to collect Tensors."""
        result = run(fails=True, copy_raises=OSError)
        expect_error = 'Error copying Tensors file'
        expect_log = expect_error
        assert expect_log in caplog.text
        assert expect_error in result

    def test_fails_to_copy_executable(self, run, runtask, caplog):
        """Check failure when copying the delta executable fails."""
        def _copy_exe_fails(src, _):
            if Path(src).name == runtask.comptask.exename:
                raise OSError
        result = run(fails=True, copy_raises=_copy_exe_fails)
        expect_error = 'Failed to get delta executable'
        expect_log = 'Error getting delta executable'
        assert expect_error in result
        assert expect_log in caplog.text

    def test_fails_to_copy_output_file(self, run, caplog):
        """Check complaints when failing to copy a delta output file."""
        file = 'DELWV'
        def _copy_file_fails(src, _):
            if Path(src).name == file:
                raise OSError
        result = run(fails=True, copy_raises=_copy_file_fails)
        expect_log = f'Failed to copy delta output file {file}'
        expect_error = 'Failed to copy result file out'
        assert expect_error in result
        assert expect_log in caplog.text

    def test_fails_to_exec_delta(self, run, caplog):
        """Check failure when execution of the compiled delta fails."""
        result = run(fails=True, subprocess_raises=Exception)
        expect_error = 'Error during delta execution'
        expect_log = 'Error while executing delta-amplitudes calculation'
        assert expect_error in result
        assert expect_log in caplog.text

    def test_nonzero_exit_keeps_partial_delta_out_of_results(
            self, runtask, run, tmp_path, mocker, caplog):
        """Keep the worker log but do not publish an incomplete result."""
        root_files = {
            DEFAULT_TENSORS: {runtask.tensorname: 'tensor contents'},
            runtask.comptask.foldername: {runtask.comptask.exename: ''},
            }
        filesystem_from_dict(root_files, tmp_path)

        def _failed_worker(command, *, stdout, check, **_):
            Path('DELWV').write_text('partial delta', encoding='utf-8')
            stdout.write('synthetic worker failure')
            result = CompletedProcess(command, 2)
            if check:
                result.check_returncode()
            return result

        mocker.patch('subprocess.run', side_effect=_failed_worker)
        result = run(fails=True, mock=False)
        local_log = tmp_path / runtask.foldername / 'delta.log'
        assert 'exit code 2' in result
        assert runtask.deltaname in caplog.text
        assert str(local_log) in caplog.text
        assert local_log.read_text(encoding='utf-8') == 'synthetic worker failure'
        assert not (tmp_path / runtask.deltaname).exists()
        assert not (local_log.parent / 'DELWV').exists()

    def test_log_read_fails(self, run, caplog):
        """Check warnings when failing to read the local log file."""
        run(fails=False, path_read=OSError)
        expect_log = 'Could not read local delta log'
        assert expect_log in caplog.text
