"""Tests for module run of viperleed.calc."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-03-05'
__license__ = 'GPLv3+'

from contextlib import nullcontext
import logging
from pathlib import Path
import subprocess
import sys

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc import LOGGER as calc_logger
from viperleed.calc.files import parameters
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.lib.version import Version
from viperleed.calc.run import LOGGER as run_logger
from viperleed.calc.run import _finalize_on_early_exit
from viperleed.calc.run import _make_rpars_and_slab
from viperleed.calc.run import _interpret_parameters
from viperleed.calc.run import _read_parameters_file
from viperleed.calc.run import _read_poscar_file
from viperleed.calc.run import _set_log_level
from viperleed.calc.run import _set_system_name
from viperleed.calc.run import _set_tensorleed_source
from viperleed.calc.run import _warn_if_wrong_tensors
from viperleed.calc.run import run_calc

_MODULE = 'viperleed.calc.run'
_BELOW_DEBUG = logging.DEBUG - 5


@pytest.mark.slow
@pytest.mark.xfail(raises=ModuleNotFoundError,
                   reason='gui.base, used by calc, imports matplotlib')
def test_import_without_matplotlib(repo_root):
    """Check that calc.run can be imported if matplotlib is missing.

    The check runs in a fresh process: in this one, matplotlib may
    have been loaded already.
    """
    check = ('import sys; '
             'sys.modules["matplotlib"] = None; '  # Importing it raises
             'import viperleed.calc.run')
    result = subprocess.run((sys.executable, '-c', check),  # noqa: S603
                            capture_output=True,
                            check=False,
                            cwd=repo_root,
                            text=True)
    *_, error = result.stderr.splitlines() or ('',)
    # Only this error is expected. Others should fail the test.
    if error.startswith('ModuleNotFoundError: import of matplotlib'):
        raise ModuleNotFoundError(error)
    assert not result.returncode, result.stderr


class TestRunCalc:
    """Tests for the run_calc function."""

    @staticmethod
    def check_calls(mocks, expected_calls, not_called, n_log_msgs):
        """Ensure mocks have been called or not."""
        for mock_name, call in expected_calls.items():
            assert mocks[mock_name].mock_calls == [call]
        for mock_name in not_called:
            mocks[mock_name].assert_not_called()
        logger = mocks['logger']
        assert len(logger.info.mock_calls) == n_log_msgs
        # The only other call is the restoring of the logger level
        logger.setLevel.assert_called_once_with(logger.level)
        assert len(logger.method_calls) == n_log_msgs + 1

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        rpars = Rparams()
        slab = mocker.MagicMock()
        mock_manifest = mocker.MagicMock()
        mock_now = mocker.MagicMock(return_value='some_timestamp')
        mock_fmt = mocker.patch(f'{_MODULE}.DateTimeFormat')
        mock_fmt.FILE_SUFFIX.now = mock_now
        mock_fmt.LOG_CONTENTS.now = mock_now
        mocks = {
            'umask': mocker.patch('os.umask'),
            'now': mock_now,
            'logger': mocker.patch(f'{_MODULE}.LOGGER'),
            'prepare_log': mocker.patch(f'{_MODULE}.prepare_calc_logger'),
            'manifest': mocker.patch(f'{_MODULE}.ManifestFile',
                                     return_value=mock_manifest),
            'make_rp_sl': mocker.patch(f'{_MODULE}._make_rpars_and_slab',
                                       return_value=(rpars, slab)),
            'finalize': mocker.patch(f'{_MODULE}._finalize_on_early_exit'),
            'set_src': mocker.patch(f'{_MODULE}._set_tensorleed_source'),
            'set_name': mocker.patch(f'{_MODULE}._set_system_name'),
            'find_tl_version': mocker.patch.object(rpars,
                                                   'updateDerivedParams'),
            'prerun': mocker.patch(f'{_MODULE}.prerun_clean'),
            'preserve': mocker.patch(f'{_MODULE}.preserve_original_inputs'),
            'section': mocker.patch(f'{_MODULE}.section_loop',
                                    return_value=(0, 'recorder')),
            'shutdown': mocker.patch(f'{_MODULE}.logging.shutdown'),
            }
        return mocks

    def test_logger_is_from_main_calc(self):
        """Ensure that the LOGGER in the run module is the one of calc."""
        assert run_logger is calc_logger

    _user_args = (
        {'system_name': 'some name'},
        {'console_output': 'log to console'},
        {'slab': 'user-given slab'},
        {'preset_params': 'some parameter presets'},
        {'source': 'path to tensorleed'},
        {'home': 'where calc started'},
        )

    @parametrize(kwargs=_user_args)
    def test_success_calls(self, kwargs, mocks, mocker):
        """Check the expected calls for a successful run."""
        rpars, slab = mocks['make_rp_sl'].return_value
        timestamp = mocks['now']()
        log_name = f'viperleed-calc-{timestamp}.log'
        expect_calls = {
            'umask': mocker.call(0),
            'prepare_log': mocker.call(
                mocks['logger'],
                file_name=log_name,
                with_console=kwargs.get('console_output', True),
                ),
            'manifest': mocker.call(log_name),
            'make_rp_sl': mocker.call(
                mocks['manifest'].return_value,
                kwargs.get('preset_params'),
                kwargs.get('slab'),
                kwargs.get('home'),
                ),
            'set_src': mocker.call(rpars, kwargs.get('source')),
            'set_name': mocker.call(rpars, kwargs.get('system_name')),
            'find_tl_version': mocker.call(),
            'prerun': mocker.call(rpars, log_name),
            'preserve': mocker.call(rpars),
            'section': mocker.call(rpars, slab),
            }
        not_called = (
            'finalize',  # Only in error cases
            'shutdown',
            )

        result = run_calc(**kwargs)
        assert result == mocks['section'].return_value
        assert rpars.timestamp == timestamp
        assert rpars.manifest is mocks['manifest'].return_value

        self.check_calls(mocks, expect_calls, not_called, n_log_msgs=3)

    _raises = (
        Exception,
        FileNotFoundError,
        OSError,
        parameters.errors.ParameterError,
        TypeError,
        )

    @parametrize(exc=_raises)
    def test_read_inputs_fails(self, exc, mocks, mocker):
        """Check behavior when reading inputs fails."""
        mocks['make_rp_sl'].side_effect = exc
        exit_code, states = run_calc()
        assert exit_code
        assert not states

        timestamp = mocks['now']()
        log_name = f'viperleed-calc-{timestamp}.log'
        expect_calls = {
            'umask': mocker.call(0),
            'prepare_log': mocker.call(mocks['logger'],
                                       file_name=log_name,
                                       with_console=True),
            'manifest': mocker.call(log_name),
            'make_rp_sl': mocker.call(mocks['manifest'].return_value,
                                      None,   # preset_params
                                      None,   # slab
                                      None),  # home
            'finalize': mocker.call(mocks['manifest'].return_value, log_name),
            }
        not_called = (
            'set_src',
            'set_name',
            'find_tl_version',
            'prerun',
            'preserve',
            'section',
            'shutdown',
            )
        self.check_calls(mocks, expect_calls, not_called, n_log_msgs=2)

    def test_halt_active(self, mocks, mocker):
        """Check early exit if halting is in effect."""
        rpars, _ = mocks['make_rp_sl'].return_value
        timestamp = mocks['now']()
        rpars.halt = 2  # Should stop right away with default HALTING

        exit_code, states = run_calc()
        assert not exit_code
        assert not states
        assert rpars.timestamp == timestamp
        assert rpars.manifest is mocks['manifest'].return_value

        log_name = f'viperleed-calc-{timestamp}.log'
        expect_calls = {
            'umask': mocker.call(0),
            'prepare_log': mocker.call(mocks['logger'],
                                       file_name=log_name,
                                       with_console=True),
            'manifest': mocker.call(log_name),
            'make_rp_sl': mocker.call(mocks['manifest'].return_value,
                                      None,   # preset_params
                                      None,   # slab
                                      None),  # home
            'set_src': mocker.call(rpars, None),
            'set_name': mocker.call(rpars, None),
            'finalize': mocker.call(rpars, log_name),
            }
        not_called = (
            'find_tl_version',
            'prerun',
            'preserve',
            'section',
            'shutdown',
            )
        self.check_calls(mocks, expect_calls, not_called, n_log_msgs=3)


class TestRunCalcRestoresLogger:
    """Tests for the state of the real calc logger after run_calc."""

    _entry_levels = (
        logging.NOTSET,
        logging.DEBUG,
        logging.WARNING,
        )

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker, tmp_path, monkeypatch):
        """Replace implementation details, except for the logger."""
        monkeypatch.chdir(tmp_path)
        rpars = Rparams()

        def _section_loop(*_):
            # Emulate what _set_log_level does while reading inputs
            run_logger.setLevel(_BELOW_DEBUG)
            return 0, 'recorder'

        mocks = {
            'make_rp_sl': mocker.patch(f'{_MODULE}._make_rpars_and_slab',
                                       return_value=(rpars, mocker.Mock())),
            'finalize': mocker.patch(f'{_MODULE}._finalize_on_early_exit'),
            'section': mocker.patch(f'{_MODULE}.section_loop',
                                    side_effect=_section_loop),
            'rpars': rpars,
            }
        mocker.patch(f'{_MODULE}.ManifestFile')
        mocker.patch(f'{_MODULE}._set_tensorleed_source')
        mocker.patch(f'{_MODULE}._set_system_name')
        mocker.patch(f'{_MODULE}.prerun_clean')
        mocker.patch(f'{_MODULE}.preserve_original_inputs')
        mocker.patch.object(rpars, 'updateDerivedParams')
        return mocks

    @fixture(name='entry_level')
    @parametrize(level=_entry_levels)
    def fixture_entry_level(self, level):
        """Set the level of the calc logger. Restore it when done."""
        old_level = run_logger.level
        old_handlers = list(run_logger.handlers)
        run_logger.setLevel(level)
        yield level
        run_logger.setLevel(old_level)
        for handler in list(run_logger.handlers):
            if handler not in old_handlers:
                run_logger.removeHandler(handler)
                handler.close()

    @fixture(name='caller_handler')
    def fixture_caller_handler(self, tmp_path):
        """Yield a handler attached to the logger before running calc."""
        handler = logging.FileHandler(tmp_path/'caller.log', encoding='utf-8')
        run_logger.addHandler(handler)
        yield handler
        run_logger.removeHandler(handler)
        handler.close()

    _outcomes = {  # Mock to modify, attribute, value, exception
        'success': (None, None, None, None),
        'read fails': ('make_rp_sl', 'side_effect', OSError, None),
        'halt': ('rpars', 'halt', 1000, None),
        'exception': ('section', 'side_effect', RuntimeError, RuntimeError),
        }

    @parametrize('mock_name,attr,value,exc', _outcomes.values(), ids=_outcomes)
    # pylint: disable-next=too-many-arguments  # 2/7 fixtures
    def test_caller_handler_survives(self, mock_name, attr, value, exc,
                                     mocks, caller_handler):
        """Check that only the handlers added by run_calc are removed."""
        if mock_name:
            setattr(mocks[mock_name], attr, value)
        handlers_before = list(run_logger.handlers)
        with pytest.raises(exc) if exc else nullcontext():
            run_calc()
        assert run_logger.handlers == handlers_before
        assert caller_handler.stream is not None  # Still open

        # The caller got the messages, and can continue logging
        run_logger.error('after calc')
        logged = Path(caller_handler.baseFilename).read_text(encoding='utf-8')
        assert 'This is ViPErLEED version' in logged
        assert 'after calc' in logged

        # The log file of calc should instead be closed
        (calc_log,) = Path.cwd().glob('viperleed-calc-*.log')
        assert 'after calc' not in calc_log.read_text(encoding='utf-8')
        calc_log.unlink()  # Fails on Windows if open

    def test_level_after_success(self, mocks, entry_level):
        """Check that the level is restored after a normal return."""
        run_calc()
        mocks['section'].assert_called_once()
        assert run_logger.level == entry_level

    def test_level_after_read_fails(self, mocks, entry_level):
        """Check that the level is restored after an early exit."""
        mocks['make_rp_sl'].side_effect = OSError
        exit_code, _ = run_calc()
        assert exit_code
        assert run_logger.level == entry_level

    def test_level_after_halt(self, mocks, entry_level):
        """Check that the level is restored if halting is in effect."""
        mocks['rpars'].halt = mocks['rpars'].HALTING
        run_calc()
        mocks['finalize'].assert_called_once()
        mocks['section'].assert_not_called()
        assert run_logger.level == entry_level

    @parametrize(exc=(RuntimeError, KeyboardInterrupt))
    def test_level_after_exception(self, mocks, entry_level, exc):
        """Check level and handlers if an exception escapes."""
        mocks['section'].side_effect = exc
        handlers_before = list(run_logger.handlers)
        with pytest.raises(exc):
            run_calc()
        assert run_logger.level == entry_level
        assert run_logger.handlers == handlers_before


class TestFinalizeOnEarlyExit:
    """Tests for the _finalize_on_early_exit helper."""

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        rpars = mocker.MagicMock()
        return {
            'rpars': rpars,
            'get_rpars': mocker.patch(f'{_MODULE}.get_rpars_from_manifest',
                                      return_value=rpars),
            'prerun': mocker.patch(f'{_MODULE}.prerun_clean'),
            'preserve': mocker.patch(f'{_MODULE}.preserve_original_inputs'),
            'cleanup': mocker.patch(f'{_MODULE}.cleanup'),
            }

    def test_success(self, mocks, mocker):
        """Check the outcome of a successful execution."""
        rpars_or_manifest = mocker.MagicMock()
        log_name = mocker.MagicMock()
        rpars = mocks['rpars']
        expect_calls = {
            'get_rpars': mocker.call(rpars_or_manifest),
            'prerun': mocker.call(rpars, log_name),
            'preserve': mocker.call(rpars),
            'cleanup': mocker.call(rpars),
            }
        _finalize_on_early_exit(rpars_or_manifest, log_name)
        for mock_name, call in expect_calls.items():
            mocks[mock_name].mock_calls = [call]


class TestMakeRparsAndSlab:
    """Tests for the _make_rpars_and_slab helper."""

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        mock_slab = mocker.MagicMock()
        mock_rpars = Rparams()
        return {
            'rpars': mock_rpars,
            'slab': mock_slab,
            'read_param': mocker.patch(f'{_MODULE}._read_parameters_file',
                                       return_value=mock_rpars),
            'read_poscar': mocker.patch(f'{_MODULE}._read_poscar_file',
                                        return_value=mock_slab),
            'interpret': mocker.patch(f'{_MODULE}._interpret_parameters'),
            'warn_slab': mocker.patch(
                f'{_MODULE}.warn_if_slab_has_atoms_in_multiple_c_cells',
                ),
            }

    def test_domains(self, mocks):
        """Check correct outcome for a multi-domain case."""
        manifest = set()
        presets = None
        mocks['rpars'].readParams['DOMAIN'] = 'some domain'
        rpars, slab = _make_rpars_and_slab(manifest,
                                           presets,
                                           slab=None,
                                           home='here')
        assert rpars is mocks['rpars']
        assert slab is None
        assert not rpars.fileLoaded['POSCAR']
        assert rpars.paths.home == Path('here')
        args = {
            'read_param': (presets,),
            'interpret': (rpars, slab, {}),
            }
        for mock_name, mock_args in args.items():
            mocks[mock_name].assert_called_once_with(*mock_args)
        mocks['read_poscar'].assert_not_called()
        mocks['warn_slab'].assert_not_called()
        mocks['slab'].full_update.assert_not_called()

    def test_domains_raises(self, mocks):
        """Check complaints when a slab is given for a multi-domain call."""
        manifest = set()
        presets = None
        mocks['rpars'].readParams['DOMAIN'] = 'some domain'
        with pytest.raises(TypeError):
            _make_rpars_and_slab(manifest, presets, slab='a slab', home=None)

        mocks['read_param'].assert_called_once_with(presets)
        not_called = 'interpret', 'read_poscar', 'warn_slab'
        for mock_name in not_called:
            mocks[mock_name].assert_not_called()

    _raises = (
        ('read_param', Exception),
        ('read_param', FileNotFoundError),
        ('read_poscar', Exception),
        ('read_poscar', FileNotFoundError),
        ('read_poscar', OSError),
        ('interpret', parameters.errors.ParameterError),
        )

    @parametrize('mock_name,exc', _raises)
    def test_implementation_raises(self, mock_name, exc, mocks):
        """Check that exceptions raised by the implementation bubble out."""
        mocks[mock_name].side_effect = exc('test exc')
        with pytest.raises(exc, match='test exc'):
            _make_rpars_and_slab({}, None, None, None)

    def test_one_domain_no_slab(self, mocks):
        """Check correct outcome for a single domain and no slab given."""
        manifest = set()
        presets = {'some_preset': 1}
        rpars, slab = _make_rpars_and_slab(manifest,
                                           presets,
                                           slab=None,
                                           home=None)
        assert rpars is mocks['rpars']
        assert slab is mocks['slab']
        assert rpars.fileLoaded['POSCAR']
        assert rpars.paths.home
        args = {
            'read_param': (presets,),
            'read_poscar': (manifest,),
            'interpret': (rpars, slab, presets),
            'warn_slab': (slab, rpars),
            }
        for mock_name, mock_args in args.items():
            mocks[mock_name].assert_called_once_with(*mock_args)
        mocks['slab'].full_update.assert_called_once_with(rpars)

    def test_one_domain_with_slab(self, mocks, mocker):
        """Check correct outcome for a single domain and a user-given slab."""
        manifest = set()
        presets = {'some_preset': 1}
        slab_arg = mocker.MagicMock()
        rpars, slab = _make_rpars_and_slab(manifest,
                                           presets,
                                           slab=slab_arg,
                                           home=None)
        assert slab is slab_arg
        assert rpars.fileLoaded['POSCAR']
        assert rpars.paths.home
        args = {
            'read_param': (presets,),
            'interpret': (rpars, slab, presets),
            'warn_slab': (slab, rpars),
            }
        for mock_name, mock_args in args.items():
            mocks[mock_name].assert_called_once_with(*mock_args)
        mocks['read_poscar'].assert_not_called()
        slab.full_update.assert_called_once_with(rpars)


class TestInterpretParameters:
    """Tests for the _interpret_parameters helper."""

    @fixture(name='mock_implementation')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        mock_slab = mocker.MagicMock()
        mock_rpars = Rparams()
        mock_presets = {'LOG_LEVEL': 'DEBUG'}
        mocks = {
            'interpret': mocker.patch(f'{_MODULE}.parameters.interpret'),
            'set_log': mocker.patch(f'{_MODULE}._set_log_level'),
            'update': mocker.patch.object(mock_rpars, 'update'),
            }
        return mock_rpars, mock_slab, mock_presets, mocks

    def test_interpret_and_update(self, mock_implementation, mocker, caplog):
        """Check correct interpretation and update of parameters."""
        caplog.set_level(logging.INFO)
        rpars, slab, presets, mocks = mock_implementation
        _interpret_parameters(rpars, slab, presets)
        calls = {
            'interpret': mocker.call(rpars, slab=slab, silent=False),
            'update': mocker.call(presets),
            'set_log': mocker.call(rpars, presets),
            }
        for mock_name, expect_call in calls.items():
            assert mocks[mock_name].mock_calls == [expect_call]
        assert not caplog.text

    interpret_raises = (
        parameters.errors.ParameterNeedsSlabError,
        parameters.errors.SuperfluousParameterError,
        parameters.errors.ParameterError,
        )

    @parametrize(exc=interpret_raises)
    def test_interpret_raises(self, exc, mock_implementation, caplog):
        """Check bubble-out of exceptions in implementation details."""
        *args, mocks = mock_implementation
        mocks['interpret'].side_effect = exc('test exc')
        with pytest.raises(exc, match='test exc'):
            _interpret_parameters(*args)
        assert caplog.text

    @parametrize(exc=(ValueError, TypeError))
    def test_apply_presets_fails(self, exc, mock_implementation, caplog):
        """Check that logs are emitted when applying presets fails."""
        *args, mocks = mock_implementation
        mocks['update'].side_effect = exc
        _interpret_parameters(*args)  # No exception here
        assert caplog.text


class TestReadParametersFile:
    """Tests for the _read_parameters_file helper."""

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        mock_rpars = Rparams()
        mock_read = mocker.patch(f'{_MODULE}.parameters.read',
                                 return_value=mock_rpars)
        return mock_rpars, mock_read

    def test_not_found_no_presets(self, mocks, caplog):
        """Check complaints with neither PARAMETERS nor presets."""
        _, mock_read = mocks
        mock_read.side_effect = FileNotFoundError
        with pytest.raises(FileNotFoundError):
            _read_parameters_file(None)
        assert caplog.text

    def test_not_found_with_presets(self, mocks, caplog):
        """Check no complaints with no PARAMETERS but user presets."""
        caplog.set_level(5)  # < DEBUG
        _, mock_read = mocks
        mock_read.side_effect = FileNotFoundError
        result = _read_parameters_file('some preset')
        assert isinstance(result, Rparams)
        assert not caplog.text

    def test_read_fails(self, mocks, caplog):
        """Check exceptions while reading PARAMETERS bubble out."""
        _, mock_read = mocks
        mock_read.side_effect = Exception('test exc')
        with pytest.raises(Exception, match='test exc'):
            _read_parameters_file(None)
        assert caplog.text

    def test_reads_existing_parameters(self, mocks, caplog):
        """Check correct result when PARAMETERS is found."""
        caplog.set_level(5)  # < DEBUG
        rpars, mock_read = mocks
        result = _read_parameters_file('some unused preset')
        mock_read.assert_called_once()
        assert result is rpars
        assert not caplog.text


class TestReadPoscarFile:
    """Tests for the _read_poscar_file helper."""

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        mock_slab = mocker.MagicMock()
        return {
            'slab': mock_slab,
            'read': mocker.patch(f'{_MODULE}.poscar.read',
                                 return_value=mock_slab),
            'copy': mocker.patch('shutil.copy2'),
            }

    def test_poscar_user(self, mocks, caplog):
        """Test successful reading of a "fresh" POSCAR file."""
        caplog.set_level(logging.INFO)
        manifest = set()
        mocks['slab'].preprocessed = False
        slab = _read_poscar_file(manifest)
        expect_log = 'Reading structure'

        assert slab is mocks['slab']
        mocks['read'].assert_called_once_with(filename=Path('POSCAR'))
        mocks['copy'].assert_called_once_with(Path('POSCAR'), 'POSCAR_user')
        assert manifest
        assert expect_log in caplog.text

    _raises = (
        ('read', FileNotFoundError),
        ('read', Exception),
        ('copy', OSError),
        )

    @parametrize('mock_name,exc', _raises)
    def test_raises(self, mock_name, exc, mocks, caplog):
        """Check complaints when the implementation raises exceptions."""
        caplog.set_level(logging.ERROR)
        mocks[mock_name].side_effect = exc('test exc')
        mocks['slab'].preprocessed = False
        with pytest.raises(exc, match='test exc'):
            _read_poscar_file(None)
        assert caplog.text

    def test_success(self, mocks, caplog):
        """Test successful reading of a POSCAR file."""
        caplog.set_level(logging.INFO)
        manifest = set()
        mocks['slab'].preprocessed = True
        slab = _read_poscar_file(manifest)
        expect_log = 'Reading structure'

        assert slab is mocks['slab']
        mocks['read'].assert_called_once_with(filename=Path('POSCAR'))
        mocks['copy'].assert_not_called()
        assert not manifest
        assert expect_log in caplog.text


class TestSetLogLevel:
    """Tests for the _set_log_level helper."""

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        rpars = Rparams()
        rpars.LOG_LEVEL = 37
        mock_logger = mocker.patch(f'{_MODULE}.LOGGER')
        return rpars, mock_logger

    def test_preset(self, mocks):
        """Test setting log level from preset parameters."""
        rpars, mock_logger = mocks
        presets = {'LOG_LEVEL'}
        _set_log_level(rpars, presets)
        expect_log = 'Overriding log level to 37.'
        mock_logger.setLevel.assert_called_once_with(rpars.LOG_LEVEL)
        mock_logger.info.assert_called_once_with(expect_log)
        n_log_calls = 2  # setLevel and info
        assert len(mock_logger.method_calls) == n_log_calls

    def test_no_preset(self, mocks):
        """Test setting log level without presets."""
        rpars, mock_logger = mocks
        _set_log_level(rpars, {})
        mock_logger.setLevel.assert_called_once_with(rpars.LOG_LEVEL)
        assert len(mock_logger.method_calls) == 1  # only setLevel


class TestWarnIfWrongTensors:
    """Tests for the _warn_if_wrong_tensors helper."""

    @parametrize(version=('1.7.2', '1.7.3', '1.7.4', '1.7.5', '1.7.6', '2.0.0'))
    def test_affected(self, version, mocker):
        """Check that affected TensErLEED versions log a warning."""
        mock_logger = mocker.patch(f'{_MODULE}.LOGGER')
        rpars = Rparams()
        rpars.TL_VERSION = Version(version)
        _warn_if_wrong_tensors(rpars)
        mock_logger.warning.assert_called_once()
        assert 'v2.1.0' in mock_logger.warning.call_args[0][0]
        assert len(mock_logger.method_calls) == 1

    @parametrize(version=('1.6.0', '1.6.1', '1.7.1', '2.1.0', '2.2.0', None))
    def test_not_affected(self, version, mocker):
        """Check that no warning is logged for other versions."""
        mock_logger = mocker.patch(f'{_MODULE}.LOGGER')
        rpars = Rparams()
        rpars.TL_VERSION = None if version is None else Version(version)
        _warn_if_wrong_tensors(rpars)
        assert not mock_logger.method_calls


class TestSetTensorleedSource:
    """Tests for the _set_tensorleed_source helper."""

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace internal implementation details with mocks."""
        mock_source = Path('/some/path/to/tensorleed')
        mock_rpars = Rparams()
        mock_get = mocker.patch(f'{_MODULE}.get_tensorleed_path',
                                return_value=mock_source)
        return {
            'src': mock_source.resolve(),
            'rpars': mock_rpars,
            'get': mock_get,
            }

    _fails = {
        None: Path(),
        'some/source/path': Path('some/source/path'),
        }

    @parametrize(exc=(ValueError, FileNotFoundError))
    @parametrize('src,expect', _fails.items())
    # pylint: disable-next=too-many-arguments  # 2/6 fixtures
    def test_get_fails(self, exc, src, expect, mocks, caplog):
        """Check the successful setting of a source path."""
        caplog.set_level(logging.WARNING)
        rpars = mocks['rpars']
        mocks['get'].side_effect = exc
        _set_tensorleed_source(rpars, src)
        assert rpars.paths.tensorleed == expect.resolve()
        assert caplog.text

    def test_success(self, mocks, caplog):
        """Check the successful setting of a source path."""
        caplog.set_level(5)  # < DEBUG
        rpars = mocks['rpars']
        src = 'some/source/path'
        _set_tensorleed_source(rpars, src)
        mocks['get'].assert_called_once_with(src)
        assert rpars.paths.tensorleed == mocks['src']
        assert not caplog.text


class TestSetSystemName:
    """Tests for the _set_system_name helper."""

    def test_user_given(self, mocker):
        """Test setting a system name when explicitly provided."""
        rpars, explicit = (mocker.MagicMock() for _ in range(2))
        _set_system_name(rpars, explicit)
        assert rpars.systemName is explicit

    def test_from_parent_directory(self, mocker, caplog):
        """Test setting system name from the parent directory."""
        caplog.set_level(5)
        rpars = mocker.MagicMock()
        expect_name = 'user'
        fake_cwd = Path(f'/home/{expect_name}/cwd')
        mocker.patch('pathlib.Path.cwd', return_value=fake_cwd)
        _set_system_name(rpars, None)
        assert expect_name in caplog.text
        assert rpars.systemName == expect_name
