"""Tests for module cli of viperleed.gui.measure.classes.ioarduinocli."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

import json
from pathlib import Path
from subprocess import CalledProcessError

from pytest_cases import fixture
from pytest_cases import parametrize
import pytest

from viperleed.gui.measure.classes.ioarduinocli import ArduinoCLI
from viperleed.gui.measure.classes.ioarduinocli import ViPErLEEDFirmwareError
from viperleed.gui.measure.classes.ioarduinocli.cli import run_arduino_cli


MODULE = 'viperleed.gui.measure.classes.ioarduinocli.cli'


class TestCLIDoesNotRun:
    """Tests for ArduinoCLI with a CLI that is unsuitable for the system."""

    # {test id: exception raised when trying to run the CLI}
    _errors = {
        # E.g., [WinError 193] on Windows 7 for a CLI that is
        # marked as requiring at least Windows 10
        'not started': OSError('Not a valid Win32 application'),
        'crashed': CalledProcessError(returncode=2, cmd='arduino-cli'),
        }

    @fixture(name='cli')
    def fixture_cli(self, mocker, tmp_path):
        """Return a fake ArduinoCLI for Windows using tmp_path."""
        mocker.patch(f'{MODULE}.sys', platform='win32')
        (tmp_path / 'arduino-cli.exe').touch()
        return mocker.MagicMock(base_path=tmp_path)

    @parametrize(error=_errors.values(), ids=_errors)
    def test_installed_version(self, error, cli, mocker):
        """Check that a CLI that does not run is considered outdated."""
        mocker.patch(f'{MODULE}.subprocess.run', side_effect=error)
        # pylint: disable-next=magic-value-comparison
        assert ArduinoCLI.get_installed_cli_version(cli) == '0.0.0'

    @parametrize(error=_errors.values(), ids=_errors)
    def test_system_wide_not_used(self, error, cli, mocker):
        """Check that a system-wide CLI that does not run is skipped."""
        mocker.patch(f'{MODULE}.subprocess.run', side_effect=error)
        cli_path = ArduinoCLI.get_arduino_cli(cli)
        assert cli_path == cli.base_path / 'arduino-cli.exe'


class TestGetArduinoCLI:
    """Tests for selecting an executable in ArduinoCLI.get_arduino_cli."""

    @fixture(name='cli')
    def fixture_cli(self, mocker, tmp_path):
        """Return a fake ArduinoCLI for Linux with a missing folder."""
        mocker.patch(f'{MODULE}.sys', platform='linux')
        return mocker.MagicMock(base_path=tmp_path / 'missing' / 'folder')

    def test_none_available(self, cli, mocker):
        """Check that looking for a CLI does not create its folder."""
        mocker.patch(f'{MODULE}.subprocess.run', side_effect=FileNotFoundError)
        with pytest.raises(FileNotFoundError):
            ArduinoCLI.get_arduino_cli(cli)
        assert not cli.base_path.parent.exists()


class TestGetInstalledCores:
    """Tests for the ArduinoCLI.get_installed_cores method."""

    _cores = [{'id': 'arduino:avr'}]
    # {test id: output of the CLI}
    _outputs = {
        'before v1.0.0': _cores,
        'since v1.0.0': {'platforms': _cores},
        }

    def test_not_started(self, mocker):
        """Check that a CLI that cannot be launched is reported."""
        cli = mocker.MagicMock()
        mocker.patch(f'{MODULE}.subprocess.run', side_effect=OSError)
        with pytest.raises(CalledProcessError):
            ArduinoCLI.get_installed_cores(cli)
        cli.on_arduino_cli_failed.assert_called_once()

    @parametrize(output=_outputs.values(), ids=_outputs)
    def test_output_format(self, output, mocker):
        """Check that cores are found also if the version is unknown."""
        cli = mocker.MagicMock()
        cli.get_installed_cli_version.return_value = '0.0.0'
        run = mocker.patch(f'{MODULE}.subprocess.run')
        run.return_value.stdout = json.dumps(output).encode('utf-8')
        assert ArduinoCLI.get_installed_cores(cli) == self._cores


class TestRunArduinoCLI:
    """Tests for the run_arduino_cli function."""

    # {test id: exception raised when the CLI cannot be launched}
    _errors = {
        'blocked': PermissionError(13, 'Access is denied'),
        'missing': FileNotFoundError(2, 'No such file or directory'),
        'unsuitable': OSError(8, 'Not a valid Win32 application'),
        }

    def test_failed(self, mocker):
        """Check that a failure of a running CLI is left unchanged."""
        error = CalledProcessError(1, 'arduino-cli', stderr=b'offline')
        mocker.patch(f'{MODULE}.subprocess.run', side_effect=error)
        with pytest.raises(CalledProcessError) as exc_info:
            run_arduino_cli('arduino-cli', 'update')
        assert exc_info.value is error

    @parametrize(error=_errors.values(), ids=_errors)
    def test_not_started(self, error, mocker):
        """Check that the reason for a failed launch can be reported."""
        mocker.patch(f'{MODULE}.subprocess.run', side_effect=error)
        with pytest.raises(CalledProcessError) as exc_info:
            run_arduino_cli('arduino-cli', 'update')
        cli = mocker.MagicMock()
        ArduinoCLI.on_arduino_cli_failed(cli, exc_info.value)
        cli.emit_error.assert_called_once_with(
            ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_FAILED,
            error.errno,
            str(error)
            )

    def test_success(self, mocker):
        """Check the command that is run, and that its result is returned."""
        run = mocker.patch(f'{MODULE}.subprocess.run')
        result = run_arduino_cli(Path('arduino-cli'), 'core', 'list')
        assert result is run.return_value
        run.assert_called_once_with(['arduino-cli', 'core', 'list'],
                                    capture_output=True, check=True)
