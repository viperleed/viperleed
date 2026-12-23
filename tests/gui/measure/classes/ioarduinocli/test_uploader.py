"""Tests for module uploader of viperleed.gui.measure.classes.ioarduinocli."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

import json
from pathlib import Path

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.gui.measure.classes.ioarduinocli import FirmwareUploader
from viperleed.gui.measure.classes.ioarduinocli import FirmwareVersionInfo


MODULE = 'viperleed.gui.measure.classes.ioarduinocli.uploader'


class TestCompile:
    """Tests for the FirmwareUploader.compile method."""

    # pylint: disable=protected-access

    _controller = {'port': 'COM3', 'fqbn': 'arduino:avr:micro'}
    _firmware = FirmwareVersionInfo('folder', '1.0', Path('firmware'))

    @fixture(name='uploader')
    def fixture_uploader(self, mocker):
        """Return a fake FirmwareUploader that is ready to upload."""
        uploader = mocker.MagicMock()
        uploader._check_missing_cores.return_value = []
        uploader._controller_missing.return_value = False
        return uploader

    def test_arguments_are_strings(self, uploader, mocker):
        """Check the CLI arguments: Python 3.7 on Windows needs str."""
        run = mocker.patch(f'{MODULE}.subprocess.run')
        FirmwareUploader.compile(uploader, self._controller, self._firmware)
        run.assert_called_once()
        (command, *_), _ = run.call_args
        assert str(Path('firmware/folder/viper-ino')) in command
        assert all(isinstance(arg, str) for arg in command)

    def test_not_started(self, uploader, mocker):
        """Check that a CLI that cannot be launched is reported."""
        mocker.patch(f'{MODULE}.subprocess.run', side_effect=OSError)
        FirmwareUploader.compile(uploader, self._controller, self._firmware)
        uploader.on_arduino_cli_failed.assert_called_once()
        uploader.upload_finished.emit.assert_called_once_with()


class TestGetBoards:
    """Tests for the FirmwareUploader._get_boards method."""

    # pylint: disable=protected-access

    _board = {'matching_boards': [{'name': 'Arduino Micro'}],
              'port': {'address': 'COM3'}}
    _ports = [_board, {'port': {'address': 'COM1'}}]
    # {test id: output of the CLI}
    _outputs = {
        'before v1.0.0': _ports,
        'since v1.0.0': {'detected_ports': _ports},
        }

    def test_not_started(self, mocker):
        """Check that a CLI that cannot be launched is reported."""
        uploader = mocker.MagicMock()
        mocker.patch(f'{MODULE}.subprocess.run', side_effect=OSError)
        assert not FirmwareUploader._get_boards(uploader)
        uploader.on_arduino_cli_failed.assert_called_once()
        uploader.cli_failed.emit.assert_called_once_with()

    @parametrize(output=_outputs.values(), ids=_outputs)
    def test_output_format(self, output, mocker):
        """Check that boards are found also if the version is unknown."""
        uploader = mocker.MagicMock()
        uploader.get_installed_cli_version.return_value = '0.0.0'
        run = mocker.patch(f'{MODULE}.subprocess.run')
        run.return_value.stdout = json.dumps(output).encode('utf-8')
        assert FirmwareUploader._get_boards(uploader) == [self._board]
