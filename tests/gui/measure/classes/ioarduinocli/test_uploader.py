"""Tests for module uploader of viperleed.gui.measure.classes.ioarduinocli."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

from pathlib import Path

from pytest_cases import fixture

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
