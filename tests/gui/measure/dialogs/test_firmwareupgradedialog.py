"""Tests for module firmwareupgradedialog of viperleed.gui.measure.dialogs."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.gui.measure.dialogs.firmwareupgradedialog import (
    FirmwareUpgradeDialog,
    )


MODULE = 'viperleed.gui.measure.dialogs.firmwareupgradedialog'


class TestInstallationFinished:
    """Tests for enabling widgets after installing the Arduino CLI."""

    # pylint: disable=protected-access

    # {test id: (whether there is a CLI, whether it is outdated)}
    _unusable = {
        'none': (False, True),
        'outdated': (True, True),
        }

    @fixture(name='dialog')
    def fixture_dialog(self, mocker):
        """Return a fake FirmwareUpgradeDialog."""
        return mocker.MagicMock()

    @fixture(name='invoke')
    def fixture_invoke(self, mocker):
        """Return a fake for calling methods in another thread."""
        return mocker.patch(f'{MODULE}._INVOKE')

    def test_connected(self, dialog):
        """Check that the dialog reacts to the end of an installation."""
        FirmwareUpgradeDialog._connect(dialog)
        finished = dialog._downloader.cli_installation_finished
        finished.connect.assert_called_once_with(
            dialog._on_installation_finished
            )

    def test_failed(self, dialog, invoke):
        """Check that a CLI is searched before enabling any widget."""
        FirmwareUpgradeDialog._on_installation_finished(dialog, False)
        dialog._on_cli_done.assert_called_once_with(False)
        dialog._downloader.cli_found.connect.assert_called_once()
        invoke.assert_called_once_with(dialog._downloader, 'is_cli_installed')

    def test_successful(self, dialog, invoke):
        """Check that widgets are enabled right away."""
        FirmwareUpgradeDialog._on_installation_finished(dialog, True)
        dialog._on_cli_done.assert_called_once_with(True)
        invoke.assert_not_called()

    @parametrize(found=_unusable.values(), ids=_unusable)
    def test_unusable_cli(self, found, dialog):
        """Check that widgets stay disabled without a suitable CLI."""
        FirmwareUpgradeDialog._enable_if_cli_usable(dialog, *found)
        dialog._on_cli_done.assert_not_called()

    def test_usable_cli(self, dialog):
        """Check that a failed upgrade of a working CLI is harmless."""
        FirmwareUpgradeDialog._enable_if_cli_usable(dialog, True, False)
        dialog._on_cli_done.assert_called_once_with(True)
        dialog._downloader.cli_found.disconnect.assert_called_once_with(
            dialog._enable_if_cli_usable
            )
