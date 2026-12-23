"""Module cli of viperleed.gui.measure.classes.ioarduinocli.

Defines the ArduinoCLI class, the base class for all objects that use
the Arduino command-line interface, and the errors that may occur when
using it.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2024-04-03'
__license__ = 'GPLv3+'

import json
from pathlib import Path
import subprocess
import sys

from PyQt5 import QtCore as qtc

from viperleed.gui.measure import hardwarebase as base
from viperleed.gui.measure.classes import settings
from viperleed.gui.measure.classes.abc import QObjectWithError

_MIN_CLI_VERSION = '0.19.0'


class ViPErLEEDFirmwareError(base.ViPErLEEDErrorEnum):
    """Errors related to the FirmwareUpgradeDialog."""

    ERROR_CONTROLLER_NOT_FOUND = (
        500,
        'Controller at port {} is no longer connected. Try re-plugging it.'
        )
    ERROR_ARDUINO_CLI_NOT_FOUND = (
        501,
        'The Arduino command-line interface was not found in {}. Make sure the '
        'Arduino CLI is installed before trying to detect any devices or '
        'uploading firmware.'
        )
    ERROR_INSTALL_FAILED = (
        502,
        'Failed to download and install the latest Arduino CLI. Make sure the '
        'PC is connected to the internet.'
        )
    ERROR_NO_SUITABLE_CLI = (
        503,
        'Could not find a suitable precompiled version of the Arduino CLI. '
        'You may have to compile from the source at '
        'https://github.com/arduino/arduino-cli'
        )
    ERROR_ARDUINO_CLI_FAILED = (
        504,
        'The Arduino CLI failed. Try to reinstall it. '
        'Return code={}. The error was: {}'
        )
    ERROR_CORE_NOT_FOUND = (
        505,
        'The installed Arduino CLI version is missing the required core(s) {}. '
        'Press "Upgrade Arduino CLI" to install the required core.'
        )


class ArduinoCLI(QObjectWithError):
    """Base class that looks for the Arduino CLI in the file system."""

    # Emitted after the check whether the Arduino CLI is installed.
    # Two bool values, the first one is true if a CLI version is
    # installed, the second one is true if the CLI version is too old.
    cli_found = qtc.pyqtSignal(bool, bool)

    def __init__(self, parent=None):
        """Initialise the Arduino CLI getter."""
        super().__init__(parent=parent)
        self.base_path = Path().resolve() / 'hardware/arduino/arduino-cli'
        self.update_cli_path_from_settings()

    def get_arduino_cli(self):
        """Pick the correct Arduino CLI tool.

        The choice is based on the current operating system.

        Returns
        -------
        arduino_cli : Path
            Path to correct executable

        Raises
        ------
        FileNotFoundError
            If the Arduino CLI was not found.
        """
        # See if, by chance, it is available system-wide
        try:
            run_arduino_cli('arduino-cli', '-h')
        except subprocess.CalledProcessError:
            # Not available, or it does not run on this system
            pass
        else:
            return Path('arduino-cli')

        # Look for the executable in the arduino-cli subfolder
        try:
            self.base_path.mkdir()
        except FileExistsError:
            # folder is there, it may contain the executable
            pass
        else:
            raise FileNotFoundError('Arduino CLI not found')

        # See if there is the correct executable in arduino-cli
        arduino_cli = self.base_path / 'arduino-cli'
        if 'win' in sys.platform and 'darwin' not in sys.platform:
            arduino_cli = arduino_cli.with_suffix('.exe')
        if not arduino_cli.is_file():
            raise FileNotFoundError('Arduino CLI not found')
        return arduino_cli

    def get_installed_cli_version(self):
        """Detect version of installed Arduino CLI.

        Returns
        -------
        version : str
            The version of the Arduino CLI. '0.0.0' if the Arduino CLI
            is not installed or if it does not run on this system.
        """
        try:
            cli = str(self.get_arduino_cli())
        except FileNotFoundError:
            return '0.0.0'

        try:
            ver_json = run_arduino_cli(cli, 'version', '--format', 'json')
        except subprocess.CalledProcessError:
            return '0.0.0'
        ver = json.loads(ver_json.stdout)
        return ver['VersionString']

    def get_installed_cores(self):
        """Detect installed Arduino CLI cores.

        Returns
        -------
        cores : list of dict
            The installed Arduino CLI cores. Each core is represented
            by a dict. The key 'id' of each dict returns the core name.
            Each item contains the following {key: value} pairs:
            'id': str
                qualified name of the core
            'installed': str
                Version currently installed
            'latest': str
                Latest version available
            'name': str
                Descriptive name of core
            'maintainer': str
                Maintainer of the core code
            'website': str
                Url of the maintainer
            'email': str
                Email address of the maintainer
            'boards': list of dict
                List of Arduino boards that use this core.
                Each board is represented as a dict.

        Raises
        ------
        FileNotFoundError
            If the Arduino CLI was not found.
        subprocess.CalledProcessError
            If the Arduino CLI failed to detect installed cores.

        Emits
        -----
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND)
            If the Arduino CLI was not found.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_FAILED)
            If the Arduino CLI failed to detect installed cores.
        """
        try:
            cli = str(self.get_arduino_cli())
        except FileNotFoundError:
            self.emit_error(
                ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND,
                self.base_path,
                )
            raise

        try:
            cores_json = run_arduino_cli(cli, 'core', 'list',
                                         '--format', 'json')
        except subprocess.CalledProcessError as err:
            self.on_arduino_cli_failed(err)
            raise

        cores = json.loads(cores_json.stdout)
        # Versions since 1.0.0 contain the cores in another dict. Do not
        # rely on the version, as the CLI may fail when asked for it.
        if isinstance(cores, dict):
            cores = cores['platforms']
        return cores

    @qtc.pyqtSlot()
    def is_cli_installed(self):
        """Check if Arduino CLI is installed.

        Emits
        -----
        cli_found(bool, bool)
            Whether the Arduino CLI was found on the PC and whether
            the CLI needs to be updated to be compatible with the
            package.
        """
        try:
            self.get_arduino_cli()
        except FileNotFoundError:
            self.cli_found.emit(False, True)
            return
        version = self.get_installed_cli_version()
        # Check if the version is at least 0.19.0, as older versions
        # are not compatible with the FirmwareUploader. We need the
        # keyword matching_boards in the dictionary containing the
        # detected boards.
        self.cli_found.emit(True, version < _MIN_CLI_VERSION)

    def on_arduino_cli_failed(self, err):
        """Report an Arduino CLI process failure."""
        self.emit_error(
            ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_FAILED,
            err.returncode,
            err.stderr.decode()
            )

    @qtc.pyqtSlot()
    def update_cli_path_from_settings(self):
        """Read the base path for the CLI from system settings."""
        path_getter = settings.SystemSettings()
        cli_path = path_getter.get('PATHS', 'arduino_cli', fallback=None)
        if cli_path:
            self.base_path = Path(cli_path)


def run_arduino_cli(cli, *args):
    """Run an Arduino CLI executable and wait for it to finish.

    Parameters
    ----------
    cli : Path or str
        The executable.
    *args : str
        The command-line arguments for cli.

    Returns
    -------
    process : subprocess.CompletedProcess
        The finished process, with its output as bytes.

    Raises
    ------
    subprocess.CalledProcessError
        If cli failed, or if it cannot be launched at all. The latter
        happens, e.g., if cli is damaged, blocked by the system, or
        needs a newer Windows version. In this case, stderr is the
        reason given by the operating system.
    """
    command = [str(cli), *args]
    try:
        return subprocess.run(command, capture_output=True, check=True)
    except OSError as err:
        raise subprocess.CalledProcessError(
            err.errno, command, stderr=str(err).encode()
            ) from err
