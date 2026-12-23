"""Module ioarduinocli of viperleed.gui.measure.classes.

Defines the ArduinoCLI, ArduinoCLIInstaller, FirmwareArchiveUploader,
and FirmwareUploader classes that handle Arduino CLI and Arduino core
downloads and Arduino firmware upgrades.
The Arduino CLI is available from
https://github.com/arduino/arduino-cli/releases
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2024-04-03'
__license__ = 'GPLv3+'

# NOTES: best way to go to also rename Arduino Micro to ViPErLEED is
# to (1) create a copy of the boards.txt file that comes with the CLI
# AFTER installing the avr core (TODO: check where it is, see also the
# notex.txt file) -- call it boards.txt.ViPErLEED; (2) in boards.txt.ViPErLEED
# replace 'Arduino Micro' with 'ViPErLEED' (unless the file was already there)
# (3) rename boards.txt to boards.txt.bak, and boards.txt.ViPErLEED to
# boards.txt; (4) compile and upload; (5) undo no.3.

from collections import namedtuple
import json
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
from zipfile import ZipFile

from PyQt5 import QtCore as qtc

from viperleed.gui.measure import hardwarebase as base
from viperleed.gui.measure.classes import settings
from viperleed.gui.measure.classes.abc import QObjectWithError
from viperleed.gui.measure.classes.decorators import emit_default_faulty
from viperleed.gui.measure.classes.downloader import NetworkHelper
from viperleed.gui.measure.classes.settings import DefaultSettingsError

# pylint: disable=too-many-lines
# Makes sense to keep all the Arduino CLI handling in a single module


NOT_SET = '\u2014'
_MIN_CLI_VERSION = '0.19.0'
# Arduino cores that are required for operation. They can be
# installed via the FirmwareUpgradeDialog.
REQUIRED_CORES = ('arduino:avr', )

# Tags for the operating system and the processor architecture used
# in the names of the Arduino CLI release archives on GitHub, e.g.,
# arduino-cli_1.6.0_Linux_64bit.tar.gz. Keys are values of sys.platform
# and lower-case values of platform.machine(), respectively.
_CLI_OS_TAGS = {
    'darwin': 'macOS',
    'linux': 'Linux',
    'win32': 'Windows',
    }
_CLI_ARCH_TAGS = {
    'x86_64': '64bit',
    'amd64': '64bit',   # Windows
    'i386': '32bit',
    'i486': '32bit',
    'i586': '32bit',
    'i686': '32bit',
    'x86': '32bit',     # Windows
    'aarch64': 'ARM64',
    'arm64': 'ARM64',   # macOS, Windows
    'armv8l': 'ARMv7',  # 32-bit Linux on a 64-bit ARM processor
    'armv7l': 'ARMv7',
    'armv6l': 'ARMv6',
    }
# A 32-bit Linux may run on a 64-bit kernel, in which case
# platform.machine() reports the 64-bit architecture of the kernel.
_CLI_ARCH_TAGS_32BIT_LINUX = {'64bit': '32bit', 'ARM64': 'ARMv7'}
# Processor architecture of the Arduino CLI executables for Linux, as
# stored in the e_machine field of their header (ELF format).
_CLI_ELF_MACHINES = {
    'Linux_32bit': 3,    # EM_386
    'Linux_64bit': 62,   # EM_X86_64
    'Linux_ARM64': 183,  # EM_AARCH64
    'Linux_ARMv6': 40,   # EM_ARM
    'Linux_ARMv7': 40,   # EM_ARM
    }


# FirmwareVersionInfo represents the selected firmware that
# is to be uploaded to the selected controller. It is used
# when detecting firmware in the FirmwareUpgradeDialog and
# when uploading firmware with the FirmwareUploader
FirmwareVersionInfo = namedtuple('FirmwareVersionInfo',
                                 ('folder_name', 'version', 'path'))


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
            subprocess.run(['arduino-cli', '-h'], check=True)
        except (FileNotFoundError, subprocess.CalledProcessError):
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
            The version of the Arduino CLI.
        """
        try:
            cli = str(self.get_arduino_cli())
        except FileNotFoundError:
            return '0.0.0'

        try:
            ver_json = subprocess.run([cli, 'version', '--format', 'json'],
                                      capture_output=True, check=True)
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
            cores_json = subprocess.run(
                [cli, 'core', 'list', '--format', 'json'],
                capture_output=True, check=True
                )
        except subprocess.CalledProcessError as err:
            self.on_arduino_cli_failed(err)
            raise

        cores = json.loads(cores_json.stdout)
        # Check if the version is at least 1.0.0, as older
        # versions do not contain the cores in another dict.
        version = self.get_installed_cli_version()
        if version >= '1.0.0':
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


class ArduinoCLIInstaller(ArduinoCLI):
    """Worker that handles downloads in another thread."""

    # Emitted when downloading and installing the Arduino CLI, cores and
    # libraries. Sent boolean is true when the full installation
    # succeeded.
    cli_installation_finished = qtc.pyqtSignal(bool)

    # Emitted with a value that is indicative of how much of
    # the currently running process has been completed.
    progress_occurred = qtc.pyqtSignal(int)

    # Emitted if requests must be installed in order
    # to be able to download the Arduino CLI.
    requests_module_not_found = qtc.pyqtSignal()

    def __init__(self, parent=None):
        """Initialise the Arduino CLI downloader."""
        super().__init__(parent=parent)
        self._downloader = NetworkHelper(parent=self)
        self._downloader.download_failed.connect(self._on_download_failed,
                                                 type=qtc.Qt.UniqueConnection)
        self._downloader.requests_module_not_found.connect(
            self._on_requests_module_not_found, type=qtc.Qt.UniqueConnection
            )
        # _archive_name is the name of the OS specific Arduino
        # CLI version that has to be downloaded from github for
        # installation. It is determined automatically before
        # downloading the CLI. It is also the file name of the
        # zipped CLI.
        self._archive_name = ''
        # Whenever an error occurs perform _on_install_failed.
        self.error_occurred.connect(self._on_install_failed,
                                    type=qtc.Qt.UniqueConnection)

    @qtc.pyqtSlot()
    def get_arduino_cli_from_git(self):
        """Obtain the latest version of Arduino CLI from GitHub.

        Download and extract the latest version of the Arduino
        command-line interface executables for the current operating
        system and processor architecture asynchronously and upgrade
        libraries/cores. First the required CLI version is detected,
        then it is downloaded from github. When the installation is
        finished, or has failed, the cli_installation_finished signal
        is emitted.

        Emits
        -----
        progress_occurred
            Emitted at the beginning to signal the start of the
            Arduino CLI installation/upgrade process.
        """
        self.progress_occurred.emit(0)
        url = 'https://api.github.com/repos/arduino/arduino-cli/releases/latest'
        base.safe_connect(self._downloader.download_finished,
                          self._download_newest_cli,
                          type=qtc.Qt.UniqueConnection)
        base.safe_disconnect(self._downloader.download_finished,
                             self._install_arduino_cli)
        self._downloader.download(url)

    def moveToThread(self, thread):     # pylint: disable=invalid-name
        """Move self and self._downloader to thread."""
        super().moveToThread(thread)
        self._downloader.moveToThread(thread)

    @qtc.pyqtSlot(bytes)
    def _download_newest_cli(self, data):
        """Download newest version of Arduino CLI from github.

        Download newest version of the CLI for the OS if it doesn't
        match the currently installed version, or if the installed
        CLI was built for another processor architecture. Downloading
        the CLI is skipped if it is already installed.

        Parameters
        ----------
        data : bytes
            Contains the newest CLI version names and download
            urls for these CLIs for various platforms.

        Emits
        -----
        progress_occurred
            Emitted after downloading version data, extracting version
            data, and getting installed version. Last emit is either
            done immediately if installed version matches the newest
            available version, or after initiating download of newest
            version if installed version is outdated or was built for
            another processor architecture.
        error_occurred(ViPErLEEDFirmwareError.ERROR_NO_SUITABLE_CLI)
            If there is no precompiled Arduino CLI for the
            operating system and processor architecture.
        error_occurred(ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED)
            If converting the downloaded Arduino CLI version data to
            json failed.
        cli_installation_finished(False)
            If any error_occurred.
        """
        base.safe_disconnect(self._downloader.download_finished,
                             self._download_newest_cli)

        platform_tag = _get_cli_platform_tag()
        if not platform_tag:
            self.emit_error(ViPErLEEDFirmwareError.ERROR_NO_SUITABLE_CLI)
            return

        self.progress_occurred.emit(10)

        try:
            info = json.loads(data.decode('utf-8'))
        except (UnicodeDecodeError, json.JSONDecodeError):
            self.emit_error(ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED)
            return

        asset, newest_version = _find_cli_archive(info['assets'], platform_tag)
        if not asset:
            self.emit_error(ViPErLEEDFirmwareError.ERROR_NO_SUITABLE_CLI)
            return
        url_latest = asset['browser_download_url']
        self._archive_name = asset['name']
        self.progress_occurred.emit(15)

        # Check the architecture first: a CLI built for
        # another one may not even run to tell its version.
        if (self._is_cli_built_for(platform_tag)
                and newest_version == self.get_installed_cli_version()):
            self.progress_occurred.emit(60)
            self._install_and_upgrade_cores()
            return

        # For the second-stage download, rewire the handlers
        base.safe_connect(self._downloader.download_finished,
                          self._install_arduino_cli,
                          type=qtc.Qt.UniqueConnection)
        self._downloader.download(url_latest)
        self.progress_occurred.emit(25)

    def _install_and_upgrade_cores(self):
        """Download AVR core and upgrade existing cores and libraries.

        Emits
        -----
        progress_occurred
            Emitted after the Arduino cores have been installed and
            after the cores and libraries have been upgraded.
        cli_installation_finished(True)
            If the installation succeeded.
        """
        self._install_arduino_core('arduino:avr')
        self.progress_occurred.emit(80)
        self._upgrade_arduino_cores_and_libraries()
        self.progress_occurred.emit(100)
        self.cli_installation_finished.emit(True)

    @qtc.pyqtSlot(bytes)
    def _install_arduino_cli(self, data):
        """Extract downloaded Arduino CLI from .zip archive.

        Parameters
        ----------
        data : bytes
            The zipped Arduino CLI.

        Emits
        -----
        progress_occurred
            Emitted after newest CLI version has been downloaded
            and after it has been installed.
        error_occurred(ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED)
            If unpacking the .zip archive failed.
        cli_installation_finished(False)
            If any error_occurred.
        """
        base.safe_disconnect(self._downloader.download_finished,
                             self._install_arduino_cli)
        self.progress_occurred.emit(40)
        with open(self.base_path / self._archive_name, 'wb') as archive:
            archive.write(data)
        try:
            shutil.unpack_archive(self.base_path / self._archive_name,
                                  self.base_path)
        except shutil.ReadError:
            self.emit_error(ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED)
            return

        # self._archive_name is no longer needed.
        self._archive_name = ''
        self.progress_occurred.emit(60)
        self._install_and_upgrade_cores()

    def _install_arduino_core(self, core_name):                                # TODO: add progress bar
        """Install a given core to the Arduino CLI.

        Parameters
        ----------
        core_name : str
            Should be one of the Arduino core names (e.g., arduino:avr).

        Emits
        -----
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND)
            If the Arduino CLI was not found.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_FAILED)
            If installing the Arduino cores failed. This might
            mean that core_name is not a known core.
        cli_installation_finished(False)
            If any error_occurred.
        """
        try:
            cli = str(self.get_arduino_cli())
        except FileNotFoundError:
            self.emit_error(
                ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND,
                self.base_path
                )
            return

        try:
            subprocess.run([cli, 'core', 'install', core_name],
                           capture_output=True, check=True)
        except subprocess.CalledProcessError as err:
            self.on_arduino_cli_failed(err)

    def _is_cli_built_for(self, platform_tag):
        """Return whether the CLI in self.base_path suits platform_tag.

        Only the processor architecture of Linux executables is checked.
        On Windows and macOS, the Arduino CLI installs the same AVR
        tools, irrespective of the architecture it was built for.

        An Arduino CLI that is available system-wide is not considered,
        as downloading only replaces the one in self.base_path.

        Parameters
        ----------
        platform_tag : str
            The '<OS>_<architecture>' of this system, as returned by
            _get_cli_platform_tag().

        Returns
        -------
        built_for_platform : bool
            False only if the CLI is known to be built for another
            architecture. True also if there is no CLI, or if its
            architecture cannot be determined.
        """
        expected_machine = _CLI_ELF_MACHINES.get(platform_tag)
        if expected_machine is None:
            return True
        try:  # pylint: disable=too-many-try-statements  # OK with open
            with (self.base_path / 'arduino-cli').open('rb') as cli:
                header = cli.read(20)
        except OSError:
            return True
        if not header.startswith(b'\x7fELF'):
            return True
        # All supported architectures are little endian
        return int.from_bytes(header[18:20], 'little') == expected_machine

    @qtc.pyqtSlot()
    def _on_download_failed(self):
        """Emit error occurred."""
        self.emit_error(ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED)

    @qtc.pyqtSlot()
    def _on_requests_module_not_found(self):
        """Notify user that requests must be installed."""
        self.requests_module_not_found.emit()
        self._on_install_failed()

    @qtc.pyqtSlot(tuple)
    def _on_install_failed(self, *_):
        """Installation of Arduino CLI failed."""
        self.cli_installation_finished.emit(False)

    @qtc.pyqtSlot()
    def _upgrade_arduino_cores_and_libraries(self):
        """Upgrade the outdated cores and libraries.

        Emits
        -----
        progress_occurred
            Emitted after cores and libraries have been updated.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND)
            If the Arduino CLI was not found.
        error_occurred(ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED)
            If the update method of the CLI failed. This may mean the
            internet connection may have an issue.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_FAILED)
            If the Arduino CLI failed at upgrading the Arduino CLI.
            In this case the issue should not be the internet as the
            update succeeded. The Arduino CLI might be broken.
        cli_installation_finished(False)
            If any error_occurred.
        """
        try:
            cli = str(self.get_arduino_cli())
        except FileNotFoundError:
            self.emit_error(
                ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND,
                self.base_path
                )
            return

        try:
            subprocess.run([cli, 'update'], capture_output=True, check=True)
        except subprocess.CalledProcessError:
            self.emit_error(ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED)
            return

        self.progress_occurred.emit(90)

        try:
            subprocess.run([cli, 'upgrade'], capture_output=True, check=True)
        except subprocess.CalledProcessError as err:
            self.on_arduino_cli_failed(err)


class FirmwareUploader(ArduinoCLI):
    """Worker that handles firmware uploads in another thread."""

    # Emitted when the upload of firmware to the controller is finished
    # or when it has failed.
    upload_finished = qtc.pyqtSignal()

    # Emitted when the Arduino CLI fails.
    cli_failed = qtc.pyqtSignal()

    # Emitted after connected controllers have been detected. Carries
    # with it the connected ViPErLEED controllers.
    controllers_detected = qtc.pyqtSignal(dict)

    # Emitted with a value that is indicative of how much of
    # the currently running process has been completed.
    progress_occurred = qtc.pyqtSignal(int)

    def _check_missing_cores(self):
        """Return the necessary cores that are missing.

        Returns
        -------
        missing : list of str
            List of the missing cores.
        """
        cores = self.get_installed_cores()

        missing_cores = []
        for required_core in REQUIRED_CORES:
            if not any(core['id'] == required_core for core in cores):
                missing_cores.append(required_core)
        return missing_cores

    def _controller_missing(self, port):
        """Return whether there is no controller on the given port.

        Returns
        -------
        missing : bool
            True if the controller is not present.

        Emits
        -----
        error_occurred(ViPErLEEDFirmwareError.ERROR_CONTROLLER_NOT_FOUND)
            If there was no available controller on the given port.
        controllers_detected(available_ctrls)
            If the controller is indeed missing, the remaining
            controllers are emitted.
        """
        available_ctrls = self.get_viperleed_hardware(False)
        selected_ctrl_exists = any(self.ctrls_with_port(available_ctrls, port))
        if selected_ctrl_exists:
            return False
        self.emit_error(ViPErLEEDFirmwareError.ERROR_CONTROLLER_NOT_FOUND,
                        port)
        self.controllers_detected.emit(available_ctrls)
        return True

    @emit_default_faulty
    def _detect_controllers(self):
        """Detect and return controllers."""
        return base.get_devices('controller')

    def _extract_board_data(self, boards):
        """Extract matching board data from an Arduino CLI board list.

        Parameters
        ----------
        boards : Sequence of dicts
            A Sequence that contains each board as a dict.
            Each dict representing a controller should
            have the following {key: value} pairs:
            'matching_boards' : list of dict
                Holds the board name and the fully qualified board name.
            'port' : dict
                Holds information about the port, most importantly the
                address.

        Returns
        -------
        ctrl_dict : dict
            A dict of the detected Arduino Micro boards containing dicts
            with information about the controllers. keys are unique
            names of the detected controllers, including their address,
            with format '<controller name> (<address>)'. Values are
            dictionaries with the following {key: value} pairs:
            'port': str
                COM port address
            'name': str
                Board name
            'fqbn': str
                Fully qualified board name
            'version': str
                NOT_SET
        """
        viperleed_names = ('ViPErLEED', 'Arduino Micro')
        board_names = [b['matching_boards'][0]['name'] for b in boards]
        viper_boards = []
        ctrl_dict = {}

        for name in viperleed_names:
            for board, board_name in zip(boards, board_names):
                if name in board_name:
                    viper_boards.append(board)

        for board in viper_boards:
            port = board['port']['address']
            board = board['matching_boards'][0]
            name = board['name']
            ctrl = f'{name} ({port})'
            ctrl_dict[ctrl] = {
                'port': port,
                'name': name,
                'fqbn': board['fqbn'],
                'version': NOT_SET,
                }
        return ctrl_dict

    def _get_boards(self):
        """Get a list of the available Arduino boards.

        Returns
        -------
        boards : list of dicts
            A list that contains each matching board as a dict.
            Each dict representing a controller has the following
            {key: value} pairs:
            'matching_boards' : list of dict
                Holds the board name and the fully qualified board name.
            'port' : dict
                Holds information about the port, most importantly the
                address.

        Emits
        -----
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND)
            If the Arduino CLI was not found.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_FAILED)
            If the Arduino CLI failed to detect the connected boards.
        cli_failed()
            If the Arduino CLI process failed.
        """
        try:
            cli = str(self.get_arduino_cli())
        except FileNotFoundError:
            self.emit_error(
                ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND,
                self.base_path
                )
            self.cli_failed.emit()
            return []

        try:
            boards_json = subprocess.run(
                [cli, 'board', 'list', '--format', 'json'],
                capture_output=True, check=True
                )
        except subprocess.CalledProcessError as err:
            self.on_arduino_cli_failed(err)
            self.cli_failed.emit()
            return []
        boards = json.loads(boards_json.stdout)
        # Check if the version is at least 1.0.0, as older
        # versions do not contain the boards in another dict.
        version = self.get_installed_cli_version()
        if version >= '1.0.0':
            boards = boards['detected_ports']
        return [b for b in boards if 'matching_boards' in b]

    @qtc.pyqtSlot(dict, FirmwareVersionInfo)
    def compile(self, selected_ctrl, firmware):
        """Compile firmware and upload it to the specified board.

        Parameters
        ----------
        selected_ctrl : dict
            A dict representing the selected controller. It contains the
            controller name, COM port, and fully qualified board name.
        firmware : FirmwareVersionInfo
            A namedtuple representing the selected firmware that is
            to be uploaded to the selected controller. Contains the
            path from where the firmware is taken.

        Emits
        -----
        progress_occurred
            Emitted at the start, after checking if all required Arduino
            cores are installed, after checking if the selected
            controller is present, after uploading the firmware, and
            at the end.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND)
            If the Arduino CLI was not found.
        error_occurred(ViPErLEEDFirmwareError.ERROR_CORE_NOT_FOUND)
            If a required Arduino core was missing.
        error_occurred(ViPErLEEDFirmwareError.ERROR_CONTROLLER_NOT_FOUND)
            If there was no available controller on the given port.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_FAILED)
            If the Arduino CLI failed to upload the selected
            firmware to the controller.
        controllers_detected(available_ctrls)
            If the requested controller was no longer present.
            Contains the detected controllers.
        cli_failed()
            If any Arduino CLI process failed, or if a required Arduino
            core was missing.
        upload_finished()
            Emitted if the selected controller was no longer connected
            when trying upload the firmware, or if the upload was
            successful.
        """
        self.progress_occurred.emit(0)
        try:
            cli = str(self.get_arduino_cli())
        except FileNotFoundError:
            self.emit_error(
                ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND,
                self.base_path
                )
            self.cli_failed.emit()
            return

        # Check if the required cores are among the installed cores.
        try:
            missing_cores = self._check_missing_cores()
        except(subprocess.CalledProcessError, FileNotFoundError):
            self.cli_failed.emit()
            return
        if missing_cores:
            self.emit_error(ViPErLEEDFirmwareError.ERROR_CORE_NOT_FOUND,
                            missing_cores)
            self.cli_failed.emit()
            return
        self.progress_occurred.emit(10)

        # Check if the selected controller is present at all.
        if self._controller_missing(selected_ctrl['port']):
            self.upload_finished.emit()
            return
        self.progress_occurred.emit(20)

        firmware_file = firmware.path / firmware.folder_name / 'viper-ino'
        lib_root = firmware.path / firmware.folder_name / 'lib'

        argv = ('compile',
                '--clean',  # Remove compiled binary when done
                '--fqbn', selected_ctrl['fqbn'],
                firmware_file,
                # Also upload to board after compilation
                '--upload', '--port', selected_ctrl['port'],
                '--library', str(lib_root))

        # subprocess.run([cli, *argv, '--verbose'], capture_output=True, check=True) TODO: track upload progress and adjust progress bar accordingly
        try:
            subprocess.run([cli, *argv], capture_output=True, check=True)
        except subprocess.CalledProcessError as err:
            self.on_arduino_cli_failed(err)
            # No return here to ensure that buttons are enabled and
            # tmp folder (in FirmwareArchiveUploader) is removed.

        # Update controller list
        self.progress_occurred.emit(80)
        self.get_viperleed_hardware(True)
        self.progress_occurred.emit(100)
        self.upload_finished.emit()

    @qtc.pyqtSlot(bool)
    def get_viperleed_hardware(self, detect_viperino):
        """Return a dict of the ViPErLEED Arduino boards.

        In fact, it returns all the ViPErLEED as well as Arduino Micro
        boards.

        Parameters
        ----------
        detect_viperino : bool
            If True, a check, whether the detected boards already have
            ViPErLEED firmware installed, will be performed. viperino
            controllers are renamed to their respective unique name
            in the returned dict and their firmware version is set. If
            detect_viperino is False, then the controllers_detected
            signal will not be emitted after a successful controller
            detection. If no controllers were detected, the signal is
            emitted with an empty dict to force a reset of the
            displayed controllers on the dialog side.

        Returns
        -------
        ctrl_dict : dict
            A dict of the detected Arduino Micro boards containing dicts
            with information about the controllers. keys are unique
            names of the detected controllers, including their address,
            with format '<controller name> (<address>)'. Values are
            dictionaries with the following {key: value} pairs:
            'port': str
                COM port address
            'name': str
                Board name
            'fqbn': str
                Fully qualified board name
            'version': hardwarebase.Version or str
                Firmware version of the device, if the information is
                available, otherwise str

        Emits
        -----
        controllers_detected(ctrl_dict)
            Contains the detected ViPErLEED controllers. Emitted if
            detect_viperino is True or if no boards have been detected.
        """
        boards = self._get_boards()
        ctrl_dict = {}

        if not boards:
            self.controllers_detected.emit(ctrl_dict)
            return ctrl_dict

        # Get all available Arduino Micro controllers.
        ctrl_dict = self._extract_board_data(boards)

        if not detect_viperino:
            return ctrl_dict

        # Detect ViPErLEED controllers.
        try:
            controllers = self._detect_controllers()
        except DefaultSettingsError:
            controllers = {}

        for name, (cls, info) in controllers.items():
            port = info.more.get('address')
            ctrl = next(self.ctrls_with_port(ctrl_dict, port), None)
            if not ctrl:
                continue
            ctrl_dict[ctrl]['version'] = info.more.get('firmware', NOT_SET)
            if not getattr(cls, 'box_id', None):
                continue
            # Notice the -2: the last two entries in name are the
            # serial number and the '(COM<port>)' bits, which we
            # don't need.
            ctrl_dict[ctrl]['name'] = '_'.join(name.split()[:-2])
            ctrl_dict[name] = ctrl_dict.pop(ctrl)

        self.controllers_detected.emit(ctrl_dict)
        return ctrl_dict

    @staticmethod
    def ctrls_with_port(ctrls, port):
        """Return a generator selecting the controllers with given port.

        Parameters
        ----------
        ctrls : dict
            A dictionary of controllers.
        port : str
            The desired COM port.

        Returns
        -------
        generator
            The controllers at the desired port.
        """
        return (ctrl for ctrl, ctrl_dict in ctrls.items()
                if ctrl_dict.get('port') == port)


class FirmwareArchiveUploader(FirmwareUploader):
    """Worker that handles archived firmware uploads in another thread."""

    @qtc.pyqtSlot(dict, FirmwareVersionInfo)
    def compile(self, selected_ctrl, firmware):
        """Extract and compile viper-ino for the specified board.

        Parameters
        ----------
        selected_ctrl : dict
            A dict representing the selected controller. It contains the
            controller name, COM port, and fully qualified board name.
        firmware : FirmwareVersionInfo
            A namedtuple representing the selected firmware that is
            to be uploaded to the selected controller. Contains the
            path from where the firmware is taken.

        Emits
        -----
        progress_occurred
            Emitted at the start, after extracting the firmware, after
            checking if all required Arduino cores are installed, after
            checking if the selected controller is present, after
            uploading the firmware, and at the end.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_NOT_FOUND)
            If the Arduino CLI was not found.
        error_occurred(ViPErLEEDFirmwareError.ERROR_CORE_NOT_FOUND)
            If a required Arduino core was missing.
        error_occurred(ViPErLEEDFirmwareError.ERROR_CONTROLLER_NOT_FOUND)
            If there was no available controller on the given port.
        error_occurred(ViPErLEEDFirmwareError.ERROR_ARDUINO_CLI_FAILED)
            If the Arduino CLI failed to upload the selected
            firmware to the controller.
        controllers_detected(available_ctrls)
            If the requested controller was no longer present.
            Contains the detected controllers.
        cli_failed()
            If the Arduino CLI process failed, or if a required Arduino
            core was missing.
        upload_finished()
            Emitted if the selected controller was no longer connected
            when trying upload the firmware, or if the upload was
            successful.
        """
        # The folder to which the selected archive is extracted.
        tmp_path = firmware.path.parent / 'tmp_'
        with ZipFile(firmware.path) as firmware_zip:
            firmware_zip.extractall(tmp_path)
        self.progress_occurred.emit(5)
        firmware = firmware._replace(path=tmp_path)
        super().compile(selected_ctrl, firmware)
        shutil.rmtree(tmp_path)


def _find_cli_archive(assets, platform_tag):
    """Return the Arduino CLI release archive for a platform.

    Parameters
    ----------
    assets : Sequence of dict
        The 'assets' of an Arduino CLI release, as returned by the
        GitHub API. Each asset has (at least) a 'name' key.
    platform_tag : str
        The '<OS>_<architecture>' part of the archive name, as
        returned by _get_cli_platform_tag().

    Returns
    -------
    asset : dict or None
        The asset of the .zip or .tar.gz archive of the Arduino CLI
        for platform_tag. Installers (e.g., .msi, .deb) and any other
        files are never returned. None if there is no such archive.
    version : str
        The version of the Arduino CLI in the archive. An empty
        string if there is no archive for platform_tag.
    """
    archive_name = re.compile(
        rf'arduino-cli_(?P<version>[^_]+)_{re.escape(platform_tag)}'
        r'\.(zip|tar\.gz)',
        re.IGNORECASE,  # In case the naming convention changes
        )
    for asset in assets:
        match_ = archive_name.fullmatch(asset['name'])
        if match_:
            return asset, match_['version']
    return None, ''


def _get_cli_platform_tag():
    """Return the platform part of the name of a suitable CLI archive.

    The Arduino CLI installs compilers and upload tools (e.g., avrdude)
    built for its own processor architecture. On Linux, these tools run
    only if the system libraries for that architecture are installed.
    For example, the tools installed by a 32-bit Arduino CLI do not run
    on a 64-bit Linux that lacks the 32-bit system libraries. Hence, the
    Arduino CLI must match both the operating system and the processor
    architecture.

    Returns
    -------
    platform_tag : str
        The '<OS>_<architecture>' part of the name of the Arduino CLI
        release archive suitable for this system (e.g., 'Linux_64bit').
        An empty string if no precompiled Arduino CLI is available for
        this system.
    """
    os_tag = _CLI_OS_TAGS.get(sys.platform)
    arch_tag = _CLI_ARCH_TAGS.get(platform.machine().lower())
    if not os_tag or not arch_tag:
        return ''
    # A 32-bit Python means that the system libraries are 32 bit,
    # even if platform.machine() reports a 64-bit kernel.
    # pylint: disable-next=magic-value-comparison
    if os_tag == 'Linux' and sys.maxsize <= 2**32:
        arch_tag = _CLI_ARCH_TAGS_32BIT_LINUX.get(arch_tag, arch_tag)
    return f'{os_tag}_{arch_tag}'
