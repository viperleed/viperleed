"""Module installer of viperleed.gui.measure.classes.ioarduinocli.

Defines the ArduinoCLIInstaller class that handles
downloads of the Arduino CLI and of Arduino cores.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2024-04-03'
__license__ = 'GPLv3+'

import json
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import zipfile
import zlib

from PyQt5 import QtCore as qtc

from viperleed.gui.measure import hardwarebase as base
from viperleed.gui.measure.classes.downloader import NetworkHelper

from .cli import ArduinoCLI
from .cli import ViPErLEEDFirmwareError
from .cli import run_arduino_cli

# Exceptions that may be raised when storing and unpacking the archive
# with the Arduino CLI, especially if its download was incomplete.
_ARCHIVE_ERRORS = (
    EOFError,      # Truncated .tar.gz
    OSError,       # Includes shutil.ReadError
    RuntimeError,  # .zip that seems encrypted or has unknown compression
    tarfile.TarError,
    zipfile.BadZipFile,
    zlib.error,
    )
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

        Stop at the first step that fails.

        Emits
        -----
        progress_occurred
            Emitted after the Arduino cores have been installed and
            after the cores and libraries have been upgraded.
        error_occurred
            If any of the steps failed.
        cli_installation_finished(True)
            If the installation succeeded.
        cli_installation_finished(False)
            If any error_occurred.
        """
        if not self._install_arduino_core('arduino:avr'):
            return
        self.progress_occurred.emit(80)
        if not self._upgrade_arduino_cores_and_libraries():
            return
        self.progress_occurred.emit(100)
        self.cli_installation_finished.emit(True)

    @qtc.pyqtSlot(bytes)
    def _install_arduino_cli(self, data):
        """Extract downloaded Arduino CLI from .zip archive.

        The folder for the Arduino CLI is created if necessary.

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
            If creating the folder for the Arduino CLI, or storing
            or unpacking the .zip archive failed.
        cli_installation_finished(False)
            If any error_occurred.
        """
        base.safe_disconnect(self._downloader.download_finished,
                             self._install_arduino_cli)
        self.progress_occurred.emit(40)
        archive = self.base_path / self._archive_name
        try:  # pylint: disable=too-many-try-statements  # Same handling
            self.base_path.mkdir(parents=True, exist_ok=True)
            archive.write_bytes(data)
            shutil.unpack_archive(archive, self.base_path)
        except _ARCHIVE_ERRORS:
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

        Returns
        -------
        successful : bool
            Whether the core was installed.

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
            return False

        try:
            run_arduino_cli(cli, 'core', 'install', core_name)
        except subprocess.CalledProcessError as err:
            self.on_arduino_cli_failed(err)
            return False
        return True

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

        Returns
        -------
        successful : bool
            Whether the cores and libraries were upgraded.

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
            return False

        try:
            run_arduino_cli(cli, 'update')
        except subprocess.CalledProcessError:
            self.emit_error(ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED)
            return False

        self.progress_occurred.emit(90)

        try:
            run_arduino_cli(cli, 'upgrade')
        except subprocess.CalledProcessError as err:
            self.on_arduino_cli_failed(err)
            return False
        return True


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
