"""Module uploader of viperleed.gui.measure.classes.ioarduinocli.

Defines the FirmwareUploader and FirmwareArchiveUploader
classes that handle upgrades of the firmware of Arduino boards.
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
import shutil
import subprocess
from zipfile import ZipFile

from PyQt5 import QtCore as qtc

from viperleed.gui.measure import hardwarebase as base
from viperleed.gui.measure.classes.decorators import emit_default_faulty
from viperleed.gui.measure.classes.settings import DefaultSettingsError

from .cli import ArduinoCLI
from .cli import ViPErLEEDFirmwareError

NOT_SET = '\u2014'
# Arduino cores that are required for operation. They can be
# installed via the FirmwareUpgradeDialog.
REQUIRED_CORES = ('arduino:avr', )


# FirmwareVersionInfo represents the selected firmware that
# is to be uploaded to the selected controller. It is used
# when detecting firmware in the FirmwareUpgradeDialog and
# when uploading firmware with the FirmwareUploader
FirmwareVersionInfo = namedtuple('FirmwareVersionInfo',
                                 ('folder_name', 'version', 'path'))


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
                str(firmware_file),  # Python 3.7 on Windows needs str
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
