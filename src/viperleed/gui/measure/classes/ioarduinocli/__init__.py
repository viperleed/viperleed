"""Package ioarduinocli of viperleed.gui.measure.classes.

Functionality for installing, updating, and using the Arduino
command-line interface (CLI) for uploading firmware to Arduino boards.
The Arduino CLI is available from
https://github.com/arduino/arduino-cli/releases

Modules
-------
cli
    Base class for finding and using an installed Arduino CLI, and
    errors related to the Arduino CLI and to firmware uploads.
installer
    Functionality for downloading, installing, and upgrading the
    Arduino CLI and the Arduino cores.
uploader
    Functionality for uploading firmware to Arduino boards.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

from .cli import ArduinoCLI
from .cli import ViPErLEEDFirmwareError
from .installer import ArduinoCLIInstaller
from .uploader import FirmwareArchiveUploader
from .uploader import FirmwareUploader
from .uploader import FirmwareVersionInfo
from .uploader import NOT_SET
from .uploader import REQUIRED_CORES
