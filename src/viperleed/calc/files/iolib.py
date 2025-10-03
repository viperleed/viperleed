"""Module iolib of viperleed.calc.files.

Collects generic functions for file I/O operations.
"""

import logging
from pathlib import Path

_LOGGER = logging.getLogger(__name__)


def rename_files(file_type, files, optional_files=None, silent_files=None):
    """Rename files produced by a section.

    Parameters
    ----------
    file_type : str
        A designation used for error messages. Error messages are:
        "Failed to rename <`file_type`> file <old_name> to <new_name>."
    files : dict
        Keys are current file names, values new ones. Log warnings
        are emitted if files cannot be renamed.
    optional_files : dict, optional
        Same format as `files`. Log warnings are emitted if files
        cannot be renamed, unless they don't exist.
    silent_files : dict, optional
        Same format as `files`. No warnings are emitted if files
        cannot be renamed.

    Returns
    -------
    None.
    """
    optional_files = optional_files or {}
    silent_files = silent_files or {}
    log_msg = f'Failed to rename {file_type} file {{old}} to {{new}}.'
    for old_path, new_path in files.items():
        try:
            Path(old_path).replace(new_path)
        except OSError:
            _LOGGER.warning(log_msg.format(old=old_path, new=new_path))
    for old_path, new_path in optional_files.items():
        try:
            Path(old_path).replace(new_path)
        except FileNotFoundError:
            continue
        except OSError:
            _LOGGER.warning(log_msg.format(old=old_path, new=new_path))
    for old_path, new_path in silent_files.items():
        try:
            Path(old_path).replace(new_path)
        except OSError:
            continue
