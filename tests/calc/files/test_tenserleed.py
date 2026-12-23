"""Tests for module viperleed.calc.files.vibrocc."""

__authors__ = ('Alexandra Mia Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2024-06-18'
__license__ = 'GPLv3+'

import pytest

from viperleed.calc.files import tenserleed
from viperleed.calc.lib.version import Version

# check validity of old and new version name formats
@pytest.mark.parametrize('version_str', ('1.6.0', '1.7.3', '1.73'))
def test_detect_version_number_from_path(tmp_path, version_str):
    tensorleed_super_dir = tmp_path
    version_dir = tensorleed_super_dir / f'TensErLEED-v{version_str}'
    version_dir.mkdir()

    # check detection of directory
    detected_path = tenserleed.get_tensorleed_path(tmp_path)
    assert detected_path.is_dir()

    # check detection of version
    source = tenserleed.TensErLEEDSource(version_dir)
    assert source.version == Version(
        tenserleed.OLD_TL_VERSION_NAMES.get(version_str, version_str))


@pytest.mark.parametrize('version,expect', (
    ('1.6.0', False),
    ('2.1.1', False),
    (Version('2.1.1'), False),
    ('3.0.0', True),
    (Version('3.0.0'), True),
    ('3.1.0', True),
    ))
def test_has_prebuilt_executables(version, expect):
    """Check which TensErLEED versions have prebuilt ref-calc and rfactor."""
    assert tenserleed.has_prebuilt_executables(version) is expect
