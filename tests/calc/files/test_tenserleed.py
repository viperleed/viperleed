"""Tests for module viperleed.calc.files.vibrocc."""

__authors__ = ('Alexandra Mia Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2024-06-18'
__license__ = 'GPLv3+'

import os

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


class TestGetPrebuiltExecutable:
    """Tests for get_prebuilt_executable."""

    @staticmethod
    def make_source(tmp_path):
        """Return a TensErLEEDSource for an empty 3.0.0 tree."""
        tree = tmp_path / 'TensErLEED-v3.0.0'
        (tree / 'bin').mkdir(parents=True)
        return tenserleed.TensErLEEDSource(tree)

    def test_found(self, tmp_path):
        """Check the path returned for an existing executable."""
        source = self.make_source(tmp_path)
        name = 'ref-calc.exe' if os.name == 'nt' else 'ref-calc'
        expect = source.path / 'bin' / name
        expect.touch()
        expect.chmod(0o755)
        assert tenserleed.get_prebuilt_executable(source, 'ref-calc') == expect

    @pytest.mark.parametrize('make_directory', (False, True))
    def test_missing(self, make_directory, tmp_path):
        """Check the complaint for a missing executable."""
        source = self.make_source(tmp_path)
        if make_directory:  # Not a file
            (source.path / 'bin' / 'ref-calc').mkdir()
        with pytest.raises(FileNotFoundError) as exc_info:
            tenserleed.get_prebuilt_executable(source, 'ref-calc')
        message = str(exc_info.value)
        assert f"Run 'make' in {source.path}" in message
        assert 'TensErLEED 3.0.0' in message

    @pytest.mark.skipif(os.name == 'nt', reason='No execute permission')
    def test_not_executable(self, tmp_path):
        """Check the complaint for a file that cannot be executed."""
        source = self.make_source(tmp_path)
        executable = source.path / 'bin' / 'ref-calc'
        executable.touch()
        executable.chmod(0o644)
        with pytest.raises(FileNotFoundError) as exc_info:
            tenserleed.get_prebuilt_executable(source, 'ref-calc')
        assert f"Run 'make' in {source.path}" in str(exc_info.value)
