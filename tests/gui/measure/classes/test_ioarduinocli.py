"""Tests for module ioarduinocli of viperleed.gui.measure.classes."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-06'
__license__ = 'GPLv3+'

from copy import deepcopy
import json

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.gui.measure.classes.ioarduinocli import ArduinoCLIInstaller
from viperleed.gui.measure.classes.ioarduinocli import ViPErLEEDFirmwareError
from viperleed.gui.measure.classes.ioarduinocli import _find_cli_archive
from viperleed.gui.measure.classes.ioarduinocli import _get_cli_platform_tag


MODULE = 'viperleed.gui.measure.classes.ioarduinocli'

# Asset names of the Arduino CLI v1.6.0 release, in
# the order in which the GitHub API returns them.
_ASSET_NAMES_V160 = (
    '1.6.0-checksums.txt',
    'arduino-cli_1.6.0-1_amd64.deb',
    'arduino-cli_1.6.0-1_arm64.deb',
    'arduino-cli_1.6.0-1_armel.deb',
    'arduino-cli_1.6.0-1_armhf.deb',
    'arduino-cli_1.6.0-1_i386.deb',
    'arduino-cli_1.6.0_configuration.schema.json',
    'arduino-cli_1.6.0_Linux_32bit.tar.gz',
    'arduino-cli_1.6.0_Linux_64bit.tar.gz',
    'arduino-cli_1.6.0_Linux_ARM64.tar.gz',
    'arduino-cli_1.6.0_Linux_ARMv6.tar.gz',
    'arduino-cli_1.6.0_Linux_ARMv7.tar.gz',
    'arduino-cli_1.6.0_macOS_64bit.tar.gz',
    'arduino-cli_1.6.0_macOS_ARM64.tar.gz',
    'arduino-cli_1.6.0_proto.zip',
    'arduino-cli_1.6.0_Windows_32bit.zip',
    'arduino-cli_1.6.0_Windows_64bit.msi',
    'arduino-cli_1.6.0_Windows_64bit.zip',
    'arduino-cli_1.6.0_Windows_ARM64.zip',
    'CHANGELOG.md',
    )
_ASSETS_V160 = tuple({'name': name, 'browser_download_url': f'url/{name}'}
                     for name in _ASSET_NAMES_V160)


@fixture(name='assets')
def fixture_assets():
    """Return a copy of the assets that is safe to modify."""
    return deepcopy(_ASSETS_V160)


@fixture(name='fake_system')
def fixture_fake_system(mocker):
    """Return a function that fakes the system seen by ioarduinocli."""
    def _fake(sys_platform, machine, python_is_64bit=True):
        mocker.patch(f'{MODULE}.sys',
                     platform=sys_platform,
                     maxsize=2**63 - 1 if python_is_64bit else 2**31 - 1)
        fake_platform = mocker.patch(f'{MODULE}.platform')
        fake_platform.machine.return_value = machine
    return _fake


class TestGetCLIPlatformTag:
    """Tests for the _get_cli_platform_tag function."""

    # {test id: (arguments of fake_system, expected platform tag)}
    _supported = {
        # Linux must never get a 32-bit CLI on a 64-bit system, as the
        # 32-bit tools it installs (e.g., avrdude) would not run there.
        'Linux x86_64': (('linux', 'x86_64'), 'Linux_64bit'),
        'Linux i686': (('linux', 'i686', False), 'Linux_32bit'),
        'Linux 32-bit on x86_64 kernel': (('linux', 'x86_64', False),
                                          'Linux_32bit'),
        'Linux aarch64': (('linux', 'aarch64'), 'Linux_ARM64'),
        'Linux 32-bit on aarch64 kernel': (('linux', 'aarch64', False),
                                           'Linux_ARMv7'),
        'Linux armv8l': (('linux', 'armv8l', False), 'Linux_ARMv7'),
        'Linux armv7l': (('linux', 'armv7l', False), 'Linux_ARMv7'),
        'Linux armv6l': (('linux', 'armv6l', False), 'Linux_ARMv6'),
        'Windows AMD64': (('win32', 'AMD64'), 'Windows_64bit'),
        'Windows AMD64, 32-bit Python': (('win32', 'AMD64', False),
                                         'Windows_64bit'),
        'Windows x86': (('win32', 'x86', False), 'Windows_32bit'),
        'Windows ARM64': (('win32', 'ARM64'), 'Windows_ARM64'),
        'macOS Intel': (('darwin', 'x86_64'), 'macOS_64bit'),
        'macOS Apple Silicon': (('darwin', 'arm64'), 'macOS_ARM64'),
        }
    # {test id: arguments of fake_system}
    _unsupported = {
        'cygwin': ('cygwin', 'x86_64'),
        'FreeBSD': ('freebsd14', 'amd64'),
        'Linux RISC-V': ('linux', 'riscv64'),
        'unknown machine': ('linux', ''),
        }

    @parametrize('system,expect', _supported.values(), ids=_supported)
    def test_supported(self, system, expect, fake_system):
        """Check the platform tag for systems with a precompiled CLI."""
        fake_system(*system)
        assert _get_cli_platform_tag() == expect

    @parametrize(system=_unsupported.values(), ids=_unsupported)
    def test_unsupported(self, system, fake_system):
        """Check that systems without a precompiled CLI give no tag."""
        fake_system(*system)
        assert not _get_cli_platform_tag()


class TestFindCLIArchive:
    """Tests for the _find_cli_archive function."""

    _archives = {
        'Linux_32bit': 'arduino-cli_1.6.0_Linux_32bit.tar.gz',
        'Linux_64bit': 'arduino-cli_1.6.0_Linux_64bit.tar.gz',
        'Linux_ARM64': 'arduino-cli_1.6.0_Linux_ARM64.tar.gz',
        'Linux_ARMv6': 'arduino-cli_1.6.0_Linux_ARMv6.tar.gz',
        'Linux_ARMv7': 'arduino-cli_1.6.0_Linux_ARMv7.tar.gz',
        'macOS_64bit': 'arduino-cli_1.6.0_macOS_64bit.tar.gz',
        'macOS_ARM64': 'arduino-cli_1.6.0_macOS_ARM64.tar.gz',
        'Windows_32bit': 'arduino-cli_1.6.0_Windows_32bit.zip',
        'Windows_64bit': 'arduino-cli_1.6.0_Windows_64bit.zip',
        'Windows_ARM64': 'arduino-cli_1.6.0_Windows_ARM64.zip',
        }

    @parametrize('platform_tag,expect', _archives.items(), ids=_archives)
    def test_archive_found(self, platform_tag, expect, assets):
        """Check that the archive for platform_tag is selected."""
        asset, version = _find_cli_archive(assets, platform_tag)
        assert asset['name'] == expect
        assert asset['browser_download_url'] == f'url/{expect}'
        # pylint: disable-next=magic-value-comparison
        assert version == '1.6.0'

    @parametrize('platform_tag,expect', _archives.items(), ids=_archives)
    def test_case_insensitive(self, platform_tag, expect, assets):
        """Check that the case of the asset names does not matter."""
        for asset in assets:
            asset['name'] = asset['name'].lower()
        asset, _ = _find_cli_archive(assets, platform_tag)
        assert asset['name'] == expect.lower()

    def test_installer_not_selected(self, assets):
        """Check that no asset is returned if there is only an installer."""
        platform_tag = 'Windows_64bit'
        no_zip = [a for a in assets
                  if platform_tag not in a['name']
                  or a['name'].endswith('.msi')]
        asset, _ = _find_cli_archive(no_zip, platform_tag)
        assert asset is None

    @parametrize(platform_tag=('Linux_RISCV64', 'Windows', 'Linux', ''))
    def test_no_archive(self, platform_tag, assets):
        """Check that no asset is returned without a matching archive."""
        asset, version = _find_cli_archive(assets, platform_tag)
        assert asset is None
        assert not version


class TestDownloadNewestCLI:
    """Tests for the ArduinoCLIInstaller._download_newest_cli method."""

    # pylint: disable=protected-access

    _release = json.dumps({'assets': _ASSETS_V160}).encode('utf-8')

    @fixture(name='installer')
    def fixture_installer(self, mocker):
        """Return a fake ArduinoCLIInstaller without a CLI installed."""
        installer = mocker.MagicMock()
        installer.get_installed_cli_version.return_value = '0.0.0'
        return installer

    def test_downloads_matching_cli(self, installer, fake_system):
        """Check that a 64-bit Linux gets the 64-bit Arduino CLI."""
        fake_system('linux', 'x86_64')
        ArduinoCLIInstaller._download_newest_cli(installer, self._release)
        expect = 'arduino-cli_1.6.0_Linux_64bit.tar.gz'
        installer._downloader.download.assert_called_once_with(
            f'url/{expect}'
            )
        assert installer._archive_name == expect
        installer.emit_error.assert_not_called()

    def test_unsupported_system(self, installer, fake_system):
        """Check that nothing is downloaded on an unsupported system."""
        fake_system('linux', 'riscv64')
        ArduinoCLIInstaller._download_newest_cli(installer, self._release)
        installer.emit_error.assert_called_once_with(
            ViPErLEEDFirmwareError.ERROR_NO_SUITABLE_CLI
            )
        installer._downloader.download.assert_not_called()
