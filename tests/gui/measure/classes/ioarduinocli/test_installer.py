"""Tests for module installer of viperleed.gui.measure.classes.ioarduinocli."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-06'
__license__ = 'GPLv3+'

from copy import deepcopy
from functools import partial
from io import BytesIO
import json
from subprocess import CalledProcessError
import tarfile
from zipfile import ZipFile

from pytest_cases import fixture
from pytest_cases import parametrize
import pytest

from viperleed.gui.measure.classes.ioarduinocli import ArduinoCLIInstaller
from viperleed.gui.measure.classes.ioarduinocli import ViPErLEEDFirmwareError
from viperleed.gui.measure.classes.ioarduinocli.installer import (
    _find_cli_archive,
    )
from viperleed.gui.measure.classes.ioarduinocli.installer import (
    _get_cli_platform_tag,
    )


MODULE = 'viperleed.gui.measure.classes.ioarduinocli.installer'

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

    def test_newest_cli_installed(self, installer, fake_system):
        """Check that the newest CLI is not downloaded once more."""
        fake_system('linux', 'x86_64')
        installer.get_installed_cli_version.return_value = '1.6.0'
        installer._is_cli_built_for.return_value = True
        ArduinoCLIInstaller._download_newest_cli(installer, self._release)
        installer._downloader.download.assert_not_called()
        installer._install_and_upgrade_cores.assert_called_once_with()

    def test_newest_cli_wrong_architecture(self, installer, fake_system):
        """Check that the newest CLI is replaced if it does not fit."""
        fake_system('linux', 'x86_64')
        installer.get_installed_cli_version.return_value = '1.6.0'
        installer._is_cli_built_for.return_value = False
        ArduinoCLIInstaller._download_newest_cli(installer, self._release)
        installer._is_cli_built_for.assert_called_once_with('Linux_64bit')
        installer._downloader.download.assert_called_once_with(
            'url/arduino-cli_1.6.0_Linux_64bit.tar.gz'
            )
        installer._install_and_upgrade_cores.assert_not_called()

    def test_unsupported_system(self, installer, fake_system):
        """Check that nothing is downloaded on an unsupported system."""
        fake_system('linux', 'riscv64')
        ArduinoCLIInstaller._download_newest_cli(installer, self._release)
        installer.emit_error.assert_called_once_with(
            ViPErLEEDFirmwareError.ERROR_NO_SUITABLE_CLI
            )
        installer._downloader.download.assert_not_called()


class TestInstallAndUpgradeCores:
    """Tests for the ArduinoCLIInstaller._install_and_upgrade_cores method."""

    # pylint: disable=protected-access

    _errors = {
        'failed': CalledProcessError(1, 'arduino-cli', stderr=b''),
        'not started': OSError('Not a valid Win32 application'),
        }
    # {test id: (command that fails, commands expected to be run)}
    _failures = {
        'core': ('core', ['core']),
        'update': ('update', ['core', 'update']),
        'upgrade': ('upgrade', ['core', 'update', 'upgrade']),
        }

    @fixture(name='installer')
    def fixture_installer(self, mocker):
        """Return a fake ArduinoCLIInstaller that runs the real steps."""
        installer = mocker.MagicMock()
        for name in ('_install_arduino_core',
                     '_upgrade_arduino_cores_and_libraries'):
            method = getattr(ArduinoCLIInstaller, name)
            getattr(installer, name).side_effect = partial(method, installer)
        return installer

    @fixture(name='run_with_failure')
    def fixture_run_with_failure(self, installer, mocker):
        """Return a function that installs, but fails at one command."""
        def _install(failing=None, error=None):
            commands = []
            def _run(args, **_):
                commands.append(args[1])
                if args[1] == failing:
                    raise error
            mocker.patch(f'{MODULE}.subprocess.run', side_effect=_run)
            ArduinoCLIInstaller._install_and_upgrade_cores(installer)
            return commands
        return _install

    def test_cli_not_found(self, installer, run_with_failure):
        """Check that a missing CLI is not reported as a success."""
        installer.get_arduino_cli.side_effect = FileNotFoundError
        assert not run_with_failure()
        installer.emit_error.assert_called_once()
        installer.cli_installation_finished.emit.assert_not_called()

    @parametrize(error=_errors.values(), ids=_errors)
    @parametrize(failure=_failures.values(), ids=_failures)
    def test_failure(self, failure, error, installer, run_with_failure):
        """Check that a failure is final, and not reported as a success."""
        failing, expect = failure
        assert run_with_failure(failing, error) == expect
        n_errors = (installer.emit_error.call_count
                    + installer.on_arduino_cli_failed.call_count)
        assert n_errors == 1
        installer.cli_installation_finished.emit.assert_not_called()

    def test_success(self, installer, run_with_failure):
        """Check that a successful installation is reported."""
        assert run_with_failure() == ['core', 'update', 'upgrade']
        installer.cli_installation_finished.emit.assert_called_once_with(True)


class TestInstallArduinoCLI:
    """Tests for the ArduinoCLIInstaller._install_arduino_cli method."""

    # pylint: disable=protected-access

    _new_cli = b'new'

    @fixture(name='archive')
    def fixture_archive(self):
        """Return the contents of a .zip archive with a fake CLI."""
        contents = BytesIO()
        with ZipFile(contents, 'w') as archive:
            archive.writestr('arduino-cli', self._new_cli)
        return contents.getvalue()

    @fixture(name='installer')
    def fixture_installer(self, mocker, tmp_path):
        """Return a fake ArduinoCLIInstaller with a missing folder."""
        return mocker.MagicMock(base_path=tmp_path / 'missing' / 'folder',
                                _archive_name='archive.zip')

    @staticmethod
    def check_failed(installer):
        """Check that installer has reported an error and has stopped."""
        installer.emit_error.assert_called_once_with(
            ViPErLEEDFirmwareError.ERROR_INSTALL_FAILED
            )
        installer._install_and_upgrade_cores.assert_not_called()

    def test_creates_folder(self, installer, archive):
        """Check that the folder is created, including its parents."""
        ArduinoCLIInstaller._install_arduino_cli(installer, archive)
        assert (installer.base_path / 'arduino-cli').is_file()
        installer.emit_error.assert_not_called()
        installer._install_and_upgrade_cores.assert_called_once_with()

    def test_damaged_zip(self, installer, archive):
        """Check that a .zip archive with wrong contents is reported."""
        damaged = archive.replace(self._new_cli, b'bad')
        ArduinoCLIInstaller._install_arduino_cli(installer, damaged)
        self.check_failed(installer)

    def test_folder_cannot_be_created(self, installer, archive):
        """Check that an unusable folder is reported."""
        installer.base_path.parent.touch()  # A file, not a folder
        ArduinoCLIInstaller._install_arduino_cli(installer, archive)
        self.check_failed(installer)

    def test_folder_exists(self, installer, archive):
        """Check that an existing CLI is replaced."""
        installer.base_path.mkdir(parents=True)
        cli = installer.base_path / 'arduino-cli'
        cli.write_bytes(b'old')
        ArduinoCLIInstaller._install_arduino_cli(installer, archive)
        assert cli.read_bytes() == self._new_cli
        installer._install_and_upgrade_cores.assert_called_once_with()

    def test_not_an_archive(self, installer):
        """Check that unreadable data are reported."""
        ArduinoCLIInstaller._install_arduino_cli(installer, b'not a zip')
        self.check_failed(installer)

    # The filter argument that Python 3.12+ recommends for
    # extracting .tar archives is not available in Python 3.7
    @pytest.mark.filterwarnings('ignore:Python 3.14:DeprecationWarning')
    def test_truncated_tar(self, installer):
        """Check that an incomplete .tar.gz archive is reported."""
        installer._archive_name = 'archive.tar.gz'
        cli = tarfile.TarInfo('arduino-cli')
        cli.size = 20_000
        contents = BytesIO()
        with tarfile.open(fileobj=contents, mode='w:gz',
                          compresslevel=0) as archive:
            archive.addfile(cli, BytesIO(bytes(cli.size)))
        truncated = contents.getvalue()[:cli.size // 2]
        ArduinoCLIInstaller._install_arduino_cli(installer, truncated)
        self.check_failed(installer)


class TestIsCLIBuiltFor:
    """Tests for the ArduinoCLIInstaller._is_cli_built_for method."""

    # pylint: disable=protected-access

    # The first 20 bytes of Linux executables. The
    # last two are the processor architecture.
    _elf_32bit = b'\x7fELF\x01\x01\x01' + bytes(9) + b'\x02\x00'
    _elf_64bit = b'\x7fELF\x02\x01\x01' + bytes(9) + b'\x02\x00'
    _headers = {
        'x86': _elf_32bit + b'\x03\x00',
        'x86_64': _elf_64bit + b'\x3e\x00',
        'ARM': _elf_32bit + b'\x28\x00',
        'ARM64': _elf_64bit + b'\xb7\x00',
        }
    # {platform tag: key of the only suitable one among _headers}
    _suitable = {
        'Linux_32bit': 'x86',
        'Linux_64bit': 'x86_64',
        'Linux_ARM64': 'ARM64',
        'Linux_ARMv6': 'ARM',
        'Linux_ARMv7': 'ARM',
        }
    _undetermined = {
        'empty file': b'',
        'shell script': b'#!/bin/sh\nexec /opt/arduino-cli "$@"\n',
        }

    @fixture(name='installer')
    def fixture_installer(self, mocker, tmp_path):
        """Return a fake ArduinoCLIInstaller using tmp_path for the CLI."""
        return mocker.MagicMock(base_path=tmp_path)

    @parametrize(built_for=_headers)
    @parametrize('platform_tag,suitable', _suitable.items(), ids=_suitable)
    def test_linux(self, platform_tag, suitable, built_for, installer):
        """Check that only a CLI with the right architecture is suitable."""
        cli = installer.base_path / 'arduino-cli'
        cli.write_bytes(self._headers[built_for])
        result = ArduinoCLIInstaller._is_cli_built_for(installer, platform_tag)
        assert result is (built_for == suitable)

    def test_no_cli(self, installer):
        """Check that a missing CLI is not considered unsuitable."""
        assert ArduinoCLIInstaller._is_cli_built_for(installer, 'Linux_64bit')

    @parametrize(platform_tag=('macOS_ARM64', 'Windows_64bit'))
    def test_not_linux(self, platform_tag, installer):
        """Check that the architecture is considered only on Linux."""
        cli = installer.base_path / 'arduino-cli'
        cli.write_bytes(self._headers['x86'])
        assert ArduinoCLIInstaller._is_cli_built_for(installer, platform_tag)

    @parametrize(contents=_undetermined.values(), ids=_undetermined)
    def test_undetermined(self, contents, installer):
        """Check that a CLI of unknown architecture is not replaced."""
        cli = installer.base_path / 'arduino-cli'
        cli.write_bytes(contents)
        assert ArduinoCLIInstaller._is_cli_built_for(installer, 'Linux_64bit')
