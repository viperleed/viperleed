"""Tests for module viperinocontroller of viperleed.gui.measure.controller."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-21'
__license__ = 'GPLv3+'

from configparser import ConfigParser

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.gui.measure.classes.abc import SettingsInfo
from viperleed.gui.measure.controller.viperinocontroller import (
    ViPErinoController,
    )
from viperleed.gui.measure.hardwarebase import Version

_BASE = 'viperleed.gui.measure.hardwarebase'
_NAME = 'ViPErLEED 0001'
_INFO = SettingsInfo(_NAME, True, more={'name': _NAME,
                                        'firmware': Version(1, 0)})


def _settings_text(firmware_version):
    """Return the contents of a settings file for a ViPErinoController."""
    return ('[controller]\n'
            f'controller_class = {ViPErinoController.__name__}\n'
            f'device_name = {_NAME}\n'
            f'firmware_version = {firmware_version}\n')


class TestFindMatchingSettingsFiles:
    """Tests for searching settings files of a ViPErinoController."""

    @fixture(name='default_dir')
    def fixture_default_dir(self, tmp_path, mocker):
        """Return the folder that contains the default settings."""
        default_dir = (tmp_path / 'config' / '_defaults').resolve()
        default_dir.mkdir(parents=True)
        mocker.patch(f'{_BASE}.get_default_path', return_value=default_dir)
        return default_dir

    @fixture(name='user_dir')
    def fixture_user_dir(self, tmp_path):
        """Return a folder for user settings, apart from the defaults."""
        user_dir = tmp_path / 'user_settings'
        user_dir.mkdir()
        return user_dir

    @parametrize(default=(True, False), ids=('default', 'user'))
    @parametrize(match_exactly=(True, False))
    def test_finds_major_only_firmware(self, default_dir, user_dir,
                                       default, match_exactly):
        """Check that a firmware_version without a minor is found."""
        directory = default_dir if default else user_dir
        (directory / 'major_only.ini').write_text(_settings_text('1'))
        found = ViPErinoController.find_matching_settings_files(
            directory,
            match_exactly,
            _INFO,
            )
        assert [file.name for file in found] == ['major_only.ini']


class TestIsMatchingSettings:
    """Tests for scoring settings files of a ViPErinoController."""

    @parametrize(method=('is_matching_default_settings',
                         'is_matching_user_settings'))
    @parametrize(match_exactly=(True, False))
    def test_major_only_firmware_has_zero_minor(self, method, match_exactly):
        """Check that firmware_version '1' is scored as '1.0'."""
        is_matching = getattr(ViPErinoController, method)
        scores = []
        for firmware_version in ('1', '1.0'):
            config = ConfigParser()
            config.read_string(_settings_text(firmware_version))
            scores.append(is_matching(_INFO, config, match_exactly))
        assert scores == [(0,), (0,)]
