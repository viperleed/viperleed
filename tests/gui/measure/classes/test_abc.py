"""Tests for module abc of viperleed.gui.measure.classes."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-06'
__license__ = 'GPLv3+'

from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.gui.measure.classes.abc import QObjectWithSettingsABC

_BASE = 'viperleed.gui.measure.hardwarebase'


# pylint: disable-next=abstract-method  # Only classmethods are used
class _FakeSettingsUser(QObjectWithSettingsABC):
    """A class whose settings files can be searched for."""

    @classmethod
    def is_matching_default_settings(cls, obj_info, config, match_exactly):
        """Return a score for any default settings file."""
        return (1,)

    @classmethod
    def is_matching_user_settings(cls, obj_info, config, match_exactly):
        """Return the score stored in a user settings file."""
        return (int(config.get('fake', 'score', fallback='1')),)

    @classmethod
    def is_settings_for_this_class(cls, config):
        """Return whether `config` is a settings file for this class."""
        return config.get('fake', 'class_name', fallback=None) == cls.__name__


class TestFindMatchingSettingsFiles:
    """Tests for the find_matching_settings_files classmethod."""

    _not_settings = {
        'missing section header': b'key = value\n',
        'duplicate section': b'[a]\nx = 1\n[a]\ny = 2\n',  # Issue #547
        'duplicate option': b'[a]\nx = 1\nx = 2\n',
        'option without name': b'[a]\n= no option\n',
        'continued option without value': b'[a]\nkey\n  more\n',
        'interpolation': b'[fake]\nclass_name = 100%\n',
        'undecodable': b'[a]\nx = \x81\x8d\x90\n',  # Neither UTF-8 nor cp1252
        }
    # Files for _FakeSettingsUser (i.e., is_settings_for_this_class
    # accepts them) that make is_matching_user_settings raise.
    _cannot_score = {
        'invalid value': 'score = abc',   # ValueError
        'interpolation': 'score = 100%',  # configparser.Error
        }

    @fixture(name='settings_dir')
    def fixture_settings_dir(self, tmp_path, mocker):
        """Return a folder with a settings file for _FakeSettingsUser."""
        # Default settings are filtered out of user folders. Make sure
        # that the folder with the default settings is somewhere else.
        mocker.patch(f'{_BASE}.get_default_path',
                     return_value=tmp_path / 'config' / '_defaults')
        settings_dir = tmp_path / 'user_settings'
        settings_dir.mkdir()
        (settings_dir / 'valid.ini').write_text(
            f'[fake]\nclass_name = {_FakeSettingsUser.__name__}\n'
            )
        return settings_dir

    @staticmethod
    def _find_names(settings_dir):
        """Return the names of the files found in `settings_dir`."""
        found = _FakeSettingsUser.find_matching_settings_files(
            directory=settings_dir,
            match_exactly=False,
            )
        return [file.name for file in found]

    def test_skips_folder(self, settings_dir):
        """Check that a folder with an .ini suffix is skipped."""
        (settings_dir / 'folder.ini').mkdir()
        assert self._find_names(settings_dir) == ['valid.ini']

    @parametrize(content=_not_settings.values(), ids=_not_settings)
    def test_skips_invalid_file(self, settings_dir, content):
        """Check that .ini files that are not settings are skipped."""
        subfolder = settings_dir / 'some' / 'subfolder'
        subfolder.mkdir(parents=True)
        (subfolder / 'other.ini').write_bytes(content)
        assert self._find_names(settings_dir) == ['valid.ini']

    @parametrize(score=_cannot_score.values(), ids=_cannot_score)
    def test_skips_file_that_cannot_be_scored(self, settings_dir, score):
        """Check that files for which is_matching raises are skipped."""
        (settings_dir / 'other.ini').write_text(
            f'[fake]\nclass_name = {_FakeSettingsUser.__name__}\n{score}\n'
            )
        assert self._find_names(settings_dir) == ['valid.ini']
