"""Tests for module helpers of viperleed.gui."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

from pathlib import Path

from pytest_cases import parametrize

import viperleed
from viperleed.gui.helpers import resources_path


class TestResourcesPath:
    """Tests for the resources_path function."""

    _resources = (
        'gui/fonts',
        'gui/icons/viperleed_logo_circled_48x48.png',
        'gui/leedsim/exported/',
        'gui/leedsim/input examples/',
        )

    @parametrize(resource=_resources)
    def test_in_installed_package(self, resource):
        """Check that a resource is found where viperleed is installed."""
        package = Path(viperleed.__file__).resolve().parent
        path = resources_path(resource)
        assert isinstance(path, str)
        assert Path(path) == package / resource
        assert Path(path).exists()
