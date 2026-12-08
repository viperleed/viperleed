"""Tests for module pluginsbase of viperleed.gui."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from pathlib import Path

from pytest_cases import fixture

_MODULE = 'viperleed.gui.pluginsbase'


@fixture(name='module')
def fixture_module(import_with_qt):
    """Return the pluginsbase module."""
    return import_with_qt(_MODULE)


class TestViPErLEEDPluginBase:
    """Tests for the base class of ViPErLEED windows."""

    def test_selector_icon_path(self, module, import_with_qt):
        """Check the path to the icon of a built-in window."""
        cls = module.ViPErLEEDPluginBase
        assert not cls.selector_icon_path()
        mainwindow = import_with_qt('viperleed.gui.leedsim.mainwindow_old')
        path = Path(mainwindow.LEEDPatternSimulator.selector_icon_path())
        assert path.is_file()
        assert path.name == 'pattern_simulator.png'
