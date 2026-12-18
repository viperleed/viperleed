"""Tests for module thermocouple of viperleed.gui.measure.classes."""

__authors__ = (
    'Florian Dörr (@FlorianDoerr)',
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2026-12-01'
__license__ = 'GPLv3+'

from math import isnan
from math import nan

from pytest_cases import parametrize
import pytest

from viperleed.gui.measure.classes.thermocouple import Thermocouple


@pytest.fixture(name='thermocouple')
def fixture_thermocouple():
    """Return a K-type thermocouple."""
    return Thermocouple('K')


class TestNaN:
    """Tests for NaN inputs, as sent in continuous mode on gain switches."""

    def test_mvolt_at(self, thermocouple):
        """Check that a NaN temperature gives a NaN voltage."""
        assert isnan(thermocouple.mvolt_at(nan))

    _nan_inputs = {
        'voltage': (nan, 25.0),
        'cj_temperature': (1.0, nan),
        'both': (nan, nan),
        'no cold junction': (nan, None),
        }

    @parametrize('voltage,cj_temperature', _nan_inputs.values(),
                 ids=_nan_inputs)
    def test_temperature(self, thermocouple, voltage, cj_temperature):
        """Check that NaN inputs give a NaN temperature."""
        assert isnan(thermocouple.temperature(voltage, cj_temperature))


class TestOutOfRange:
    """Tests that out-of-range inputs still raise."""

    def test_mvolt_at(self, thermocouple):
        """Check complaints for a temperature outside the known range."""
        with pytest.raises(ValueError):
            thermocouple.mvolt_at(1e6)

    def test_temperature(self, thermocouple):
        """Check complaints for a voltage outside the known range."""
        with pytest.raises(ValueError):
            thermocouple.temperature(1e6)
