"""Tests for the defaults of viperleed.calc.classes.rparams.Rparams."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-28'
__license__ = 'GPLv3+'

from copy import deepcopy

from pytest_cases import parametrize

from viperleed.calc.classes.rparams.defaults import DEFAULTS
from viperleed.calc.classes.rparams.rparams import Rparams


@parametrize(param=('VLJ_ALGO', 'VLJ_BATCH',
                    'VLJ_CONFIG', 'vlj_algo_settings'))
def test_vlj_defaults_not_shared(param):
    """Check that Rparams gets its own copy of mutable VLJ defaults."""
    value = getattr(Rparams(), param)
    assert value == DEFAULTS[param]
    assert value is not DEFAULTS[param]


def test_vlj_algo_settings_not_shared():
    """Check that Rparams gets its own copy of each algorithm's settings."""
    defaults = DEFAULTS['vlj_algo_settings']
    for algo, settings in Rparams().vlj_algo_settings.items():
        assert settings is not defaults[algo]


@parametrize(param=('VLJ_ALGO', 'VLJ_BATCH',
                    'VLJ_CONFIG', 'vlj_algo_settings'))
def test_get_default_not_shared(param):
    """Check that editing a value from get_default leaves DEFAULTS as is."""
    original = deepcopy(DEFAULTS[param])
    value = Rparams.get_default(param)
    if isinstance(value, list):
        value.append('edited')
    else:
        value['edited'] = True
        for nested in value.values():
            if isinstance(nested, dict):
                nested['edited'] = True
    assert DEFAULTS[param] == original
