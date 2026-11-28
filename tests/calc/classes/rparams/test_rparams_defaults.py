"""Tests for the defaults of viperleed.calc.classes.rparams.Rparams."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-28'
__license__ = 'GPLv3+'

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
    if param == 'vlj_algo_settings':
        for algo, settings in value.items():
            assert settings is not DEFAULTS[param][algo]
