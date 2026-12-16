"""Tests for viperleed.calc section refcalc.

This module contains tests for the warning about TensErLEED versions
that compute wrong tensors for Bravais layers of a superstructure
(_warn_if_wrong_bravais_tensors).
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-14'
__license__ = 'GPLv3+'

import logging
from types import SimpleNamespace

import numpy as np
from pytest_cases import parametrize

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.lib.version import Version
from viperleed.calc.sections.refcalc import _warn_if_wrong_bravais_tensors

_SUPERSTRUCTURE = ((2, 0), (0, 1))
_ONE_BY_ONE = ((1, 0), (0, 1))


def _slab(*n_atoms):
    """Return a fake slab whose non-bulk layers have `n_atoms` atoms."""
    layers = [SimpleNamespace(num=i, n_atoms=n) for i, n in enumerate(n_atoms)]
    return SimpleNamespace(non_bulk_layers=layers)


def _rpars(version, superlattice=_SUPERSTRUCTURE, tensor_output=(1, 1, 1)):
    """Return an Rparams for a reference calculation."""
    rpars = Rparams()
    rpars.TL_VERSION = None if version is None else Version(version)
    rpars.SUPERLATTICE = np.array(superlattice)
    rpars.TENSOR_OUTPUT = list(tensor_output)
    return rpars


def _warnings(caplog):
    """Return the warnings logged."""
    return [r for r in caplog.records if r.levelno == logging.WARNING]


class TestWarnIfWrongBravaisTensors:
    """Tests for the _warn_if_wrong_bravais_tensors helper."""

    @parametrize(version=('1.7.6', '2.0.0', '2.1.0'))
    def test_affected(self, version, caplog):
        """Check a warning naming the single-atom layers with tensors."""
        caplog.set_level(logging.WARNING)
        slab = _slab(1, 4, 1)
        _warn_if_wrong_bravais_tensors(slab, _rpars(version))
        warnings = _warnings(caplog)
        assert len(warnings) == 1
        message = warnings[0].getMessage()
        assert 'layer(s) 1, 3 ' in message
        assert 'v2.1.1' in message

    def test_affected_some_layers(self, caplog):
        """Check that layers without tensor output are not named."""
        caplog.set_level(logging.WARNING)
        rpars = _rpars('2.1.0', tensor_output=(1, 1, 0))
        _warn_if_wrong_bravais_tensors(_slab(1, 4, 1), rpars)
        warnings = _warnings(caplog)
        assert len(warnings) == 1
        assert 'layer(s) 1 ' in warnings[0].getMessage()

    _not_affected = {
        'fixed version': (_rpars('2.1.1'), (1, 4, 1)),
        'newer version': (_rpars('2.2.0'), (1, 4, 1)),
        'no version': (_rpars(None), (1, 4, 1)),
        '1x1': (_rpars('2.1.0', superlattice=_ONE_BY_ONE), (1, 4, 1)),
        'no single-atom layer': (_rpars('2.1.0'), (2, 4, 3)),
        'no tensors': (_rpars('2.1.0', tensor_output=(0, 1, 0)), (1, 4, 1)),
        }

    @parametrize('rpars,n_atoms', _not_affected.values(),
                 ids=_not_affected.keys())
    def test_not_affected(self, rpars, n_atoms, caplog):
        """Check that no warning is logged when tensors are right."""
        caplog.set_level(logging.WARNING)
        _warn_if_wrong_bravais_tensors(_slab(*n_atoms), rpars)
        assert not _warnings(caplog)
