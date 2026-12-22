"""Tests for viperleed.calc section refcalc.

This module contains tests for the warning about TensErLEED versions
that compute wrong tensors when only some layers have tensor output
(_warn_if_wrong_partial_tensors).
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-22'
__license__ = 'GPLv3+'

import logging
from types import SimpleNamespace

from pytest_cases import parametrize

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.lib.version import Version
from viperleed.calc.sections.refcalc import _warn_if_wrong_partial_tensors


def _slab(n_layers):
    """Return a fake slab with `n_layers` non-bulk layers."""
    layers = [SimpleNamespace(num=i) for i in range(n_layers)]
    return SimpleNamespace(non_bulk_layers=layers)


def _warn(version, tensor_output, n_layers=None):
    """Call the helper for a slab with as many layers as `tensor_output`."""
    if n_layers is None:
        n_layers = len(tensor_output)
    _warn_if_wrong_partial_tensors(_slab(n_layers),
                                   _rpars(version, tensor_output))


def _rpars(version, tensor_output):
    """Return an Rparams for a reference calculation."""
    rpars = Rparams()
    rpars.TL_VERSION = None if version is None else Version(version)
    rpars.TENSOR_OUTPUT = list(tensor_output)
    return rpars


def _warnings(caplog):
    """Return the warnings logged."""
    return [r for r in caplog.records if r.levelno == logging.WARNING]


class TestWarnIfWrongPartialTensors:
    """Tests for the _warn_if_wrong_partial_tensors helper."""

    @parametrize(version=('1.7.2', '1.7.6', '2.0.0', '2.1.0', '2.1.1'))
    def test_affected_versions(self, version, caplog):
        """Check a warning for all versions from v1.7.2 to v2.1.1."""
        caplog.set_level(logging.WARNING)
        _warn(version, (1, 1, 0, 0, 1))
        warnings = _warnings(caplog)
        assert len(warnings) == 1
        message = warnings[0].getMessage()
        assert 'layer(s) 5 ' in message
        assert 'v2.1.2' in message

    _affected = {
        'docs example': ((1, 1, 0, 0, 1), '5'),
        'second layer off': ((1, 0, 1, 1), '3, 4'),
        'top and second off': ((0, 0, 1, 1), '3, 4'),
        'gap': ((1, 1, 0, 1, 0, 1), '4, 6'),
        'bools': ((True, False, True), '3'),
        }

    @parametrize('tensor_output,layers', _affected.values(),
                 ids=_affected.keys())
    def test_affected_layers(self, tensor_output, layers, caplog):
        """Check that only the layers with wrong tensors are named."""
        caplog.set_level(logging.WARNING)
        _warn('2.1.1', tensor_output)
        warnings = _warnings(caplog)
        assert len(warnings) == 1
        assert f'layer(s) {layers} are' in warnings[0].getMessage()

    _not_affected = {
        'older version': ('1.7.1', (1, 1, 0, 0, 1)),
        'oldest version': ('1.6', (1, 1, 0, 0, 1)),
        'fixed version': ('2.1.2', (1, 1, 0, 0, 1)),
        'newer version': ('2.2.0', (1, 1, 0, 0, 1)),
        'no version': (None, (1, 1, 0, 0, 1)),
        'all on': ('2.1.1', (1, 1, 1, 1, 1)),
        'all off': ('2.1.1', (0, 0, 0, 0, 0)),
        'trailing zeros': ('2.1.1', (1, 1, 1, 0, 0)),
        'top off': ('2.1.1', (0, 1, 1, 1, 1)),
        'top off, trailing zeros': ('2.1.1', (0, 1, 1, 0, 0)),
        'one layer': ('2.1.1', (0,)),
        }

    @parametrize('version,tensor_output', _not_affected.values(),
                 ids=_not_affected.keys())
    def test_not_affected(self, version, tensor_output, caplog):
        """Check that no warning is logged when tensors are right."""
        caplog.set_level(logging.WARNING)
        _warn(version, tensor_output)
        assert not _warnings(caplog)

    def test_excess_entries_ignored(self, caplog):
        """Check no warning for entries beyond the non-bulk layers."""
        caplog.set_level(logging.WARNING)
        _warn('2.1.1', (1, 1, 0, 1), n_layers=3)
        assert not _warnings(caplog)
