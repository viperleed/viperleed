"""Tests for module helpers of viperleed.tests."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-10-28'
__license__ = 'GPLv3+'

import importlib
import random

from viperleed.calc import psgen

from . import helpers


class TestPrivateRandom:
    """Tests for the private_random context manager."""

    def test_global_state_untouched(self):
        """Check that module draws leave the global state alone."""
        state = random.getstate()
        with helpers.private_random(psgen, seed=1) as rng:
            assert psgen.random is rng
            psgen.random.choice(range(100))
        assert random.getstate() == state

    def test_module_restored(self):
        """Check that the module gets its `random` back."""
        with helpers.private_random(psgen, seed=1):
            pass
        assert psgen.random is random

    def test_reproducible(self):
        """Check that the same seed gives the same draws."""
        draws = []
        for _ in range(2):
            with helpers.private_random(psgen, seed=1):
                draws.append([psgen.random.random() for _ in range(5)])
        assert draws[0] == draws[1]


class TestFakePluginEnvironment:
    """Tests for the FakePluginEnvironment class."""

    def test_add_package(self, fake_plugins, tmp_path_factory):
        """Check that a fake package can be imported, with its data."""
        data = tmp_path_factory.mktemp('data') / 'image.png'
        data.write_bytes(b'not really an image')
        package = fake_plugins.add_package(
            'pkg',
            {'module.py': 'VALUE = 1\n', 'icons/image.png': data},
            )
        assert package.startswith(fake_plugins.module_prefix)
        module = importlib.import_module(f'{package}.module')
        assert module.VALUE == 1
        copied = fake_plugins.path / package / 'icons/image.png'
        assert copied.read_bytes() == data.read_bytes()
