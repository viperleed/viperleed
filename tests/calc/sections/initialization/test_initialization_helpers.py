"""Tests for helper functions of the initialization section."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-24'
__license__ = 'GPLv3+'

import logging

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.rparams.special.layer_cuts import LayerCuts
from viperleed.calc.files.phaseshifts import writePHASESHIFTS
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.version import Version
from viperleed.calc.sections.initialization import _log_auto_layer_cuts
from viperleed.calc.sections.initialization import initialization


_MODULE = 'viperleed.calc.sections.initialization'
_IGNORED_LOG = 'Input for V0_REAL will be ignored'
_OLD_V0_REAL = '  -10.17   -0.08  -74.19   19.18'  # In PHASESHIFTS
_USER_V0_REAL = '  -11.50   -0.25  -60.00   12.75'


class TestLogAutoLayerCuts:
    """Tests for the _log_auto_layer_cuts helper."""

    _cuts = {
        'dz': 'dz(1.2)',
        'dc': 'dc(1.2)',
        'mixed': '0.35 < dz(1.2)',
        }

    @parametrize(layer_cuts=_cuts.values(), ids=_cuts)
    def test_auto_cuts_logged(self, layer_cuts, ag100, caplog):
        """Check that automatically detected cuts are logged."""
        slab, rpars, *_ = ag100
        rpars.LAYER_CUTS = LayerCuts.from_string(layer_cuts)
        slab.create_layers(rpars)
        caplog.set_level(logging.INFO)
        _log_auto_layer_cuts(rpars, slab, user_auto_cuts=True)
        expect = '0.3500 0.4500 0.5500 0.6500 0.7500'
        assert expect in caplog.text

    def test_explicit_cuts_logged_as_given(self, ag100, caplog):
        """Check that explicit cuts are logged as given."""
        slab, rpars, *_ = ag100
        # 0.32 is not a midpoint between Ag(100) layers
        rpars.LAYER_CUTS = LayerCuts.from_string('0.32 < dz(1.2)')
        slab.create_layers(rpars)
        caplog.set_level(logging.INFO)
        _log_auto_layer_cuts(rpars, slab, user_auto_cuts=True)
        expect = '0.3200 0.4500 0.5500 0.6500 0.7500'
        assert expect in caplog.text

    def test_explicit_cuts_not_logged(self, ag100, caplog):
        """Check that nothing is logged for purely explicit cuts."""
        slab, rpars, *_ = ag100
        rpars.LAYER_CUTS = LayerCuts.from_string('0.35 0.45 0.55 0.65 0.75')
        slab.create_layers(rpars)
        caplog.set_level(logging.INFO)
        _log_auto_layer_cuts(rpars, slab, user_auto_cuts=False)
        assert not caplog.text


class _StopInitializationError(Exception):
    """Raised to stop the initialization at the point of interest."""


def test_auto_cuts_decided_before_bulk_like_below(ag100, tmp_path, mocker):
    """Check that initialization decides from the user's LAYER_CUTS."""
    slab, rpars, *_ = ag100
    rpars.LAYER_CUTS = LayerCuts.from_string('0.4 < dz(1.3)')
    rpars.BULK_LIKE_BELOW = 0.65
    rpars.BULK_REPEAT = None
    mocker.patch(f'{_MODULE}.parameters')  # Do not edit PARAMETERS
    log_cuts = mocker.patch(f'{_MODULE}._log_auto_layer_cuts',
                            side_effect=_StopInitializationError)
    with execute_in_dir(tmp_path), pytest.raises(_StopInitializationError):
        initialization(slab, rpars)
    assert not any(t.is_auto_cut for t in rpars.LAYER_CUTS)
    log_cuts.assert_called_once_with(rpars, slab, user_auto_cuts=True)


class TestPhaseshiftsV0Real:
    """Tests for V0_REAL in the first line of PHASESHIFTS."""

    _generated_title = '      generated 260101-000000'
    _read_title = '      from user'
    _files = {  # id: (max. energy in input file or None, title expected)
        'generated': (None, _generated_title),
        'read': (50, _read_title),
        'rejected': (1, _generated_title),  # Too small energy range
        }
    _user_v0_real = [float(v) for v in _USER_V0_REAL.split()]
    _v0_real = {  # id: (V0_REAL, TensErLEED version, values expected)
        'default': ('default', '2.0.0', _OLD_V0_REAL),
        'old TensErLEED': (_user_v0_real, '1.7.0', _OLD_V0_REAL),
        'similar': ([float(v) + 0.008 for v in _OLD_V0_REAL.split()],
                    '2.0.0',
                    _OLD_V0_REAL),
        'user given': (_user_v0_real, '2.0.0', _USER_V0_REAL),
        }

    @fixture(name='run_until_phaseshifts')
    def factory_run_until_phaseshifts(self, ag100, fake_backend,
                                      tmp_path, mocker):
        """Return a function that runs initialization up to PHASESHIFTS.

        The function returns the first line of the PHASESHIFTS file
        written. Phase shifts are 'generated' by a fake backend.
        """
        slab, rpars, *_ = ag100
        rpars.TL_VERSION = Version('2.0.0')
        rpars.paths.tensorleed = tmp_path
        n_blocks = len(slab.sitelist)
        header = f'{n_blocks:3d} {_OLD_V0_REAL}'

        def _make_phaseshifts(max_energy):  # In Hartree
            return [(energy, [[0.5]*19]*n_blocks)
                    for energy in (0.1, max_energy)]

        fake_backend(
            'phaseshifts',
            result=(header + self._generated_title, _make_phaseshifts(50)),
            )
        rpars.BACKEND['phaseshifts'] = 'fake'
        mocker.patch(f'{_MODULE}.parameters')  # Do not edit PARAMETERS
        mocker.patch(f'{_MODULE}.phaseshifts.plot_phaseshifts')
        mocker.patch(f'{_MODULE}.calc_and_write_beamlist',
                     side_effect=_StopInitializationError)

        def _run(v0_real, max_energy):
            rpars.V0_REAL = v0_real
            path = tmp_path / 'PHASESHIFTS'
            if max_energy:
                writePHASESHIFTS(header + self._read_title,
                                 _make_phaseshifts(max_energy),
                                 path)
            with execute_in_dir(tmp_path), \
                    pytest.raises(_StopInitializationError):
                initialization(slab, rpars)
            firstline, *_ = path.read_text(encoding='utf-8').splitlines()
            assert firstline == rpars.phaseshifts_firstline.rstrip()
            assert firstline.startswith(f'{n_blocks:3d} ')
            return firstline[4:]
        return _run

    def test_not_rundgren(self, run_until_phaseshifts, ag100, caplog):
        """Check that a user V0_REAL of another type is ignored."""
        _, rpars, *_ = ag100
        max_energy, _ = self._files['read']
        firstline = run_until_phaseshifts('-10.0', max_energy)
        assert firstline == _OLD_V0_REAL + self._generated_title
        assert _IGNORED_LOG in caplog.text
        assert rpars.halt == 2  # pylint: disable=magic-value-comparison

    @parametrize(case=_v0_real.values(), ids=_v0_real)
    @parametrize(file=_files.values(), ids=_files)
    def test_rundgren(self, case, file, run_until_phaseshifts, ag100):
        """Check V0_REAL in the first line of PHASESHIFTS. See #675."""
        v0_real, version, expect = case
        max_energy, title = file
        _, rpars, *_ = ag100
        rpars.TL_VERSION = Version(version)
        firstline = run_until_phaseshifts(v0_real, max_energy)
        assert firstline == expect + title
