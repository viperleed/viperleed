"""Tests for the checks of experimental beams during initialization."""

__authors__ = (
    'Alexandra M. Imre (@alexmiame)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-23'
__license__ = 'GPLv3+'

import logging
from pathlib import Path
import shutil

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.files import beams as iobeams
from viperleed.calc.files import parameters
from viperleed.calc.files import poscar
from viperleed.calc.files import vibrocc
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.version import Version
from viperleed.calc.sections.initialization import BeamsNotInBeamlistError
from viperleed.calc.sections.initialization import initialization

from ....helpers import TEST_DATA


_TILTED = 'BEAM_INCIDENCE = THETA 2, PHI 0'
_DOMAINS = TEST_DATA / 'domains/silver_and_bismuth/initialization'
_SINGLE = TEST_DATA / 'Ag(100)/initialization'


def _write_inputs(beams, max_energy, params):
    """Edit EXPBEAMS.csv and PARAMETERS in the current directory."""
    # All beams have data over the whole energy range. The range
    # used in the calculation is 3 eV larger at both ends.
    header = ', '.join(('E', *(f'({h}|{k})' for h, k in beams)))
    rows = (', '.join((str(energy), *('1.0' for _ in beams)))
            for energy in range(100, max_energy - 2))
    Path('EXPBEAMS.csv').write_text('\n'.join((header, *rows)),
                                    encoding='utf-8')
    param_file = Path('PARAMETERS')
    lines = [line for line in param_file.read_text('utf-8').splitlines()
             if not line.startswith('THEO_ENERGIES')]
    param_file.write_text('\n'.join((*lines, *params, '')), encoding='utf-8')


def _read_parameters(slab=None):
    """Return an Rparams from the current directory."""
    rpars = parameters.read()
    parameters.interpret(rpars, slab=slab, silent=True)
    rpars.TL_VERSION = Version('1.7.6')
    rpars.paths.home = rpars.paths.tensorleed = Path.cwd()  # Not used
    return rpars


@fixture(name='run_single')
def factory_run_single(tmp_path):
    """Initialize Ag(100) with some EXPBEAMS and return its Rparams."""
    def _run(beams, max_energy, *params, ivbeams=None):
        work = tmp_path / 'work'
        shutil.copytree(_SINGLE, work)
        with execute_in_dir(work):
            _write_inputs(beams, max_energy, params)
            slab = poscar.read()
            rpars = _read_parameters(slab)
            slab.full_update(rpars)
            rpars.updateDerivedParams()
            vibrocc.readVIBROCC(rpars, slab)
            slab.full_update(rpars)
            if ivbeams:
                Path('IVBEAMS').write_text(ivbeams, encoding='utf-8')
                rpars.ivbeams = iobeams.readIVBEAMS()
                rpars.ivbeams_sorted = False
                rpars.fileLoaded['IVBEAMS'] = True
            initialization(slab, rpars)
        return rpars
    return _run


@fixture(name='run_domains')
def factory_run_domains(tmp_path):
    """Initialize two (1x1) domains and return the main Rparams."""
    def _run(beams, max_energy, *params, domain_params=''):
        home = tmp_path / 'home'
        work = home / 'work'
        shutil.copytree(_DOMAINS, home)
        for domain in ('silver', 'bismuth'):
            shutil.copy2(home / '_expect/work' / domain / 'PHASESHIFTS',
                         home / domain)
            with (home / domain / 'PARAMETERS').open('a') as param_file:
                param_file.write(f'\n{domain_params}\n')
        with execute_in_dir(home):
            _write_inputs(beams, max_energy, params)
            rpars = _read_parameters()
        work.mkdir()
        for file in ('EXPBEAMS.csv', 'PARAMETERS'):
            shutil.copy2(home / file, work)
        with execute_in_dir(work):
            initialization(None, rpars)
        return rpars
    return _run


def _hk(beams):
    """Return a set of the indices of beams."""
    return {b.hk for b in beams}


def _evanescent_warnings(caplog):
    """Return the logged warnings about evanescent beams."""
    return [r.getMessage() for r in caplog.records
            if r.levelno == logging.WARNING
            and 'are evanescent' in r.getMessage()]


class TestSingleDomain:
    """Tests for a calculation with one structure only."""

    # In Ag(100), at normal incidence, (4, 0) emerges at 290 eV and
    # (5, 0) at 453 eV. BEAMLIST contains (5, 0), but not (6, 0).
    # Up to 403 eV, (4, 0) would need SCREEN_APERTURE = 116.
    _params = {
        'normal incidence': (),
        'tilted': (_TILTED,),
        'tilted, average as normal': (_TILTED, 'AVERAGE_BEAMS = 0 0'),
        }

    @parametrize(params=_params.values(), ids=_params)
    def test_outside_aperture(self, params, run_single, caplog):
        """Check that beams outside SCREEN_APERTURE are calculated."""
        rpars = run_single([(1, 0), (-4, 0), (4, 0)], 403, *params)
        assert _hk(rpars.ivbeams) == {(1, 0), (4, 0)}
        # Beams outside SCREEN_APERTURE are recognized as equivalent
        assert _hk(rpars.expbeams) == {(1, 0), (-4, 0)}
        assert not _evanescent_warnings(caplog)

    def test_outside_aperture_no_average(self, run_single):
        """Check beams outside SCREEN_APERTURE without averaging."""
        beams = {(1, 0), (-4, 0), (4, 0)}
        rpars = run_single(beams, 403, _TILTED, 'AVERAGE_BEAMS = off')
        assert _hk(rpars.ivbeams) == _hk(rpars.expbeams) == beams

    @parametrize(params=((), ('AVERAGE_BEAMS = off',)))
    def test_not_in_beamlist(self, params, run_single, caplog):
        """Check complaints with beams that cannot be calculated."""
        beams = (1, 0), (5, 0), (-6, 0), (40, 0)
        with pytest.raises(BeamsNotInBeamlistError) as exc_info:
            run_single(beams, 403, *params)
        msg = str(exc_info.value)
        assert 'calculated: (-6| 0), (40| 0). They' in msg
        for to_check in ('EXPBEAMS', 'POSCAR', 'THEO_ENERGIES'):
            assert to_check in msg
        assert msg in caplog.text

    def test_evanescent(self, run_single, caplog):
        """Check the warning for beams that are in BEAMLIST only."""
        rpars = run_single([(1, 0), (5, 0)], 403)
        warning, = _evanescent_warnings(caplog)
        assert 'intensity: ( 5| 0) (emerges at 453.4 eV). Check' in warning
        assert rpars.halt == 1
        assert _hk(rpars.ivbeams) == {(1, 0), (5, 0)}

    def test_evanescent_only_one_side(self, run_single, caplog):
        """Check that BEAM_INCIDENCE is considered for the warning."""
        # (5, 0) emerges at 423 eV, (-5, 0) at 486 eV
        run_single([(1, 0), (5, 0), (-5, 0)], 453, _TILTED)
        warning, = _evanescent_warnings(caplog)
        assert 'intensity: (-5| 0) (emerges at' in warning

    def test_ivbeams_given(self, run_single, caplog):
        """Check that there are only warnings with an IVBEAMS file."""
        rpars = run_single([(1, 0), (40, 0)], 403, ivbeams='h k\n1 0\n5 0\n')
        assert _hk(rpars.ivbeams) == {(1, 0), (5, 0)}
        warning, = _evanescent_warnings(caplog)
        # IVBEAMS given by the user may contain evanescent beams
        assert '(40| 0)' in warning
        assert '( 5| 0)' not in warning

    def test_wrong_superlattice(self, run_single, caplog):
        """Check that a beam not in SUPERLATTICE does not raise."""
        rpars = run_single([(1, 0), ('1/3', 0)], 403)
        assert _hk(rpars.ivbeams) == {(1, 0)}
        assert not _evanescent_warnings(caplog)


@parametrize(aperture=(0, 10, 110, 180))
class TestScreenApertureIrrelevant:
    """Check that SCREEN_APERTURE has no effect on beams (#645)."""

    # None of the expected results below depends on the aperture.
    # At 110 degrees (default), (1, 0) is on the screen, (4, 0) and
    # (5, 0) are not. At 0 and 10 degrees, none of them is.

    @parametrize(average=(True, False))
    def test_ivbeams_generated(self, aperture, average, run_single, caplog):
        """Check the beams used when generating IVBEAMS."""
        beams = {(1, 0), (4, 0), (-4, 0), (5, 0)}
        params = [f'SCREEN_APERTURE = {aperture}']
        if not average:
            params.append('AVERAGE_BEAMS = off')
        rpars = run_single(sorted(beams), 403, *params)
        inequivalent_iv = {(1, 0), (4, 0), (5, 0)}
        inequivalent_exp = {(1, 0), (-4, 0), (5, 0)}  # The first ones
        assert _hk(rpars.ivbeams) == (inequivalent_iv if average else beams)
        assert _hk(rpars.expbeams) == (inequivalent_exp if average else beams)
        warning, = _evanescent_warnings(caplog)
        assert 'intensity: ( 5| 0) (emerges at 453.4 eV). Check' in warning

    def test_ivbeams_given(self, aperture, run_single):
        """Check the beams used when there is an IVBEAMS file."""
        rpars = run_single([(1, 0), (-4, 0), (4, 0)], 403,
                           f'SCREEN_APERTURE = {aperture}',
                           ivbeams='h k\n1 0\n4 0\n')
        assert _hk(rpars.ivbeams) == {(1, 0), (4, 0)}
        assert _hk(rpars.expbeams) == {(1, 0), (-4, 0)}

    def test_not_in_beamlist(self, aperture, run_single):
        """Check complaints with beams that cannot be calculated."""
        with pytest.raises(BeamsNotInBeamlistError) as exc_info:
            run_single([(1, 0), (4, 0), (5, 0), (40, 0)], 403,
                       f'SCREEN_APERTURE = {aperture}')
        assert 'calculated: (40| 0). They' in str(exc_info.value)

    def test_domains(self, aperture, run_domains):
        """Check the beams used in a multi-domain calculation."""
        param = f'SCREEN_APERTURE = {aperture}'
        rpars = run_domains([(1, 0), (-4, 0), (4, 0)], 403, param,
                            domain_params=param)
        assert _hk(rpars.ivbeams) == {(1, 0), (4, 0)}
        assert _hk(rpars.expbeams) == {(1, 0), (-4, 0)}


class TestDomains:
    """Tests for a calculation with multiple structural domains."""

    def test_not_in_beamlist(self, run_domains):
        """Check complaints with beams that cannot be calculated."""
        with pytest.raises(BeamsNotInBeamlistError, match=r'\(40\| 0\)'):
            run_domains([(1, 0), (40, 0)], 403)

    def test_evanescent(self, run_domains, caplog):
        """Check the warning for beams that are in BEAMLIST only."""
        run_domains([(1, 0), (5, 0)], 403)
        warning, = _evanescent_warnings(caplog)
        assert '( 5| 0) (emerges at' in warning
