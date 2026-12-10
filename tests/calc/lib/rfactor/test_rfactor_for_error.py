"""Tests for the Python R factor in error mode, on real data."""

__authors__ = ('Florian Kraushofer (@fkraushofer)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-09'
__license__ = 'GPLv3+'

import copy

import numpy as np
import pytest

from viperleed.calc.classes.rparams.defaults import NO_VALUE
from viperleed.calc.classes.rparams.special.energy_range import IVShiftRange
from viperleed.calc.classes.rparams.special.r_factor_type import RFactorType
from viperleed.calc.files import iorfactor
from viperleed.calc.files.beams import readOUTBEAMS
from viperleed.calc.sections import errorcalc
from viperleed.calc.sections import rfactor as rfactor_section

from .conftest import make_rparams
from .conftest import run_new_rfactor_with_correspondence


_TYPES = tuple(r_type.name.lower() for r_type in RFactorType)
_STEP = 0.5
_N_VARIATIONS = 4
# A V0r (eV) away from the best V0r of every R factor for the
# fe2o3-012-1x1 data (0.5 or 1.5 eV).
_FIXED_V0R = -2.0


def _make_variations(theobeams, n_variations):
    """Return n_variations distinct copies of theobeams.

    Only the energies shared by all beams are kept, as superpos
    writes the same energies for all beams.
    """
    common = set.intersection(*(set(beam.intens) for beam in theobeams))
    variations = []
    for n_var in range(n_variations):
        beams = copy.deepcopy(theobeams)
        for i_beam, beam in enumerate(beams):
            beam.intens = {
                energy: intensity * (1 + 0.1*n_var*np.cos(energy/10 + i_beam))
                for energy, intensity in beam.intens.items()
                if energy in common
                }
        variations.append(beams)
    return variations


def _superpos_text(variations):
    """Return the text of a superpos output with all variations.

    Parameters
    ----------
    variations : Sequence of Sequence of Beam
        The beams of each variation. All must have the same energies.

    Returns
    -------
    str
        Text in the format of the superpos output.
    """
    beams = variations[0]
    lines = ['title', f'{len(beams):4d}']
    lines.extend(f'{i:4d} {float(beam.hk[0])} {float(beam.hk[1])} 1'
                 for i, beam in enumerate(beams, start=1))
    for energy in sorted(beams[0].intens):
        for n_var, var_beams in enumerate(variations, start=1):
            values = (repr(float(beam.intens[energy]))
                      for beam in var_beams)
            lines.append(f'{energy:7.2f}{n_var/10000:7.4f} '
                         + ' '.join(values))
    return '\n'.join(lines) + '\n'


@pytest.fixture(name='error_setup')
def fixture_error_setup(fe2o3_012_1x1_dataset, monkeypatch):
    """Return a function making Rparams for superpos error runs.

    Parameters of the returned function: r_type (str). It returns the
    Rparams, the theoretical beams of the variations, and the dataset.
    """
    dataset = fe2o3_012_1x1_dataset
    monkeypatch.setattr(rfactor_section.leedbase,
                        'getBeamCorrespondence',
                        lambda *_: dataset['beam_correspondence'])

    def _make(r_type):
        theobeams = readOUTBEAMS(dataset['theo_file'])
        variations = _make_variations(theobeams, _N_VARIATIONS)
        rpars = make_rparams(dataset,
                             r_type,
                             readOUTBEAMS(dataset['exp_file']),
                             variations[0])
        rpars.IV_SHIFT_RANGE = IVShiftRange(-3.0, 3.0, _STEP)
        rpars.R_FACTOR_LEGACY = False
        rpars.best_v0r = _FIXED_V0R
        rpars.superpos_specout = _superpos_text(variations)
        rpars.theobeams['superpos'] = variations[0]
        # The refcalc ran before, and differs from the superpos output
        rpars.refcalc_fdout = _superpos_text(variations[1:2])
        rpars.theobeams['refcalc'] = variations[1]
        return rpars, variations

    return _make


@pytest.mark.parametrize('r_type', _TYPES)
def test_for_error_returns_r_per_variation(r_type, error_setup,
                                           fe2o3_012_1x1_dataset,
                                           monkeypatch):
    """Check one overall R per variation, as at the fixed best V0r."""
    rpars, variations = error_setup(r_type)
    r_factors = rfactor_section.rfactor(None, rpars, 12, for_error=True)
    assert len(r_factors) == _N_VARIATIONS
    assert len(set(r_factors)) == _N_VARIATIONS
    for r_error, theobeams in zip(r_factors, variations):
        reference, _ = error_setup(r_type)
        reference.IV_SHIFT_RANGE = IVShiftRange(_FIXED_V0R,
                                                _FIXED_V0R,
                                                _STEP)
        run_new_rfactor_with_correspondence(
            monkeypatch,
            fe2o3_012_1x1_dataset['beam_correspondence'],
            reference,
            theobeams,
            name='superpos',
            )
        assert r_error == reference.last_R


@pytest.mark.parametrize('r_type', _TYPES)
def test_for_error_leaves_rparams_untouched(r_type, error_setup,
                                            monkeypatch, tmp_path):
    """Check that error mode stores nothing and writes no PDF."""
    monkeypatch.chdir(tmp_path)
    pdf_calls = []
    monkeypatch.setattr(iorfactor,
                        'write_Rfactorpdf_from_splines',
                        lambda *_, **__: pdf_calls.append(1))
    rpars, _ = error_setup(r_type)
    rpars.PLOT_IV['plot'] = True
    rpars.last_R = 0.5
    rpars.stored_R['superpos'] = (0.5, 0.4, 0.6)
    rfactor_section.rfactor(None, rpars, 12, for_error=True)
    assert rpars.best_v0r == _FIXED_V0R
    assert rpars.last_R == 0.5
    assert rpars.stored_R['superpos'] == (0.5, 0.4, 0.6)
    assert not pdf_calls
    assert not list(tmp_path.iterdir())


def test_for_error_requires_iv_shift_step(error_setup):
    """Check the error if IV_SHIFT_RANGE has no step in error mode."""
    rpars, _ = error_setup('pendry')
    rpars.IV_SHIFT_RANGE = IVShiftRange(-3.0, 3.0, NO_VALUE)
    with pytest.raises(iorfactor.RfactorError, match='no step defined'):
        rfactor_section.rfactor(None, rpars, 12, for_error=True)


def test_for_error_requires_best_v0r(error_setup):
    """Check the error if there is no best V0r in error mode."""
    rpars, _ = error_setup('pendry')
    rpars.best_v0r = None
    with pytest.raises(RuntimeError, match='without a stored'):
        rfactor_section.rfactor(None, rpars, 12, for_error=True)


@pytest.mark.parametrize('prerun', [False, True],
                         ids=['defined', 'step_and_v0r_unset'])
@pytest.mark.parametrize('r_type', _TYPES)
def test_errorcalc_gets_r_per_displacement_step(  # noqa: PLR0913, PLR0917
        r_type, prerun, error_setup, mocker, monkeypatch, tmp_path):
    """Check that errorcalc builds R_Error with one R per step.

    If neither the V0r step nor the best V0r are known, errorcalc
    first runs an R-factor calculation on the refcalc output.
    """
    monkeypatch.chdir(tmp_path)
    rpars, _ = error_setup(r_type)
    if prerun:
        rpars.IV_SHIFT_RANGE = IVShiftRange(-3.0, 3.0, NO_VALUE)
        rpars.best_v0r = None
    steps = [-0.15, -0.05, 0.05, 0.15]
    assert len(steps) == _N_VARIATIONS
    atom = mocker.MagicMock(num=1, el='O', disp_geo={'all': steps})
    atom.displist[0].disp_labels = {'geo': 'z'}
    atom.displist[0].disp_lin_steps = {'geo': steps}
    rpars.search_atlist = [atom]
    rpars.searchpars = [mocker.MagicMock(atom=atom,
                                         steps=len(steps),
                                         el='O',
                                         mode='geo')]
    rpars.disp_blocks = [None]
    rpars.search_index = 0
    monkeypatch.setattr(rpars, 'generateSearchPars', mocker.MagicMock())
    mocker.patch.object(rpars, 'total_energy_range', return_value=100.0)
    # The superpos output is already in rpars.superpos_specout
    module = 'viperleed.calc.sections.errorcalc'
    mocker.patch(f'{module}.section_deltas')
    mocker.patch(f'{module}.section_superpos')
    mocker.patch(f'{module}.readDISPLACEMENTS_block',
                 side_effect=lambda *_, only_mode: only_mode == 'geo')
    generate_csv = mocker.patch(f'{module}.ioerrorcalc.generate_errors_csv',
                                return_value=('', {}))
    for name in ('write_errors_archive',
                 'write_errors_summary_csv',
                 'make_errors_figs',
                 'write_errors_pdf'):
        mocker.patch(f'{module}.ioerrorcalc.{name}')

    errorcalc.errorcalc(mocker.MagicMock(), rpars)

    (errors,), _ = generate_csv.call_args  # .args needs Python 3.8
    assert len(errors) == 1
    assert len(errors[0].rfacs) == _N_VARIATIONS
    assert len(set(errors[0].rfacs)) == _N_VARIATIONS
    assert rpars.best_v0r is not None
    assert rpars.IV_SHIFT_RANGE.has_step


@pytest.mark.parametrize('legacy', [True, False])
def test_for_error_selects_implementation(legacy, error_setup, mocker):
    """Check that R_FACTOR_LEGACY selects the R factor for errors."""
    rpars, _ = error_setup('pendry')
    rpars.R_FACTOR_LEGACY = legacy
    legacy_result = [0.1, 0.2]
    python_result = [0.3, 0.4]
    run_legacy = mocker.patch.object(rfactor_section,
                                     'run_legacy_rfactor',
                                     return_value=legacy_result)
    run_python = mocker.patch.object(rfactor_section,
                                     'run_new_rfactor_for_error',
                                     return_value=python_result)
    result = rfactor_section.rfactor(None, rpars, 12, for_error=True)
    if legacy:
        assert result is legacy_result
        run_legacy.assert_called_once()
        assert run_legacy.call_args[0][2] is True  # for_error
        run_python.assert_not_called()
    else:
        assert result is python_result
        run_python.assert_called_once()
        run_legacy.assert_not_called()
