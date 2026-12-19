"""Tests for module fd_optimization of viperleed.calc.sections."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-03-25'
__license__ = 'GPLv3+'

import logging
from types import SimpleNamespace

import numpy as np
import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.beam_incidence import (
    BeamIncidence,
    )
from viperleed.calc.classes.rparams.special.energy_range import (
    TheoEnergies,
    )
from viperleed.calc.files.parameters import ParameterInterpreter
from viperleed.calc.files.parameters.utils import Assignment
from viperleed.calc.files.parameters.write import ModifiedParameterValue
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.sections.fd_optimization import (
    FullDynamicScalingSymmetryError,
    )
from viperleed.calc.sections.fd_optimization import _replace_incidence_angle
from viperleed.calc.sections.fd_optimization import fd_optimization
from viperleed.calc.sections.fd_optimization import get_fd_r

_MODULE = 'viperleed.calc.sections.fd_optimization'


def _run_fd_optimization(slab, rpars, mocker, workdir):
    """Run fd_optimization in `workdir` without compiling or writing."""
    rpars.FORTRAN_COMP = ['gfortran', '']
    rpars.N_CORES = 1
    mocker.patch(f'{_MODULE}.iofdopt')
    with execute_in_dir(workdir):
        fd_optimization(slab, rpars)


class TestReplaceIncidenceAngle:
    """Tests for the _replace_incidence_angle helper."""

    _valid = {
        'theta': ('theta', 20, (20.0, 50.0)),
        'theta negative': ('theta', -30, (30.0, 230.0)),
        'theta beyond grazing': ('theta', 95, (90.0, 50.0)),
        'theta beyond negative grazing': ('theta', -95, (90.0, 230.0)),
        'phi': ('phi', 70, (10.0, 70.0)),
        'phi above 360': ('phi', 370, (10.0, 10.0)),
        'phi 360': ('phi', 360, (10.0, 0.0)),
        'phi negative': ('phi', -20, (10.0, 340.0)),
        }

    @parametrize('which,value,expect', _valid.values(), ids=_valid)
    def test_replace(self, which, value, expect):
        """Check the incidence obtained by replacing one angle."""
        rpars = Rparams()
        rpars.BEAM_INCIDENCE = BeamIncidence(10, 50)
        incidence = _replace_incidence_angle(rpars, which, value)
        assert (incidence.theta, incidence.phi) == expect
        assert rpars.BEAM_INCIDENCE == BeamIncidence(10, 50)  # Unchanged

    def test_replace_theta_wraps_phi(self):
        """Check that a phi of 360 degrees becomes zero."""
        rpars = Rparams()
        rpars.BEAM_INCIDENCE = BeamIncidence(10, 360)
        incidence = _replace_incidence_angle(rpars, 'theta', 20)
        assert (incidence.theta, incidence.phi) == (20, 0)


class TestGetFdR:
    """Tests for the get_fd_r function."""

    @fixture(name='mock_args')
    def fixture_mock_args(self, mocker, tmp_path):
        """Return arguments for get_fd_r."""
        return (mocker.MagicMock(name='slab'),
                Rparams(),
                tmp_path/'fd_op_partial')

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        return {
            'refcalc': mocker.patch('viperleed.calc.sections.refcalc.refcalc'),
            'r_factor': mocker.patch(f'{_MODULE}.section_rfactor',
                                     return_value=mocker.MagicMock()),
            'copy': mocker.patch('shutil.copy2'),
            }

    def test_success(self, mock_args, mocks, tmp_path, caplog):
        """Check results of a successful call."""
        slab, rpars, workdir = mock_args
        with execute_in_dir(tmp_path), caplog.at_level(logging.WARNING):
            rfactor, rfactor_per_beam = get_fd_r(*mock_args)
        assert rfactor is rpars.last_R
        assert rfactor_per_beam is mocks['r_factor'].return_value
        assert rpars.TENSOR_OUTPUT == [0]  # All off
        assert workdir.is_dir()
        assert (workdir/rpars.paths.compile_logs.name).is_dir()

        mocks['refcalc'].assert_called_once_with(slab,
                                                 rpars,
                                                 parent_dir=tmp_path)
        mocks['r_factor'].assert_called_once_with(slab, rpars, 11)
        mocks['copy'].assert_any_call(tmp_path/'BEAMLIST', workdir)
        mocks['copy'].assert_any_call(tmp_path/'PHASESHIFTS', workdir)
        assert not caplog.text

    def test_negative_theta(self, mock_args, mocks, tmp_path, caplog):
        """Check successful call with a negative THETA."""
        _, rpars, _ = mock_args
        rpars.BEAM_INCIDENCE = BeamIncidence(-30, 50)
        used_in_refcalc = []

        def _store_incidence(_, rpars, **__):
            used_in_refcalc.append(tuple(rpars.BEAM_INCIDENCE))

        mocks['refcalc'].side_effect = _store_incidence
        self.test_success(mock_args, mocks, tmp_path, caplog)
        expect_incidence = (30, 230)
        assert used_in_refcalc == [expect_incidence]
        assert tuple(rpars.BEAM_INCIDENCE) == expect_incidence

    _phi = {
        'phi 360': ((10, 360), (10, 0)),
        'phi below 360': ((10, 50), (10, 50)),
        'normal incidence': ((0, 0), (0, 0)),
        }

    @parametrize('incidence,expect', _phi.values(), ids=_phi)
    # pylint: disable-next=too-many-arguments,too-many-positional-arguments
    def test_phi_wrapped(self, incidence, expect,
                         mock_args, mocks, tmp_path, caplog):
        """Check that the calculation runs with phi in [0, 360)."""
        _, rpars, _ = mock_args
        rpars.BEAM_INCIDENCE = BeamIncidence(*incidence)
        used_in_refcalc = []

        def _store_incidence(_, rpars, **__):
            incidence = rpars.BEAM_INCIDENCE
            used_in_refcalc.append((incidence.theta, incidence.phi))

        mocks['refcalc'].side_effect = _store_incidence
        self.test_success(mock_args, mocks, tmp_path, caplog)
        assert used_in_refcalc == [expect]

    _raises = {
        'copy': OSError,
        'refcalc': Exception,
        'r_factor': Exception,
        }

    @parametrize('callee,exc', _raises.items(), ids=_raises)
    # pylint: disable-next=too-many-arguments  # 4/7 are fixtures
    def test_raises(self, callee, exc, mock_args, mocks, tmp_path, caplog):
        """Check complaints when failing to execute a `callee`."""
        mocks[callee].side_effect = exc
        with pytest.raises(exc):
            with execute_in_dir(tmp_path):
                get_fd_r(*mock_args)
        assert caplog.text


class TestOptimizeIncidence:
    """Tests for fd_optimization of the angles of BEAM_INCIDENCE."""

    @fixture(name='optimize')
    def fixture_optimize(self, mocker, tmp_path):
        """Return a function that optimizes an incidence angle."""
        def _fake_r(_, rpars, workdir):
            angle = float(workdir.name.split('_')[-1])
            return (angle - rpars.fake_minimum)**2, []

        def _run(which, incidence, minimum):
            rpars = Rparams()
            ParameterInterpreter(rpars).interpret_beam_incidence(
                Assignment(incidence, 'BEAM_INCIDENCE')
                )
            rpars.OPTIMIZE['which'] = which
            rpars.fake_minimum = minimum
            mocker.patch(f'{_MODULE}.get_fd_r', side_effect=_fake_r)
            written = []

            def _store_written(rpars, param, **_):
                modified = ModifiedParameterValue(param, rpars, original=None)
                written.append(modified.fmt_value)

            mocker.patch(f'{_MODULE}.parameters.modify',
                         side_effect=_store_written)
            slab = SimpleNamespace(check_atom_collisions=lambda *_: None)
            _run_fd_optimization(slab, rpars, mocker, tmp_path)
            return written

        return _run

    _written = {
        'theta, phi 360': (('theta', 'THETA 10, PHI 360', 11.0),
                           'THETA 11.0000, PHI 0.0000'),
        'theta beyond grazing': (('theta', 'THETA 89, PHI 30', 90.3),
                                 'THETA 90.0000, PHI 30.0000'),
        'theta below grazing': (('theta', 'THETA 10, PHI 30', -90.3),
                                'THETA 90.0000, PHI 210.0000'),
        }

    @parametrize('args,expect', _written.values(), ids=_written)
    def test_written(self, args, expect, optimize):
        """Check the BEAM_INCIDENCE written to PARAMETERS."""
        assert optimize(*args) == [expect]

    _clipped = {
        'beyond grazing': (('THETA 89, PHI 30', 90.3),
                           ('THETA = 90.3000', 'THETA = 90.0000')),
        'below grazing': (('THETA 10, PHI 30', -90.3),
                          ('THETA = -90.3000', 'THETA = 90.0000',
                           'PHI = 210.0000 (turned by 180 degrees)')),
        'within range': (('THETA 80, PHI 30', 85.0), ()),
        }

    @parametrize('args,logged', _clipped.values(), ids=_clipped)
    def test_clipped_theta_warns(self, args, logged, optimize, caplog):
        """Check a warning when the optimised THETA is clipped."""
        with caplog.at_level(logging.WARNING, logger=_MODULE):
            optimize('theta', *args)
        clipped_msg = 'beyond grazing incidence'
        assert (clipped_msg in caplog.text) is bool(logged)
        assert all(value in caplog.text for value in logged)


class _TrialStartedError(Exception):
    """Raised instead of running the first full-dynamic trial."""


_CELLS = {  # a and b as columns, as in Slab.ab_cell
    'square': np.eye(2),
    'rectangular': np.array([[1.0, 0.0], [0.0, 1.5]]),
    'hexagonal': np.array([[1.0, -0.5], [0.0, np.sqrt(3) / 2]]),
    }


def _direction(direction):
    """Return the direction of a mirror from the end of a group name."""
    if not direction:
        return None
    (direction,) = direction
    return np.array([int(i) for i in direction.rstrip(']').split()])


class TestOptimizeScaling:
    """Tests for fd_optimization of the unit-cell size."""

    @fixture(name='optimize')
    def fixture_optimize(self, mocker, tmp_path):
        """Return a function that starts optimizing the cell size."""
        def _run(which, cell, group, **bulk_kwargs):
            # cell is the shape of the bulk cell. bulk_kwargs may give
            # bulk_group, symmetry_bulk and superlattice.
            bulk_group = bulk_kwargs.pop('bulk_group', None)
            symmetry_bulk = bulk_kwargs.pop('symmetry_bulk', None)
            superlattice = np.array(bulk_kwargs.pop('superlattice', np.eye(2)),
                                    dtype=float)
            assert not bulk_kwargs, f'Unknown keys: {bulk_kwargs}'
            rpars = Rparams()
            rpars.OPTIMIZE['which'] = which
            rpars.SUPERLATTICE = superlattice
            rpars.THEO_ENERGIES = TheoEnergies(20, 100, 2)
            if symmetry_bulk:
                rpars.SYMMETRY_BULK = {'group': symmetry_bulk}
            bulk = SimpleNamespace(foundplanegroup=bulk_group or group,
                                   celltype=cell,
                                   get_bulk_3d_str=lambda: 'None')
            hermann, *direction = group.split('[')
            slab = SimpleNamespace(
                ab_cell=_CELLS[cell].dot(superlattice.T),
                planegroup=hermann,
                orisymplane=SimpleNamespace(par=_direction(direction)),
                bulkslab=bulk,
                check_atom_collisions=lambda *_: None,
                )
            mocker.patch(f'{_MODULE}.apply_scaling')
            # The first trial raises _TrialStartedError
            mocker.patch(f'{_MODULE}.get_fd_r', side_effect=_TrialStartedError)
            _run_fd_optimization(slab, rpars, mocker, tmp_path)

        return _run

    _c2x2 = ((1, 1), (-1, 1))
    _both = ('SYMMETRY_FIX', 'SYMMETRY_BULK')
    _fix = ('SYMMETRY_FIX',)
    _bulk = ('SYMMETRY_BULK',)
    _refused = {
        'a, p4m': ({'which': 'a', 'cell': 'square', 'group': 'p4m'}, _both),
        'b, p4m': ({'which': 'b', 'cell': 'square', 'group': 'p4m'}, _both),
        'a, p3m1': (
            {'which': 'a', 'cell': 'hexagonal', 'group': 'p3m1'},
            _both,
            ),
        'b, p3m1': (
            {'which': 'b', 'cell': 'hexagonal', 'group': 'p3m1'},
            _both,
            ),
        'a, p6m': ({'which': 'a', 'cell': 'hexagonal', 'group': 'p6m'}, _both),
        'b, p6m': ({'which': 'b', 'cell': 'hexagonal', 'group': 'p6m'}, _both),
        'bulk lowered': (
            {'which': 'a', 'cell': 'square', 'group': 'p4m',
             'bulk_group': 'pmm'},
            _fix,
            ),
        'surface lowered': (
            {'which': 'a', 'cell': 'square', 'group': 'pmm',
             'bulk_group': 'p4m'},
            _bulk,
            ),
        'square cm[1 1], bulk pmm': (
            {'which': 'a', 'cell': 'square', 'group': 'cm[1 1]',
             'bulk_group': 'pmm'},
            _fix,
            ),
        'square cm[1 1], SYMMETRY_BULK pmm': (
            {'which': 'b', 'cell': 'square', 'group': 'cm[1 1]',
             'bulk_group': 'p4m', 'symmetry_bulk': 'pmm'},
            _fix,
            ),
        'SYMMETRY_BULK cm[1 1]': (
            {'which': 'a', 'cell': 'square', 'group': 'pmm',
             'bulk_group': 'p4m', 'symmetry_bulk': 'cm[1 1]'},
            _bulk,
            ),
        'hexagonal cm[1 1], bulk p2': (
            {'which': 'b', 'cell': 'hexagonal', 'group': 'cm[1 1]',
             'bulk_group': 'p2'},
            _fix,
            ),
        'hexagonal cm[1 1], SYMMETRY_BULK cm[1 1]': (
            {'which': 'a', 'cell': 'hexagonal', 'group': 'cm[1 1]',
             'bulk_group': 'p6m', 'symmetry_bulk': 'cm[1 1]'},
            _both,
            ),
        'c(2x2), SYMMETRY_BULK pmm': (
            {'which': 'a', 'cell': 'square', 'group': 'pmm',
             'bulk_group': 'p4m', 'symmetry_bulk': 'pmm',
             'superlattice': _c2x2},
            _bulk,
            ),
        'SYMMETRY_BULK not fitting, found group breaks': (
            {'which': 'a', 'cell': 'hexagonal', 'group': 'p2',
             'bulk_group': 'p6m', 'symmetry_bulk': 'p4m'},
            _bulk,
            ),
        }

    @parametrize('kwargs,params', _refused.values(), ids=_refused)
    def test_refused(self, kwargs, params, optimize):
        """Check that a scaling breaking a group is refused early."""
        # Raising FullDynamicScalingSymmetryError, rather than
        # _TrialStartedError, means that no trial ran.
        with pytest.raises(FullDynamicScalingSymmetryError) as exc_info:
            optimize(**kwargs)
        msg = str(exc_info.value)
        assert 'OPTIMIZE ab' in msg
        for param in self._both:
            assert (param in msg) is (param in params)

    _allowed = {
        'a, pmm': {'which': 'a', 'cell': 'rectangular', 'group': 'pmm'},
        'b, pmm': {'which': 'b', 'cell': 'rectangular', 'group': 'pmm'},
        'a, pm[1 0]': {
            'which': 'a', 'cell': 'rectangular', 'group': 'pm[1 0]',
            'bulk_group': 'pmm',
            },
        'b, pmg[0 1]': {
            'which': 'b', 'cell': 'rectangular', 'group': 'pmg[0 1]',
            'bulk_group': 'pmm',
            },
        'a, p2': {'which': 'a', 'cell': 'hexagonal', 'group': 'p2'},
        'a, p4m lowered': {
            'which': 'a', 'cell': 'square', 'group': 'pmm',
            'symmetry_bulk': 'pmm',
            },
        'a, pm[1 0] lowered': {
            'which': 'a', 'cell': 'square', 'group': 'pm[1 0]',
            'bulk_group': 'p4m', 'symmetry_bulk': 'pmm',
            },
        'c(2x2), SYMMETRY_BULK cm[1 1]': {
            'which': 'a', 'cell': 'square', 'group': 'pmm',
            'bulk_group': 'p4m', 'symmetry_bulk': 'cm[1 1]',
            'superlattice': _c2x2,
            },
        'a, unknown group': {
            'which': 'a', 'cell': 'square', 'group': 'unknown',
            'bulk_group': 'unknown',
            },
        'ab, p4m': {'which': 'ab', 'cell': 'square', 'group': 'p4m'},
        'abc, p4m': {'which': 'abc', 'cell': 'square', 'group': 'p4m'},
        'c, p4m': {'which': 'c', 'cell': 'square', 'group': 'p4m'},
        'ab, p6m': {'which': 'ab', 'cell': 'hexagonal', 'group': 'p6m'},
        'ab, square cm[1 1]': {
            'which': 'ab', 'cell': 'square', 'group': 'cm[1 1]',
            },
        }

    @parametrize(kwargs=_allowed.values(), ids=_allowed)
    def test_allowed(self, kwargs, optimize):
        """Check that scalings keeping the plane group start trials."""
        with pytest.raises(_TrialStartedError):
            optimize(**kwargs)

    def test_superstructure_bulk_shape(self, optimize):
        """Check the shape of the bulk scaled under a c(2x2) slab."""
        with pytest.raises(FullDynamicScalingSymmetryError) as exc_info:
            optimize(**self._refused['c(2x2), SYMMETRY_BULK pmm'][0])
        assert 'scaled bulk cell is rhombic' in str(exc_info.value)
