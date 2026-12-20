"""Tests for helper functions of a multi-domain initialization."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-02-07'
__license__ = 'GPLv3+'

from copy import deepcopy
import logging
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.backends import registry as backends
from viperleed.calc.backends.errors import BackendCheckError
from viperleed.calc.classes.beam import Beam
from viperleed.calc.classes.rparams.defaults import NO_VALUE
from viperleed.calc.classes.rparams.domain_params import DomainParameters
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.beam_incidence import (
    BeamIncidence,
    )
from viperleed.calc.classes.rparams.special.energy_range import TheoEnergies
from viperleed.calc.classes.rparams.special.l_max import LMax
from viperleed.calc.classes.slab import AlreadyMinimalError
from viperleed.calc.files import parameters
from viperleed.calc.files.parameters.errors import ParameterConflictError
from viperleed.calc.files.parameters.utils import Assignment
from viperleed.calc.files.parameters.write import modify
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.string_utils import strip_comments
from viperleed.calc.lib.version import Version
from viperleed.calc.sections import initialization as _init_module
from viperleed.calc.sections.initialization import _check_domain_backends
from viperleed.calc.sections.initialization import _check_domain_consistent
from viperleed.calc.sections.initialization import _inherit_from_main
from viperleed.calc.sections.initialization import _make_domain_workdir
from viperleed.calc.sections.initialization import _read_inputs_for_domain
from viperleed.calc.sections.initialization import _set_lmax_from_domains
from viperleed.calc.sections.initialization import init_domains
from viperleed.calc.sections.initialization import initialization

_MAIN_LMAX = {  # id: (main LMAX, expected LMAX)
    'not given': (LMax(), LMax(NO_VALUE, 12)),  # Only the max is set
    'single value': (LMax(9), LMax(9)),
    'range': (LMax(7, 10), LMax(7, 10)),
    }
_MODULE = 'viperleed.calc.sections.initialization'


def _write_tensors_beams(tensors_dir, beams_hk):
    """Write a refcalc-fd.out with `beams_hk`, in this order."""
    lines = [' system name', f'{len(beams_hk):5d}']
    lines.extend(f'{i:5d}{h:10.5f}{k:10.5f}  1'
                 for i, (h, k) in enumerate(beams_hk, start=1))
    intensities = ''.join(f'{0.01:14.5E}' for _ in beams_hk)
    lines.append(f'{50:7.2f} 0.0001{intensities}')
    (tensors_dir / 'refcalc-fd.out').write_text('\n'.join(lines) + '\n',
                                                encoding='utf-8')


class TestCheckDomainBackends:
    """Tests for the _check_domain_backends domain helper function."""

    @fixture(name='domain')
    def fixture_domain(self):
        """Return a domain with default backends."""
        domain = DomainParameters('.', 'dummy')
        domain.rpars = Rparams()
        return domain

    def test_check_fails(self, domain, fake_backend):
        """Check complaints for a domain backend that cannot be used."""
        fake_backend('phaseshifts', check_error='not for this domain')
        domain.rpars.BACKEND['phaseshifts'] = 'fake'
        with pytest.raises(BackendCheckError, match='not for this domain'):
            _check_domain_backends(domain, Rparams())

    def test_per_domain_role(self, domain, fake_backend, caplog):
        """Check that a domain can select its phase-shift backend."""
        fake_backend('phaseshifts')
        domain.rpars.BACKEND['phaseshifts'] = 'fake'
        with caplog.at_level(logging.INFO):
            _check_domain_backends(domain, Rparams())
        assert domain.rpars.BACKEND['phaseshifts'] == 'fake'
        assert 'Using phaseshifts backend fake' in caplog.text
        assert not domain.rpars.halt

    def test_per_domain_role_logs(self, domain, fake_backend, mocker):
        """Check that a phase-shift backend of a domain shows its logs."""
        backend_cls = fake_backend('phaseshifts')
        domain.rpars.BACKEND['phaseshifts'] = 'fake'
        attach = mocker.spy(backends, 'attach_plugin_loggers')
        _check_domain_backends(domain, Rparams())
        attach.assert_called_once_with(domain.rpars, ('phaseshifts',))
        assert backend_cls.__module__ in backends._PLUGIN_LOGGERS

    def test_same_as_main(self, domain, caplog):
        """Check that nothing happens with the backends of the main."""
        caplog.set_level(logging.DEBUG, logger=_MODULE)
        _check_domain_backends(domain, Rparams())
        assert domain.rpars.BACKEND == Rparams().BACKEND
        assert not caplog.records

    def test_other_role_ignored(self, domain, fake_backend, caplog):
        """Check that other roles use the backends of the main."""
        caplog.set_level(logging.DEBUG, logger=_MODULE)
        fake_backend('search')
        domain.rpars.BACKEND['search'] = 'fake'
        _check_domain_backends(domain, Rparams())
        assert domain.rpars.BACKEND['search'] == 'tenserleed'
        assert 'BACKEND search = fake' in caplog.text
        assert 'is ignored' in caplog.text
        assert domain.rpars.halt == 1


class TestCheckDomainConsistent:
    """Tests for the _check_domain_consistent domain helper function."""

    main_params = 'THEO_ENERGIES = 50 152 3\n'
    main_beams = (1, 0), (-1, 1), (1/3, -2/3)

    @fixture(name='rpars')
    def fixture_mock_rpars(self, mocker):
        """Create a mock Rparams-like object."""
        return mocker.MagicMock(
            LMAX=mocker.MagicMock(max=5),
            THEO_ENERGIES=TheoEnergies(50, 152, 3),
            BEAM_INCIDENCE=BeamIncidence(0.0, 0.0),
            TL_VERSION=Version('1.6.0'),
            ivbeams=[Beam(hk) for hk in self.main_beams],
            fileLoaded={'IVBEAMS': True}
            )

    @fixture(name='domain')
    def fixture_mock_domain(self, mocker, rpars, tmp_path):
        """Create a mock DomainParameters-like object.

        Its rpars (read from the domain root) agree with the main
        ones, and so do the PARAMETERS file and the beams in its
        Tensors folder. Tests change the latter two with
        write_tensors_params and _write_tensors_beams.
        """
        tensors_dir = tmp_path / 'Tensors' / 'Tensors_001'
        tensors_dir.mkdir(parents=True)
        domain = mocker.MagicMock(
            rpars=deepcopy(rpars),
            refcalc_required=False,
            tensors_dir=tensors_dir,
            )
        domain.__str__.return_value = 'domain fake'
        self.write_tensors_params(domain, self.main_params)
        _write_tensors_beams(tensors_dir, self.main_beams)
        return domain

    @staticmethod
    def write_tensors_params(domain, contents):
        """Write `contents` to the PARAMETERS in the domain Tensors."""
        (domain.tensors_dir / 'PARAMETERS').write_text(contents,
                                                       encoding='utf-8')

    def test_all_consistent(self, domain, rpars, caplog):
        """Check expected behavior if everything is consistent."""
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert not domain.refcalc_required
        assert not caplog.records

    def test_inconsistent_beam_incidence(self, domain, rpars, caplog):
        """Check expected behavior when BEAM_INCIDENCE is mismatched."""
        rpars.TL_VERSION = Version('2.0.0')
        self.write_tensors_params(domain, self.main_params
                                  + 'BEAM_INCIDENCE = THETA 2, PHI 0\n')
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert result == ['BEAM_INCIDENCE']
        assert domain.refcalc_required
        expect_log = 'BEAM_INCIDENCE is mismatched'
        assert expect_log in caplog.text

    def test_inconsistent_lmax(self, domain, rpars, caplog):
        """Check expected behavior with mismatched LMAX for early versions."""
        rpars.TL_VERSION = Version('1.6.0')
        self.write_tensors_params(domain, self.main_params + 'LMAX = 7\n')
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert result == ['LMAX']
        assert domain.refcalc_required
        expect_log = 'LMAX is mismatched'
        assert expect_log in caplog.text

    def test_lmax_not_in_tensors(self, domain, rpars, caplog):
        """Check that the domain LMAX is used if Tensors give none."""
        rpars.TL_VERSION = Version('1.6.0')
        domain.rpars.LMAX.max = 7
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert result == ['LMAX']
        assert domain.refcalc_required

    def test_lmax_newer_tensorleed(self, domain, rpars):
        """Check that a different LMAX is fine for newer TensErLEED."""
        rpars.TL_VERSION = Version('2.0.0')
        self.write_tensors_params(domain, self.main_params + 'LMAX = 7\n')
        result = _check_domain_consistent(domain, rpars)
        assert not result
        assert not domain.refcalc_required

    @parametrize(contents=('THEO_ENERGIES = 50 101 3\n',
                           'THEO_ENERGIES = 50 152 2\n',
                           'THEO_ENERGIES = 48 156 3\n'),
                 ids=('narrower', 'other step', 'shifted grid'))
    def test_inconsistent_theo_energies(self, contents, domain, rpars,
                                        caplog):
        """Check expected behavior when THEO_ENERGIES is mismatched."""
        self.write_tensors_params(domain, contents)
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert result == ['THEO_ENERGIES']
        assert domain.refcalc_required
        expect_log = 'Energy range is mismatched'
        assert expect_log in caplog.text

    @parametrize('contents,domain_stop,expect', (
        ('', 152, []),
        ('THEO_ENERGIES = 50 _ _\n', 152, []),
        ('', 101, ['THEO_ENERGIES']),
        ('THEO_ENERGIES = 50 _ _\n', 101, ['THEO_ENERGIES']),
        ), ids=('missing', 'partial', 'missing, narrower',
                'partial, narrower'))
    def test_tensors_energies_not_given(self, contents, domain_stop, expect,
                                        domain, rpars):
        """Check that the domain energies fill those Tensors lack."""
        self.write_tensors_params(domain, contents)
        domain.rpars.THEO_ENERGIES = TheoEnergies(50, domain_stop, 3)
        result = _check_domain_consistent(domain, rpars)
        assert result == expect
        assert domain.refcalc_required == bool(expect)

    def test_wider_tensors_energies(self, domain, rpars):
        """Check that Tensors with wider energies need no refcalc."""
        self.write_tensors_params(domain, 'THEO_ENERGIES = 50 302 3\n')
        result = _check_domain_consistent(domain, rpars)
        assert not result
        assert not domain.refcalc_required

    def test_tensors_params_need_slab(self, domain, rpars, caplog):
        """Check that Tensors' parameters needing a slab are ignored."""
        self.write_tensors_params(domain, self.main_params + """\
BULK_REPEAT = 2.9
LAYER_CUTS = 0.1 0.2
SITE_DEF Te = top Te 1
SYMMETRY_EPS = 0.1
""")
        with caplog.at_level('WARNING'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert not domain.refcalc_required
        assert not caplog.records

    def test_tensors_win_over_root(self, domain, rpars):
        """Check that Tensors matching main values need no refcalc.

        The domain-root PARAMETERS (i.e., domain.rpars) differ from
        the main ones in all checked values, but the Tensors were
        made with the main values.
        """
        domain.rpars.THEO_ENERGIES = TheoEnergies(50, 101, 3)
        domain.rpars.BEAM_INCIDENCE = BeamIncidence(2.0, 0.0)
        domain.rpars.LMAX.max = 7
        self.write_tensors_params(domain, self.main_params + 'LMAX = 5\n')
        result = _check_domain_consistent(domain, rpars)
        assert not result
        assert not domain.refcalc_required

    @parametrize(contents=('NOT_A_PARAMETER = 3\n',
                           'THEO_ENERGIES = fifty\n'),
                 ids=('unknown param', 'bad value'))
    def test_tensors_params_unreadable(self, contents, domain, rpars, caplog):
        """Check that unreadable Tensors' PARAMETERS need a refcalc."""
        params_file = domain.tensors_dir / 'PARAMETERS'
        self.write_tensors_params(domain, contents)
        with caplog.at_level('WARNING'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        expect_log = f'Could not read {params_file} for domain fake'
        assert expect_log in caplog.text

    def test_tensors_params_missing(self, domain, rpars, caplog):
        """Check that a missing Tensors' PARAMETERS logs one warning."""
        params_file = domain.tensors_dir / 'PARAMETERS'
        params_file.unlink()
        with caplog.at_level('WARNING'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        assert [r.levelname for r in caplog.records] == ['WARNING']
        expect_log = f'Found no {params_file} for domain fake'
        assert expect_log in caplog.text

    def test_no_tensors_dir(self, domain, rpars, caplog):
        """Check that a refcalc is needed if no Tensors are known."""
        domain.tensors_dir = None
        with caplog.at_level('WARNING'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        expect_log = 'Found no Tensors folder for domain fake'
        assert expect_log in caplog.text

    @parametrize(tensors_beams=(
        ((-1, 1), (1, 0), (1/3, -2/3)),
        ((1, 0), (-1, 1), (2/3, -1/3)),
        ((1, 0), (-1, 1)),
        ((1, 0), (-1, 1), (1/3, -2/3), (1, 1)),
        ), ids=('other order', 'other beam', 'fewer beams', 'more beams'))
    def test_mismatched_tensors_beams(self, tensors_beams, domain, rpars,
                                      caplog):
        """Check that other beams, or another order, need a refcalc."""
        _write_tensors_beams(domain.tensors_dir, tensors_beams)
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        expect_log = 'Beams in Tensors are mismatched or in a different order'
        assert expect_log in caplog.text

    def test_tensors_beams_missing(self, domain, rpars, caplog):
        """Check that Tensors without a list of beams need a refcalc."""
        fd_file = domain.tensors_dir / 'refcalc-fd.out'
        fd_file.unlink()
        with caplog.at_level('WARNING'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        assert [r.levelname for r in caplog.records] == ['WARNING']
        expect_log = f'Found no {fd_file} for domain fake'
        assert expect_log in caplog.text

    @parametrize(contents=('',
                           ' name\n    3\n    1   1.00000   0.00000  1\n',
                           ' name\nnot_a_number\n',
                           ' SOME ERROR OCCURED WHILE READING\n'),
                 ids=('empty', 'truncated', 'not a number', 'error'))
    def test_tensors_beams_unreadable(self, contents, domain, rpars, caplog):
        """Check that an unreadable list of beams needs a refcalc."""
        fd_file = domain.tensors_dir / 'refcalc-fd.out'
        fd_file.write_text(contents, encoding='utf-8')
        with caplog.at_level('WARNING'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        expect_log = f'Could not read {fd_file} for domain fake'
        assert expect_log in caplog.text

    def test_mismatched_ivbeams_content(self, domain, rpars, mocker, caplog):
        """Check expected behavior when IVBEAMS beams are different."""
        dom_beam, main_beam = mocker.MagicMock(), mocker.MagicMock()
        dom_beam.isEqual.return_value = False
        domain.rpars.ivbeams = [dom_beam]
        rpars.ivbeams = [main_beam]
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        expect_log = 'IVBEAMS file mismatched'
        assert expect_log in caplog.text

    def test_mismatched_ivbeams_length(self, domain, rpars, caplog):
        """Check expected behavior for mismatched number of IVBEAMS."""
        domain.rpars.ivbeams = [1]
        rpars.ivbeams = [1, 2]
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        expect_log = 'IVBEAMS file mismatched'
        assert expect_log in caplog.text

    def test_missing_ivbeams_file(self, domain, rpars, caplog):
        """Check expected behavior when no IVBEAMS was read."""
        domain.rpars.fileLoaded['IVBEAMS'] = False
        with caplog.at_level('INFO'):
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert domain.refcalc_required
        expect_log = 'No IVBEAMS file loaded'
        assert expect_log in caplog.text

    def test_refcalc_already_required(self, domain, rpars, caplog):
        """Check shortcut if domain already requires a refcalc."""
        domain.refcalc_required = True
        with caplog.at_level(0):  # All messages
            result = _check_domain_consistent(domain, rpars)
        assert not result
        assert not caplog.records


class TestInheritFromMain:
    """Tests for the _inherit_from_main domain helper function."""

    expect_inherited = (
        'THEO_ENERGIES',
        'BEAM_INCIDENCE',
        'N_CORES',
        'ivbeams',
        'ivbeams_sorted',
        )

    @staticmethod
    def check_ivbeams_copied(mock_copy, domain):
        """Check that IVBEAMS was copied once to domain.workdir."""
        mock_copy.assert_called_once_with('IVBEAMS', domain.workdir)
        assert domain.rpars.fileLoaded['IVBEAMS'] is True

    @fixture(name='main_rpars')
    def mock_main_rpars(self, mocker):
        """Return a fake Rparams-like object for the main calculation."""
        mock = mocker.MagicMock()
        mock.TL_VERSION = Version('1.6.0')
        mock.LMAX.max = 7
        return mock

    @fixture(name='make_domain')
    def fixture_make_domain(self, mocker, tmp_path):
        """Return a factory for domain mocks with a given workdir."""
        def _make(name='d1'):
            domain = mocker.MagicMock()
            domain.workdir = tmp_path / name
            domain.workdir.mkdir()
            domain.rpars = mocker.MagicMock()
            domain.rpars.readParams = {'THEO_ENERGIES'}
            domain.rpars.fileLoaded = {}
            domain.rpars.LMAX.max = 0
            return domain
        return _make

    @fixture(name='mocks')
    def fixture_mocks(self, mocker):
        """Replace implementation details with mocks."""
        mock_execute = mocker.patch(f'{_MODULE}.execute_in_dir')
        mock_execute.return_value.__enter__.return_value = None
        mock_execute.return_value.__exit__.return_value = None
        return {
            'copy': mocker.patch('shutil.copy2'),
            'modify': mocker.patch(f'{_MODULE}.parameters.modify'),
            'execute_in_dir': mock_execute,
            }

    def test_inherit_lmax(self, mocks, mocker, make_domain, main_rpars):
        """Check inheritance of LMAX.max for early TL_VERSION."""
        domain = make_domain('domain')

        inconsistent = {domain: ['THEO_ENERGIES']}
        _inherit_from_main([domain], main_rpars, inconsistent)

        # inherit_from called with expected arguments
        domain.rpars.inherit_from.assert_called_once()
        args, _ = domain.rpars.inherit_from.call_args
        assert all(inherited in args for inherited in self.expect_inherited)

        # copy2 called once per domain and file
        self.check_ivbeams_copied(mocks['copy'], domain)

        # LMAX updated for TL_VERSION <= 1.6.0
        assert domain.rpars.LMAX.max == main_rpars.LMAX.max

        # PARAMETERS modification, done in the work directories
        mocks['execute_in_dir'].assert_called_once_with(domain.workdir)
        expect_write = (
            'THEO_ENERGIES',   # Inconsistent
            'BEAM_INCIDENCE',  # Not explicitly given
            'LMAX',            # Early version
            )
        expect_calls = [mocker.call(domain.rpars, written)
                        for written in expect_write]
        assert len(mocks['modify'].mock_calls) == len(expect_write)
        mocks['modify'].assert_has_calls(expect_calls, any_order=True)

    def test_no_inheritance(self, mocks, make_domain, main_rpars):
        """Check that no parameters are inherited if all are consistent."""
        domain = make_domain('domain')
        main_rpars.TL_VERSION = Version('2.0.0')

        inconsistent = {domain: []}
        # No inconsistent params, all readParams filled
        domain.rpars.readParams = {'THEO_ENERGIES', 'BEAM_INCIDENCE', 'LMAX'}

        _inherit_from_main([domain], main_rpars, inconsistent)

        # LMAX should NOT be updated (since TL_VERSION > 1.6.0)
        assert domain.rpars.LMAX.max != main_rpars.LMAX.max

        # IVBEAMS copied
        self.check_ivbeams_copied(mocks['copy'], domain)
        # But no parameters modified
        mocks['modify'].assert_not_called()  # All consistent
        mocks['execute_in_dir'].assert_called_once_with(domain.workdir)

    def test_multiple_domains(self, mocks, mocker, make_domain, main_rpars):
        """Check behavior when multiple domains are given."""
        domain_one = make_domain('domain_one')
        domain_two = make_domain('domain_two')

        inconsistent = {
            domain_one: ['THEO_ENERGIES'],
            domain_two: ['BEAM_INCIDENCE'],
        }

        domains = [domain_one, domain_two]
        for domain in domains:
            domain.rpars.readParams = {'THEO_ENERGIES',
                                       'BEAM_INCIDENCE',
                                       'LMAX'}
        _inherit_from_main(domains, main_rpars, inconsistent)

        # Each domain's inherit_from called separately
        for domain in domains:
            domain.rpars.inherit_from.assert_called_once()
        assert mocks['copy'].call_count == len(domains)
        assert mocks['execute_in_dir'].call_count == len(domains)

        expect_calls = [
            # Only the inconsistent once, as all are simulated as read
            mocker.call(domain_one.rpars, 'THEO_ENERGIES'),
            mocker.call(domain_two.rpars, 'BEAM_INCIDENCE'),
            ]
        mocks['modify'].assert_has_calls(expect_calls, any_order=True)


class TestInitializationSubdomain:
    """Tests for initialization(..., subdomain=True)."""

    @fixture(name='mocks')
    def fixture_mocks(self, mocker, tmp_path, monkeypatch):
        """Replace everything but the control flow with mocks."""
        monkeypatch.chdir(tmp_path)
        to_mock = (
            '_check_slab_duplicates_and_vacuum',
            '_check_and_warn_ambiguous_phi',
            '_check_and_warn_layer_cuts',
            'calc_and_write_beamlist',
            'make_compile_logs_dir',
            'poscar',
            'phaseshifts',
            'iobeams',
            'experiment_symmetry',
            )
        mocks = {name: mocker.patch(f'{_MODULE}.{name}') for name in to_mock}
        mocks['phaseshifts backend'] = mocker.patch(
            f'{_MODULE}.backends.run_backend',
            return_value=('', []),  # First line and phase shifts
            )
        return mocks

    @fixture(name='slab_and_rpars')
    def fixture_slab_and_rpars(self, mocker):
        """Return a mock slab and Rparams needing no more processing."""
        slab = mocker.MagicMock(planegroup='p1')
        slab.get_minimal_ab_cell.side_effect = AlreadyMinimalError
        slab.symbaseslab = None
        slab.bulkslab = mocker.MagicMock(planegroup='p1', n_sublayers=100)
        slab.bulkslab.elements = []
        rpars = mocker.MagicMock(
            DOMAINS=[],
            domainParams=[],
            BULK_LIKE_BELOW=0,
            SYMMETRY_CELL_TRANSFORM=np.identity(2),
            TL_VERSION=Version('1.6.0'),
            )
        return slab, rpars

    def test_returns_before_beamlist(self, mocks, slab_and_rpars):
        """Check that subdomains do not generate BEAMLIST/IVBEAMS."""
        initialization(*slab_and_rpars, subdomain=True)
        mocks['make_compile_logs_dir'].assert_called_once_with(
            slab_and_rpars[1]
            )
        mocks['calc_and_write_beamlist'].assert_not_called()
        assert not mocks['iobeams'].method_calls
        mocks['experiment_symmetry'].write.assert_not_called()


class TestMakeDomainWork:
    """Tests for the _make_domain_workdir function."""

    @fixture(name='make_work')
    def fixture_make_workdir(self, tmp_path):
        """Call _make_domain_workdir in a subfolder of tmp_path."""
        main_work = tmp_path/'main_work'
        main_work.mkdir()
        def _make(**kwargs):
            kwargs.setdefault('src', None)
            kwargs.setdefault('calc_started_at', None)
            kwargs.setdefault('must_use_auto_name', False)
            with execute_in_dir(main_work):
                return _make_domain_workdir(**kwargs)
        return _make

    def test_already_exists(self, make_work, tmp_path, caplog):
        """Check successful execution when the work path exists already."""
        name = 'some_domain'
        expect_work = tmp_path / f'main_work/Domain_{name}'
        expect_work.mkdir()
        make_work(name=name)
        # pylint: disable-next=magic-value-comparison
        assert 'already exists' in caplog.text

    def test_mkdir_fails(self, make_work, mocker):
        """Check exceptions raised by mkdir are not caught."""
        mock_mkdir = mocker.patch('pathlib.Path.mkdir', side_effect=OSError)
        with pytest.raises(OSError):
            make_work(name='fails')
        mock_mkdir.assert_called_once()

    def test_read_from_zip(self, make_work, tmp_path):
        """Check outcome when the domain was read from a tensor ZIP."""
        domain_src = tmp_path/'domain_source.zip'
        domain_src.touch()
        name = 'some_domain'
        work = make_work(name=name, src=domain_src, calc_started_at=tmp_path)
        assert work.is_dir()
        assert work.name == f'Domain_{name}'

    def test_read_from_calc_subfolder(self, make_work, tmp_path):
        """Check outcome when the domain source is a subfolder of calc."""
        domain_src = tmp_path/'domain_source'
        domain_src.mkdir()
        name = 'some_domain'
        work = make_work(name=name, src=domain_src, calc_started_at=tmp_path)
        assert work.is_dir()
        assert work.name == domain_src.name

    def test_read_from_calc_subfolder_but_cant_use(self, make_work, tmp_path):
        """Check usage of auto-generated name if explicitly requested."""
        domain_src = tmp_path/'domain_source'
        domain_src.mkdir()
        name = 'some_domain'
        work = make_work(name=name,
                         src=domain_src,
                         calc_started_at=tmp_path,
                         must_use_auto_name=True)
        assert work.is_dir()
        assert work.name == f'Domain_{name}'

    def test_read_from_somewhere_else(self, make_work, tmp_path):
        """Check outcome when the domain source is not a subfolder of calc."""
        domain_src = tmp_path/'some_other_folder'/'domain_source'
        domain_src.mkdir(parents=True)
        name = 'some_domain'
        work = make_work(name=name, src=domain_src, calc_started_at=tmp_path)
        assert work.is_dir()
        assert work.name == f'Domain_{name}'

    def test_success(self, make_work):
        """Check successful creation of a domain work directory."""
        name = 'some_domain'
        work = make_work(name=name)
        assert work.is_dir()
        assert work.name == f'Domain_{name}'


class TestReadInputsForDomain:
    """Tests for the _read_inputs_for_domain function."""

    @fixture(name='read_domain_assignments')
    def fixture_read_domain_assignments(self, mocker):
        """Return a function reading a domain from given assignments."""
        for func in ('preserve_original_inputs',
                     'poscar.read',
                     'vibrocc.readVIBROCC',
                     'warn_if_slab_has_atoms_in_multiple_c_cells'):
            mocker.patch(f'{_MODULE}.{func}')
        mocker.patch(f'{_MODULE}.iobeams.readIVBEAMS',
                     side_effect=FileNotFoundError)
        mocker.patch.object(Rparams, 'updateDerivedParams')

        def _read(main_rpars, *assignments, **backends):
            rpars = Rparams()
            for role, name in backends.items():
                rpars.readParams['BACKEND'].append(
                    Assignment(name, 'BACKEND', flags_str=role)
                    )
            for assignment in assignments:
                rpars.readParams[assignment.parameter].append(assignment)
            mocker.patch(f'{_MODULE}.parameters.read', return_value=rpars)
            domain = DomainParameters('.', 'dummy')
            _read_inputs_for_domain(domain, main_rpars)
            return domain.rpars
        return _read

    def test_backends_inherited(self, fake_backend,
                                read_domain_assignments):
        """Check that domains use the backends of the main run."""
        fake_backend('phaseshifts')
        main_rpars = Rparams()
        main_rpars.BACKEND['phaseshifts'] = 'fake'
        domain_rpars = read_domain_assignments(main_rpars)
        assert domain_rpars.BACKEND == main_rpars.BACKEND
        assert domain_rpars.BACKEND is not main_rpars.BACKEND

    def test_backends_override(self, fake_backend,
                               read_domain_assignments):
        """Check that a domain may select its phase-shift backend."""
        fake_backend('phaseshifts')
        main_rpars = Rparams()
        main_rpars.BACKEND['phaseshifts'] = 'fake'
        domain_rpars = read_domain_assignments(main_rpars,
                                               phaseshifts='eeasisss')
        assert domain_rpars.BACKEND == Rparams().BACKEND
        assert main_rpars.BACKEND['phaseshifts'] == 'fake'

    def test_plugin_parameters(self, read_domain_assignments,
                               fake_plugin_parameters):
        """Check that domains inherit and override plugin parameters."""
        fake_plugin_parameters()
        main_rpars = Rparams()
        main_rpars.BACKEND['search'] = 'fakesearch'
        main_rpars.backend_settings['fake'] = {'FAKE_BOOL': True,
                                               'FAKE_LIST': [],
                                               'FAKE_NUMBER': 3}
        domain_rpars = read_domain_assignments(
            main_rpars,
            Assignment('5', 'FAKE_NUMBER'),
            )
        assert domain_rpars.backend_settings['fake'] == {'FAKE_BOOL': True,
                                                         'FAKE_LIST': [],
                                                         'FAKE_NUMBER': 5}
        assert main_rpars.backend_settings['fake']['FAKE_NUMBER'] == 3


class TestInitDomainsBeamOrder:
    """Tests for the order of IVBEAMS in init_domains."""

    beams = ((0, 0), (1, 0), (0, 1), (1, 1))
    beamlist = tuple(f'{h:>8}{k:>8}\n' for h, k in beams)

    @fixture(name='run_init')
    def fixture_run_init(self, mocker, tmp_path, monkeypatch):
        """Return a function running init_domains with given IVBEAMS."""
        monkeypatch.chdir(tmp_path)
        # Main IVBEAMS are 'loaded' below. The file is inherited by
        # domains with the values of the main PARAMETERS.
        Path('IVBEAMS').write_text('', encoding='utf-8')
        mocker.patch(f'{_MODULE}.parameters.modify')
        mocker.patch(
            f'{_MODULE}.calc_and_write_beamlist',
            side_effect=lambda *_, **__: Path('BEAMLIST').write_text(
                ''.join(self.beamlist), encoding='utf-8'
                ),
            )
        mocker.patch(f'{_MODULE}.iobeams.readBEAMLIST',
                     return_value=list(self.beamlist))
        mocker.patch(f'{_MODULE}.DomainParameters.collect_input_files')
        mocker.patch.object(Rparams, 'try_loading_expbeams_file')
        mocker.patch.object(Rparams, 'initTheoEnergies')
        mocker.patch.object(Rparams, 'updateDerivedParams')

        def _make_workdir(name, *_):
            workdir = tmp_path/name
            workdir.mkdir()
            return workdir

        mocker.patch(f'{_MODULE}._make_domain_workdir',
                     side_effect=_make_workdir)

        # Independent options, all keyword-only with defaults
        # pylint: disable-next=too-many-arguments
        def _run(main_order, domain_order, *,  # noqa: PLR0913
                 run=(2,), domain_params='', flag_refcalc=False,
                 tl_version='2.0.0', home=None, tensors_params=None,
                 tensors_order=None):
            if tensors_params is None:  # Tensors made like the root
                tensors_params = domain_params or 'THEO_ENERGIES = 50 152 3\n'

            def _init_one_domain(domain, rpars):
                self.unpack_tensors(
                    domain,
                    tensors_params,
                    tensors_order or sorted(main_order),  # As in BEAMLIST
                    )
                slab = mocker.MagicMock(ab_cell=np.identity(2),
                                        ucell=np.identity(3))
                slab.bulkslab.ab_cell = np.identity(2)
                slab.bulkslab.ucell = np.identity(3)
                domain.slab = slab
                if domain_params:  # Read from a real file in workdir
                    Path('PARAMETERS').write_text(domain_params,
                                                  encoding='utf-8')
                    domain.rpars = parameters.read()
                    parameters.interpret(domain.rpars)
                else:
                    domain.rpars = Rparams()
                    domain.rpars.THEO_ENERGIES = mocker.MagicMock()
                    domain.rpars.THEO_ENERGIES.contains.return_value = True
                domain.refcalc_required = flag_refcalc
                domain.rpars.AVERAGE_BEAMS = False
                domain.rpars.LMAX.max = 8
                domain.rpars.fileLoaded['IVBEAMS'] = True
                domain.rpars.ivbeams = self.make_beams(domain_order)
                rpars.domainParams.append(domain)

            mocker.patch(f'{_MODULE}._run_initialization_for_domain',
                         side_effect=_init_one_domain)
            rpars = Rparams()
            rpars.paths.home = home
            rpars.AVERAGE_BEAMS = False
            rpars.TL_VERSION = Version(tl_version)
            rpars.RUN = list(run)
            rpars.THEO_ENERGIES = TheoEnergies(50, 152, 3)
            rpars.DOMAINS = {'a': (Path('a'), ''), 'b': (Path('b'), '')}
            rpars.fileLoaded['IVBEAMS'] = True
            rpars.ivbeams = self.make_beams(main_order)
            rpars.ivbeams_sorted = False
            init_domains(rpars)
            return rpars

        return _run

    def unpack_tensors(self, domain, params, beams_order):
        """Make the Tensors that collect_input_files would unpack."""
        # Not Path(...).resolve(): on Windows, Python < 3.10 leaves a
        # missing path relative (bpo-38671), and the cwd changes
        domain.tensors_dir = Path.cwd() / 'Tensors/Tensors_001'
        domain.tensors_dir.mkdir(parents=True)
        (domain.tensors_dir / 'PARAMETERS').write_text(params,
                                                       encoding='utf-8')
        _write_tensors_beams(domain.tensors_dir,
                             [self.beams[i] for i in beams_order])

    def make_beams(self, order):
        """Return Beams for the given indices in self.beams."""
        return [Beam(self.beams[i]) for i in order]

    @parametrize(has_home=(True, False))
    def test_results_folder(self, has_home, run_init, tmp_path):
        """Check that domains get the results folder of their workdir.

        The results folder has the name of the work folder, also when
        it is an automatic Domain_<name> one (e.g., for a zip source,
        a folder deeper in home, or duplicate source paths).
        """
        home = tmp_path / 'home' if has_home else None
        run_init((0, 1), (0, 1), home=home)
        # pylint: disable-next=no-member  # A mock
        calls = _init_module.DomainParameters.collect_input_files.mock_calls
        results = [c[1][1] for c in calls]
        assert results == ([home / 'a', home / 'b'] if has_home
                           else [None, None])

    def test_ivbeams_sorted_before_consistency_check(self, run_init, mocker):
        """Check that another order in IVBEAMS forces no refcalc."""
        spy = mocker.spy(_init_module, '_check_domain_consistent')
        sort_spy = mocker.spy(_init_module.iobeams, 'sortIVBEAMS')
        rpars = run_init((0, 3, 1, 2), (2, 1, 3, 0))
        assert spy.call_count == len(rpars.domainParams)
        # Domains are sorted with their own slab: only the slab of the
        # domain can be used to find symmetry-equivalent beams
        sorted_with = [c[0][0] for c in sort_spy.call_args_list]
        assert sorted_with == [None] + [d.slab for d in rpars.domainParams]
        expect_hk = list(self.beams)
        for domain in rpars.domainParams:
            assert [b.hk for b in domain.rpars.ivbeams] == expect_hk
            assert domain.rpars.ivbeams_sorted
            assert domain.rpars.beamlist == list(self.beamlist)
            assert not domain.refcalc_required

    def test_tensors_beam_order_needs_refcalc(self, run_init):
        """Check that Tensors with another beam order need a refcalc."""
        rpars = run_init((0, 1, 2, 3), (0, 1, 2, 3), run=(4,),
                         tensors_order=(0, 2, 1, 3))
        assert rpars.domainParams
        assert all(d.refcalc_required for d in rpars.domainParams)

    def test_beamlist_in_each_domain_workdir(self, run_init):
        """Check that all domains get a BEAMLIST, even if no refcalc."""
        rpars = run_init((0, 3, 1, 2), (0, 3, 1, 2))
        assert rpars.domainParams
        for domain in rpars.domainParams:
            assert not domain.refcalc_required
            beamlist = domain.workdir/'BEAMLIST'
            assert beamlist.read_text(encoding='utf-8') == ''.join(
                self.beamlist
                )
            assert domain.rpars.fileLoaded['BEAMLIST']

    def test_different_beam_set_needs_refcalc(self, run_init):
        """Check that domain IVBEAMS with other beams need a refcalc."""
        rpars = run_init((0, 3, 1, 2), (2, 1, 3))
        assert rpars.domainParams
        assert all(d.refcalc_required for d in rpars.domainParams)

    def test_requested_refcalc_inherits_energies(self, run_init):
        """Check that requested refcalcs use the main energy range."""
        rpars = run_init((0, 3, 1, 2), (0, 3, 1, 2), run=(1,))
        assert rpars.domainParams
        for domain in rpars.domainParams:
            assert domain.refcalc_required
            assert domain.rpars.THEO_ENERGIES == rpars.THEO_ENERGIES

    @parametrize(run=((4,), (4, 1, 4)))
    def test_domain_segment_kept(self, run_init, run):
        """Check that a domain segment is not expanded at set-up."""
        rpars = run_init((0, 3, 1, 2), (2, 1, 3), run=run)
        assert rpars.domainParams
        assert all(d.refcalc_required for d in rpars.domainParams)
        assert list(run) == rpars.RUN

    @parametrize(run=((2,), (2, 3), (4,), (4, 4),
                      (2, 1), (4, 1), (2, 3, 4, 1)))
    def test_consistent_domains_take_main_energies(self, run_init,
                                                   mocker, run):
        """Check that domains with wider energies inherit main ones.

        This happens whatever RUN holds: the domain energies must
        match the main BEAMLIST for deltas and search, as well as for
        reference calculations at a later segment.
        """
        mocker.patch(f'{_MODULE}.parameters.modify', wraps=modify)
        rpars = run_init((0, 3, 1, 2), (0, 3, 1, 2), run=run,
                         domain_params='THEO_ENERGIES = 50 302 3\n')
        assert rpars.domainParams
        for domain in rpars.domainParams:
            assert domain.rpars.THEO_ENERGIES == rpars.THEO_ENERGIES
            written = parameters.read(domain.workdir/'PARAMETERS')
            parameters.interpret(written)
            assert written.THEO_ENERGIES == rpars.THEO_ENERGIES

    @parametrize(tensors_params=('THEO_ENERGIES = 50 101 3\n',
                                 ('THEO_ENERGIES = 50 152 3\n'
                                  'BEAM_INCIDENCE = THETA 2, PHI 0\n')),
                 ids=('narrower energies', 'other beam incidence'))
    def test_root_like_main_tensors_differ(self, run_init, tensors_params,
                                           caplog):
        """Check that Tensors made with other values need a refcalc.

        The domain-root PARAMETERS already holds the main values, as
        after a first run (the inherited values are written to the
        domain PARAMETERS, which is copied back to the domain root).
        Only the PARAMETERS stored in the Tensors tells which values
        they were calculated with.
        """
        caplog.set_level('INFO')
        rpars = run_init((0, 3, 1, 2), (0, 3, 1, 2), run=(2, 3),
                         domain_params='THEO_ENERGIES = 50 152 3\n',
                         tensors_params=tensors_params)
        assert rpars.domainParams
        assert all(d.refcalc_required for d in rpars.domainParams)
        expect_logs = (
            'The following domains require new reference calculations: a, b',
            'Some domains require new reference calculations',
            )
        assert all(log in caplog.text for log in expect_logs)
        assert rpars.halt >= rpars.HALTING

    def test_root_and_tensors_like_main(self, run_init):
        """Check that Tensors made with main values need no refcalc."""
        rpars = run_init((0, 3, 1, 2), (0, 3, 1, 2), run=(2, 3),
                         domain_params='THEO_ENERGIES = 50 152 3\n')
        assert rpars.domainParams
        assert not any(d.refcalc_required for d in rpars.domainParams)
        assert rpars.halt < rpars.HALTING

    _writes = {
        'energies': ('THEO_ENERGIES = 50 302 3\n',  # Wider than main
                     False, ('THEO_ENERGIES',)),
        'beam_incidence': ('THEO_ENERGIES = 50 152 3\n'
                           'BEAM_INCIDENCE = THETA 2, PHI 0\n',
                           True, ('BEAM_INCIDENCE',)),
        }

    @parametrize('domain_params,flag_refcalc,attrs', _writes.values(),
                 ids=_writes)
    def test_requested_refcalc_writes_main_values(self, run_init, mocker,
                                                  domain_params,
                                                  flag_refcalc, attrs):
        """Check that domain PARAMETERS files get the main values.

        The domains are flagged before the consistency check (as for
        missing Tensors) for BEAM_INCIDENCE. Otherwise, the mismatch
        would mark it as inconsistent, and it would be written anyway.
        """
        mocker.patch(f'{_MODULE}.parameters.modify', wraps=modify)
        rpars = run_init((0, 3, 1, 2), (0, 3, 1, 2), run=(1,),
                         domain_params=domain_params,
                         flag_refcalc=flag_refcalc)
        assert rpars.domainParams
        for domain in rpars.domainParams:
            assert domain.refcalc_required
            written = parameters.read(domain.workdir/'PARAMETERS')
            parameters.interpret(written)
            for attr in attrs:
                assert getattr(written, attr) == getattr(rpars, attr)

    @parametrize(tl_version=('2.0.0', '1.6.0'))
    def test_written_parameters_in_fixed_order(self, tl_version,
                                               run_init, mocker):
        """Check that inherited values are written in a fixed order."""
        modify_mock = mocker.patch(f'{_MODULE}.parameters.modify',
                                   wraps=modify)
        rpars = run_init((0, 3, 1, 2), (0, 3, 1, 2), run=(1,),
                         domain_params=('THEO_ENERGIES = 50 302 3\n'
                                        'BEAM_INCIDENCE = THETA 2, PHI 0\n'),
                         flag_refcalc=True, tl_version=tl_version)
        n_domains = len(rpars.domainParams)
        assert n_domains
        expect = ['THEO_ENERGIES', 'BEAM_INCIDENCE']
        if tl_version == '1.6.0':  # LMAX is the last one
            expect.append('LMAX')
        written = [c[0][1] for c in modify_mock.call_args_list
                   if c[0][1] in {'THEO_ENERGIES', 'BEAM_INCIDENCE', 'LMAX'}]
        assert written == expect * n_domains


# Parameters whose values must agree when given in both the main and
# a domain PARAMETERS file (#145), each with two values that differ
_MUST_AGREE = {
    'ATTENUATION_EPS': ('0.001', '0.01'),
    'FILAMENT_WF': ('W', 'LaB6'),
    'V0_REAL': ('-10 - 76/sqrt(EEV+10)', 'rundgren 1 2 3 4'),
    'V0_Z_ONSET': ('1.5', '2.0'),
    }

# Parameters for which the domain value wins over the main one: main
# value, domain value, and the interpreted value that a domain keeps
_DOMAIN_WINS = {
    'BULKDOUBLING_EPS': ('0.002', '0.01', 0.01),
    'BULKDOUBLING_MAX': ('10', '20', 20),
    'LAYER_STACK_VERTICAL': ('True', 'False', False),
    'PHASESHIFT_EPS': ('0.01', '0.05', 0.05),
    }

# Different spellings of the same value
_SAME_VALUE = {
    'ATTENUATION_EPS': ('0.001', '1e-3'),
    'FILAMENT_WF': ('W', '4.5'),
    'LAYER_STACK_VERTICAL': ('True', 'T'),
    'V0_REAL': ('-10 - 76/sqrt(EEV+10)', '-10-76/sqrt( EEV + 10 )'),
    'V0_Z_ONSET': ('1', '1.0'),
    }

# Parameters given in only one of the files, or not in the list
_GIVEN_ONCE = {
    'only main': ('V0_Z_ONSET = 1.5\n', ''),
    'only domain': ('', 'V0_Z_ONSET = 1.5\n'),
    'other parameter': ('N_CORES = 2\n', 'N_CORES = 3\n'),
    }


class _StopReadingError(Exception):
    """Raised to stop reading the inputs of a domain."""


@fixture(name='domain')
def fixture_domain(mocker):
    """Return a mock domain, whose rpars is set by read_domain."""
    domain = mocker.MagicMock()
    domain.__str__.return_value = 'domain A'
    return domain


@fixture(name='read_domain')
def fixture_read_domain(domain, mocker, tmp_path, monkeypatch):
    """Return a function reading PARAMETERS of main and domain."""
    mocker.patch(f'{_MODULE}.preserve_original_inputs')
    mocker.patch(f'{_MODULE}.warn_if_slab_has_atoms_in_multiple_c_cells')
    slab = mocker.patch(f'{_MODULE}.poscar.read').return_value
    # Called right after the check: no need to read further
    slab.full_update.side_effect = _StopReadingError

    def _read_params(directory, contents):
        directory.mkdir(exist_ok=True)
        (directory/'PARAMETERS').write_text(contents, encoding='utf-8')
        monkeypatch.chdir(directory)
        return parameters.read()

    def _read(main_params, domain_params):
        main_rpars = _read_params(tmp_path/'main', main_params)
        parameters.interpret(main_rpars, slab=slab, silent=True)
        _read_params(tmp_path/'domain', domain_params)
        # pylint: disable-next=protected-access
        _init_module._read_inputs_for_domain(domain, main_rpars)
    return _read


class _Inherited(NamedTuple):
    """A run-wide parameter, and its value in the main PARAMETERS."""

    param: str
    main_str: str
    main_value: float


# One experiment-wide and one per-domain parameter
_INHERITED = {
    'experiment-wide': _Inherited('V0_Z_ONSET', '1.5', 1.5),
    'per-domain': _Inherited('BULKDOUBLING_EPS', '0.002', 0.002),
    }


class TestInheritRunWideParams:
    """Tests for domains inheriting run-wide parameters from main."""

    @parametrize('case', _INHERITED.values(), ids=_INHERITED)
    def test_main_value_inherited(self, case, domain, read_domain):
        """Check that a domain not giving a parameter gets main's."""
        with pytest.raises(_StopReadingError):
            read_domain(f'{case.param} = {case.main_str}\n', '')
        assert getattr(domain.rpars, case.param) == case.main_value
        assert case.param not in domain.rpars.readParams

    @parametrize('case', _INHERITED.values(), ids=_INHERITED)
    def test_nothing_given(self, case, domain, read_domain):
        """Check that the default stays if no file gives a parameter."""
        with pytest.raises(_StopReadingError):
            read_domain('', '')
        assert (getattr(domain.rpars, case.param)
                == getattr(Rparams(), case.param))

    @parametrize('case', _INHERITED.values(), ids=_INHERITED)
    def test_comment_only(self, case, read_domain):
        """Check that the domain file notes the value as a comment."""
        with pytest.raises(_StopReadingError):
            read_domain(f'{case.param} = {case.main_str}\n',
                        'N_BULK_LAYERS = 2\n')
        text = Path('PARAMETERS').read_text(encoding='utf-8')
        assert f'! {case.param} = {case.main_str}' in text
        assert 'inherited' in text
        active = [line for line in text.splitlines()
                  if strip_comments(line).strip()]
        assert active == ['N_BULK_LAYERS = 2']

    @parametrize('case', _INHERITED.values(), ids=_INHERITED)
    def test_reread_inherits_new_value(self, case, domain, read_domain):
        """Check that the written file does not freeze the old value."""
        param = case.param
        with pytest.raises(_StopReadingError):
            read_domain(f'{param} = {case.main_str}\n', '')
        stored = Path('PARAMETERS').read_text(encoding='utf-8')
        assert param not in parameters.read().readParams

        new_str = f'{case.main_value + 1}'
        with pytest.raises(_StopReadingError):
            read_domain(f'{param} = {new_str}\n', stored)
        assert getattr(domain.rpars, param) == case.main_value + 1
        text = Path('PARAMETERS').read_text(encoding='utf-8')
        assert text.count(f'! {param} ') == 1
        assert f'! {param} = {new_str}' in text

    def test_no_main_value_file_unchanged(self, read_domain):
        """Check that nothing is written if main gives no parameter."""
        contents = 'N_BULK_LAYERS = 2\n'
        with pytest.raises(_StopReadingError):
            read_domain('', contents)
        assert Path('PARAMETERS').read_text(encoding='utf-8') == contents

    def test_helper_returns_inherited_names(self):
        """Check which names the helper copies, and which it keeps."""
        main = Rparams()
        main.readParams['V0_Z_ONSET'].append('x')
        main.readParams['BULKDOUBLING_EPS'].append('x')
        main.readParams['N_CORES'].append('x')
        main.V0_Z_ONSET = 1.5
        main.BULKDOUBLING_EPS = 0.001
        rpars = Rparams()
        rpars.readParams['BULKDOUBLING_EPS'].append('x')
        rpars.BULKDOUBLING_EPS = 0.01
        # pylint: disable-next=protected-access
        inherited = _init_module._inherit_run_wide_params(rpars, main)
        assert inherited == ('V0_Z_ONSET',)
        assert rpars.V0_Z_ONSET == 1.5
        assert rpars.BULKDOUBLING_EPS == 0.01

    @parametrize('case', _INHERITED.values(), ids=_INHERITED)
    def test_domain_value_kept(self, case):
        """Check that a value given by the domain is not replaced."""
        param = case.param
        main = Rparams()
        main.readParams[param].append('x')
        setattr(main, param, 'main')
        rpars = Rparams()
        rpars.readParams[param].append('x')
        setattr(rpars, param, 'domain')
        # pylint: disable-next=protected-access
        assert not _init_module._inherit_run_wide_params(rpars, main)
        assert getattr(rpars, param) == 'domain'


class TestCheckRunWideParamsConsistent:
    """Tests for parameters given in both main and domain PARAMETERS."""

    @parametrize('param,values', _MUST_AGREE.items(), idgen='{param}')
    def test_different_values(self, param, values, read_domain):
        """Check complaints when the values differ."""
        main_value, domain_value = values
        with pytest.raises(ParameterConflictError, match=param):
            read_domain(f'{param} = {main_value}\n',
                        f'{param} = {domain_value}\n')

    @parametrize('param,values', _DOMAIN_WINS.items(), idgen='{param}')
    def test_per_domain_values_differ(self, param, values, domain,
                                      read_domain):
        """Check no complaints, and domain value, when values differ."""
        main_value, domain_value, expect = values
        with pytest.raises(_StopReadingError):
            read_domain(f'{param} = {main_value}\n',
                        f'{param} = {domain_value}\n')
        assert getattr(domain.rpars, param) == expect

    @parametrize('param,values', _MUST_AGREE.items(), idgen='{param}')
    def test_same_values(self, param, values, read_domain):
        """Check no complaints when the values are equal."""
        value, _ = values
        with pytest.raises(_StopReadingError):
            read_domain(f'{param} = {value}\n', f'{param} = {value}\n')

    @parametrize('param,values', _SAME_VALUE.items(), idgen='{param}')
    def test_same_value_spelled_differently(self, param, values,
                                            read_domain):
        """Check no complaints when values differ only in spelling."""
        main_value, domain_value = values
        with pytest.raises(_StopReadingError):
            read_domain(f'{param} = {main_value}\n',
                        f'{param} = {domain_value}\n')

    @parametrize('params', _GIVEN_ONCE.values(), ids=_GIVEN_ONCE)
    def test_given_once(self, params, read_domain):
        """Check no complaints when a parameter is not in both files."""
        with pytest.raises(_StopReadingError):
            read_domain(*params)


@parametrize('main_lmax,expect', _MAIN_LMAX.values(), ids=_MAIN_LMAX)
def test_set_lmax_from_domains(main_lmax, expect, mocker):
    """Check that only a missing main LMAX comes from the domains."""
    main_lmax = deepcopy(main_lmax)  # Not to modify _MAIN_LMAX
    domains = [
        mocker.MagicMock(rpars=mocker.MagicMock(LMAX=LMax(6, lmax)))
        for lmax in (8, 12)
        ]
    rpars = mocker.MagicMock(LMAX=main_lmax, domainParams=domains)
    _set_lmax_from_domains(rpars)
    assert expect == rpars.LMAX


class TestDomainParametersFile:
    """Tests for complaints about the PARAMETERS file of a domain."""

    def test_max_tl_displacement_ignored(self, read_domain, caplog, mocker):
        """Check a warning naming the domain for MAX_TL_DISPLACEMENT."""
        spy = mocker.spy(_init_module, '_read_inputs_for_domain')
        with caplog.at_level('WARNING'), pytest.raises(_StopReadingError):
            read_domain('MAX_TL_DISPLACEMENT = 0.3\n',
                        'MAX_TL_DISPLACEMENT = 0.5\n')
        warnings = [r.getMessage() for r in caplog.records
                    if 'MAX_TL_DISPLACEMENT' in r.getMessage()]
        assert len(warnings) == 1
        assert 'domain A' in warnings[0]
        assert 'ignored' in warnings[0]
        # The main value applies: the domain's is never used
        _, main_rpars = spy.call_args[0]
        assert main_rpars.MAX_TL_DISPLACEMENT.geo == pytest.approx(0.3)

    def test_no_warning_without_max_tl_displacement(self, read_domain, caplog):
        """Check that a domain file without the parameter is silent."""
        with caplog.at_level('WARNING'), pytest.raises(_StopReadingError):
            read_domain('MAX_TL_DISPLACEMENT = 0.3\n', 'N_BULK_LAYERS = 2\n')
        assert 'MAX_TL_DISPLACEMENT' not in caplog.text

    def test_run_4_without_domain_names_domain(self, read_domain):
        """Check that the error for RUN 4 in a domain file names it."""
        with pytest.raises(ParameterConflictError, match='domain A') as exc:
            read_domain('', 'RUN = 1 2 3 4\n')
        assert 'domain search (4)' in str(exc.value)
