"""Tests for module rparams of viperleed.calc.classes.rparams."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-23'
__license__ = 'GPLv3+'

import copy
import logging

import numpy as np
import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.rparams.defaults import DEFAULTS
from viperleed.calc.classes.rparams.domain_params import DomainParameters
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.l_max import LMax
from viperleed.calc.files import displacements
from viperleed.calc.files import vibrocc
from viperleed.calc.files.iodeltas import checkDelta
from viperleed.calc.files.parameters.utils import Assignment
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.version import Version


_DOMAIN_GEO_OFFSETS = {  # DISPLACEMENTS geo offsets
    'first': 'Ag 2 z offset = 0.03',
    }
_DOMAIN_OFFSETS = {  # VIBROCC search offsets, more than OCC 1
    'first': '\nGEO 1 = Ag 0 0 0.05\nVIB 1 = Ag 0.04\n',
    'second': '\nGEO 2 = Ag 0.01 0 0\nVIB 2 = Ag 0.01\n',
    }
_GENERIC_POST = '-llapack -lpthread -lblas -fbacktrace'
_LMAX_LOGS = {
    'ignored': 'large phaseshift values being ignored',
    'min': 'smaller than the minimum LMAX',
    'small': 'Found small LMAX value',
    }
_LMAX_MIN = DEFAULTS['LMAX_MIN']
_INFERRED_LMAX = {  # id: (inferred, given, expect, log)
    'below default min': (3,
                          LMax(),
                          LMax(_LMAX_MIN, _LMAX_MIN),
                          _LMAX_LOGS['min']),
    'small above default min': (7,
                                LMax(),
                                LMax(_LMAX_MIN, 7),
                                _LMAX_LOGS['small']),
    'above default min': (10, LMax(), LMax(_LMAX_MIN, 10), None),
    'given above inferred': (5, LMax(9), LMax(9, 9), None),
    'given below inferred': (12, LMax(9), LMax(9, 9), _LMAX_LOGS['ignored']),
    'given min and max': (9, LMax(7, 11), LMax(7, 11), None),
    }
_MODULE = 'viperleed.calc.classes.rparams.rparams'
_NO_DELTA_LOG = 'no delta file was found'
_OPENBLAS_POST = '-lopenblas -fbacktrace'
_PRE = 'gfortran -O2'
_PROBE = 'viperleed.calc.lib.fortran_utils.gfortran_finds_openblas'


class TestGenerateSearchPars:
    """Tests for the Rparams.generateSearchPars method."""

    def test_header_from_other_version(self, tmp_path, mocker):
        """Check that a search refuses a delta of another version."""
        rpars = Rparams()
        rpars.TL_VERSION = Version('1.6.0')
        delta = tmp_path/'DEL_1_Ag'
        delta.write_text('title\n    8   12    5\n', encoding='utf-8')
        atom = mocker.MagicMock(is_bulk=False, num=1,
                                disp_occ={'Ag': [1.0]})
        slab = mocker.MagicMock(deltas_initialized=False)
        slab.__iter__.return_value = [atom]
        with execute_in_dir(tmp_path), pytest.raises(RuntimeError):
            rpars.generateSearchPars(slab)

    @fixture(name='prepare_search')
    def factory_prepare_search(self, data_path):
        """Return a function that gets a slab ready for a search.

        The slab has VIBROCC offsets (Ag(100)/mergeDisp/VIBROCC plus
        more_offsets lines), DISPLACEMENTS (DISPLACEMENTS_mixed, plus
        a geo_offset line in its GEO_DELTA block) and fake delta
        files, as before a search-only run (RUN = 3).
        """
        inputs_path = data_path / 'Ag(100)/mergeDisp'

        def _prepare(slab, rpars, workdir, more_offsets='', geo_offset=''):
            vibrocc_path = workdir / 'VIBROCC'
            vibrocc_path.write_text(
                (inputs_path / 'VIBROCC').read_text(encoding='utf-8')
                + more_offsets,
                encoding='utf-8',
                )
            vibrocc.readVIBROCC(rpars, slab, str(vibrocc_path))
            rpars.fileLoaded['VIBROCC'] = True
            slab.full_update(rpars)
            geo_block = '= GEO_DELTA\n'
            displacements_path = workdir / 'DISPLACEMENTS'
            displacements_path.write_text(
                (inputs_path / 'DISPLACEMENTS_mixed')
                .read_text(encoding='utf-8')
                .replace(geo_block, f'{geo_block}        {geo_offset}\n'),
                encoding='utf-8',
                )
            displacements.readDISPLACEMENTS(rpars, str(displacements_path))
            displacements.readDISPLACEMENTS_block(rpars,
                                                  slab,
                                                  rpars.disp_blocks[0])
            rpars.TL_VERSION = Version('2.0.0')
            for atom in slab:
                for element in (atom.el, 'vac'):
                    delta = workdir/f'DEL_{atom.num}_{element}_1'
                    delta.write_text('', encoding='utf-8')
        return _prepare

    @fixture(name='search_with_vacancies')
    def factory_search_with_vacancies(self, ag100, tmp_path):
        """Return a function that prepares a search without deltas.

        One atom, in the bulk if requested, belongs to a site with
        partial occupation. No atom is displaced, and there are no
        delta files, as before a search-only run (RUN = 3).
        """
        slab, rpars, *_ = ag100
        slab.full_update(rpars)

        def _search(is_bulk):
            for atom in slab:
                atom.initDisp()
                atom.disp_occ = {atom.el: [1.0]}  # No VIBROCC read
            atom = next(at for at in slab if at.is_bulk is is_bulk)
            atom.disp_occ[atom.el] = [0.9]
            with execute_in_dir(tmp_path):
                rpars.generateSearchPars(slab)
            return rpars
        return _search

    def test_bulk_vacancies_need_no_deltas(self, search_with_vacancies):
        """Check that bulk atoms need no delta files. See #674."""
        rpars = search_with_vacancies(is_bulk=True)
        assert all(par.atom is None for par in rpars.searchpars)

    def test_vacancies_without_deltas(self, search_with_vacancies, caplog):
        """Check complaints if a non-bulk atom has no deltas."""
        with pytest.raises(RuntimeError):
            search_with_vacancies(is_bulk=False)
        assert _NO_DELTA_LOG in caplog.text

    @fixture(name='accept_deltas')
    def fixture_accept_deltas(self, mocker):
        """Make checkDelta accept any delta file, after merging offsets.

        The real checkDelta merges offsets, then rejects the empty
        delta files. Accept them, to get to the search parameters.
        """
        mocker.patch(f'{_MODULE}.checkDelta',
                     side_effect=lambda *args: checkDelta(*args) or True)

    @pytest.mark.usefixtures('accept_deltas')
    def test_merges_offsets(self, ag100, prepare_search, tmp_path):
        """Check that searching for deltas merges VIBROCC offsets.

        generateSearchInput does not merge offsets itself: it relies
        on generateSearchPars, run before it also in search-only runs
        (RUN = 3), calling checkDelta, thus Atom.mergeDisp. See #602.
        """
        slab, rpars, *_ = ag100
        prepare_search(slab, rpars, tmp_path)
        atom = slab.atlist[0]
        offset = atom.offset_occ[atom.el]
        merged = [occ + offset for occ in atom.disp_occ[atom.el]]
        assert atom.oriState is None
        with execute_in_dir(tmp_path):
            rpars.generateSearchPars(slab)
        assert atom in rpars.search_atlist
        assert atom.disp_occ[atom.el] == pytest.approx(merged)
        for search_atom in rpars.search_atlist:
            assert search_atom.oriState is not None
            assert not search_atom.offset_occ

    @pytest.mark.usefixtures('accept_deltas')
    def test_merges_offsets_all_domains(self, ag100, make_poscar,
                                        prepare_search, tmp_path, caplog):
        """Check that a multi-domain search merges offsets everywhere.

        Like for a single domain, generateSearchInput relies on this
        for every search atom of every domain. See #602.
        """
        *_, info = ag100
        rpars = Rparams()
        for name, offsets in _DOMAIN_OFFSETS.items():
            workdir = tmp_path / name
            workdir.mkdir()
            domain = DomainParameters(workdir, name)
            domain.slab, domain.rpars, *_ = make_poscar(info)
            prepare_search(domain.slab, domain.rpars, workdir,
                           offsets, _DOMAIN_GEO_OFFSETS.get(name, ''))
            assert sum(bool(atom.offset_geo and atom.offset_vib)
                       for atom in domain.slab) == 1
            rpars.domainParams.append(domain)
        assert sum(np.any(atom.disp_geo_offset['all'][0])
                   for domain in rpars.domainParams
                   for atom in domain.slab) == 1
        rpars.generateSearchPars(None)
        assert not [r for r in caplog.records if r.levelno >= logging.ERROR]
        for domain in rpars.domainParams:
            assert domain.rpars.search_atlist
            for atom in domain.rpars.search_atlist:
                assert atom.oriState is not None
                assert not atom.offset_geo
                assert not atom.offset_vib
                assert not atom.offset_occ
                assert list(atom.disp_geo_offset) == ['all']
                assert np.allclose(atom.disp_geo_offset['all'], 0)


class TestGetFortranCompGfortran:  # pylint: disable=too-few-public-methods
    """Tests for the gfortran flags of Rparams.getFortranComp."""

    _platforms = {  # id: (os_name, probe_result, expect_post, probed)
        'nt, OpenBLAS found': ('nt', True, _OPENBLAS_POST, True),
        'nt, OpenBLAS not found': ('nt', False, _GENERIC_POST, True),
        'posix': ('posix', True, _GENERIC_POST, False),
        }

    @parametrize(platform=_platforms.values(), ids=_platforms)
    def test_post(self, platform, mocker, caplog):
        """Check and log the link flags chosen for gfortran."""
        os_name, found, expect, probed = platform
        rpars = Rparams()  # Before patching os.name: it makes Paths
        mocker.patch('shutil.which', return_value='gfortran')
        mocker.patch('os.name', os_name)
        probe = mocker.patch(_PROBE, return_value=found)
        caplog.set_level(logging.DEBUG)
        rpars.getFortranComp(comp='gfortran')
        pre, post = rpars.FORTRAN_COMP
        assert pre == _PRE
        assert post == expect
        assert probe.called == probed
        blas_flags = expect.replace(' -fbacktrace', '')
        assert f'BLAS flags {blas_flags}' in caplog.text


class TestInheritFrom:
    """Tests for Rparams.inherit_from."""

    _cases = {  # id: (user_given, override, expect_version, overridden)
        'not given': (False, False, '2.0.0', False),
        'not given, override': (False, True, '2.0.0', False),
        'given': (True, False, '1.7.3', False),
        'given, override': (True, True, '2.0.0', True),
        }

    @fixture(name='own_and_other')
    def fixture_own_and_other(self):
        """Return two Rparams with different TL_VERSION."""
        own, other = Rparams(), Rparams()
        own.TL_VERSION = Version('1.7.3')
        other.TL_VERSION = Version('2.0.0')
        return own, other

    @parametrize(case_=_cases.values(), ids=_cases)
    def test_copy(self, case_, own_and_other):
        """Check which values are copied, and which are reported."""
        user_given, override, expect, is_overridden = case_
        own, other = own_and_other
        if user_given:
            own.readParams['TL_VERSION'].append(
                Assignment('1.7.3', 'TL_VERSION')
                )
        overridden = own.inherit_from(other, 'TL_VERSION', override=override)
        assert own.TL_VERSION == expect
        expect_overridden = (
            {'TL_VERSION': ('1.7.3', '2.0.0')} if is_overridden else {}
            )
        assert overridden == expect_overridden

    def test_deep_copy(self, own_and_other):
        """Check that inherited values are copies."""
        own, other = own_and_other
        own.inherit_from(other, 'readParams')
        assert own.readParams == other.readParams
        assert own.readParams is not other.readParams

    def test_not_rparams(self):
        """Check complaints when inheriting from a non-Rparams."""
        with pytest.raises(TypeError, match='requires an Rparams'):
            Rparams().inherit_from(object(), 'TL_VERSION')

    def test_same_value_not_reported(self, own_and_other):
        """Check that overriding with the same value reports nothing."""
        own, other = own_and_other
        own.TL_VERSION = Version('2.0.0')
        own.readParams['TL_VERSION'].append(Assignment('2.0.0', 'TL_VERSION'))
        overridden = own.inherit_from(other, 'TL_VERSION', override=True)
        assert not overridden


@parametrize(case=_INFERRED_LMAX.values(), ids=_INFERRED_LMAX)
def test_update_derived_lmax(case, tmp_path, caplog):
    """Check the LMAX that updateDerivedParams sets, given or not."""
    inferred, given, expect, log = case
    rpars = Rparams()
    rpars.LMAX = copy.copy(given)  # Cases are shared: don't modify
    rpars.TENSOR_INDEX = 1
    rpars.TL_VERSION = Version('2.0.0')
    rpars.paths.tensorleed = tmp_path
    rpars.V0_REAL = [1.0, 2.0, 3.0, 4.0]
    rpars.fileLoaded['PHASESHIFTS'] = True
    phases = [0.5]*(inferred+1) + [0.0]*(18 - inferred)  # L = 0..18
    rpars.phaseshifts = [(1.0, [phases]), (10.0, [phases])]
    caplog.set_level(logging.DEBUG)
    rpars.updateDerivedParams()
    assert expect == rpars.LMAX
    for phrase in _LMAX_LOGS.values():
        assert (phrase in caplog.text) == (phrase == log)


class TestUpdate:
    """Tests for the update method of Rparams."""

    def test_backend_merged(self):
        """Check that a BACKEND preset keeps the other roles."""
        rpars = Rparams()
        rpars.update({'BACKEND': {'search': 'other'}})
        assert rpars.BACKEND == {**DEFAULTS['BACKEND'], 'search': 'other'}

    def test_replaced(self):
        """Check that presets replace the values of other parameters."""
        rpars = Rparams()
        rpars.update({'run': [0, 1]})
        assert rpars.RUN == [0, 1]
