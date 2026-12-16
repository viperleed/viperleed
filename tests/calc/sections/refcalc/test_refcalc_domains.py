"""Tests for refcalc_domains of viperleed.calc.sections.refcalc."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-25'
__license__ = 'GPLv3+'

import pytest
from pytest_cases import fixture

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.sections.refcalc import refcalc_domains

_MODULE = 'viperleed.calc.sections.refcalc'


class TestRefcalcDomains:
    """Tests for running reference calculations of domains."""

    @fixture(name='rpars')
    def fixture_rpars(self, mocker):
        """Return main Rparams with three domains, A and C flagged."""
        rpars = Rparams()
        rpars.FORTRAN_COMP = ['gfortran', '']
        mocker.patch.object(rpars, 'updateCores')
        rpars.domainParams = []
        for name, flagged in zip('ABC', (True, False, True)):
            domain = mocker.MagicMock(refcalc_required=flagged)
            domain.name = name
            rpars.domainParams.append(domain)
        return rpars

    @fixture(name='mock_run')
    def fixture_mock_run(self, mocker):
        """Replace the refcalc of one domain with a mock."""
        return mocker.patch(f'{_MODULE}.run_refcalc_for_one_domain')

    @fixture(name='mock_average')
    def fixture_mock_average(self, mocker):
        """Replace beam averaging and writing with mocks."""
        for func in ('writeOUTBEAMS', 'writeFdOut'):
            mocker.patch(f'{_MODULE}.beams.{func}')
        return mocker.patch(f'{_MODULE}.beams.averageBeams',
                            return_value=[])

    def test_flags_reset(self, rpars, mock_run, mock_average):
        """Check that the domains calculated are no longer flagged."""
        refcalc_domains(rpars)
        assert [d.name for d in (c[0][0] for c in mock_run.call_args_list)
                ] == ['A', 'C']
        assert not any(d.refcalc_required for d in rpars.domainParams)
        mock_average.assert_not_called()

    def test_failed_stays_flagged(self, rpars, mock_run, mock_average):
        """Check that a domain whose refcalc fails stays flagged."""
        def _fail_for_c(domain):
            if domain.name == 'C':
                raise RuntimeError('Testing error')
        mock_run.side_effect = _fail_for_c
        with pytest.raises(RuntimeError):
            refcalc_domains(rpars)
        flagged = {d.name: d.refcalc_required for d in rpars.domainParams}
        assert flagged == {'A': False, 'B': False, 'C': True}
        mock_average.assert_not_called()

    @fixture(name='all_flagged')
    def fixture_all_flagged(self, rpars):
        """Flag all domains as requiring a refcalc."""
        for domain in rpars.domainParams:
            domain.refcalc_required = True

    @pytest.mark.usefixtures('all_flagged')
    def test_all_domains_averaged(self, rpars, mock_run, mock_average):
        """Check unweighted averaging if all domains were calculated."""
        refcalc_domains(rpars)
        assert mock_run.call_count == 3
        mock_average.assert_called_once()
        assert mock_average.call_args[1]['weights'] is None

    @pytest.mark.usefixtures('all_flagged', 'mock_run')
    def test_all_domains_weighted(self, rpars, mock_average):
        """Check averaging with search weights after a search."""
        rpars.runHistory = [0, 1, 2, 3]
        rpars.searchResultConfig = [[(20, 0), (30, 0), (50, 0)]]
        refcalc_domains(rpars)
        mock_average.assert_called_once()
        assert mock_average.call_args[1]['weights'] == [20, 30, 50]
        assert not any(d.refcalc_required for d in rpars.domainParams)

    @pytest.mark.usefixtures('all_flagged', 'mock_run', 'mock_average')
    def test_averaged_spectrum_stored(self, rpars, mocker):
        """Check that the averaged spectrum is stored for R factor."""
        write_fd_out = mocker.patch(f'{_MODULE}.beams.writeFdOut',
                                    return_value='averaged spectrum')
        refcalc_domains(rpars)
        write_fd_out.assert_called_once()
        assert rpars.refcalc_fdout == 'averaged spectrum'

    def test_none_flagged(self, rpars, mock_run, mock_average, caplog):
        """Check that nothing runs when no domain is flagged."""
        for domain in rpars.domainParams:
            domain.refcalc_required = False
        caplog.set_level('INFO')
        refcalc_domains(rpars)
        mock_run.assert_not_called()
        mock_average.assert_not_called()
        assert 'Found no domain which requires' in caplog.text
