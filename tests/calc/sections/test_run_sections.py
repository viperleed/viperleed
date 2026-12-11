"""Tests for module run_sections of viperleed.calc.sections."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-05-28'
__license__ = 'GPLv3+'

from collections import defaultdict

import numpy as np
import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.atom import Atom
from viperleed.calc.classes.rparams.domain_params import DomainParameters
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.max_tl_displacement import (
    MaxTLAction,
    )
from viperleed.calc.classes.sitetype import Sitetype
from viperleed.calc.sections.run_sections import run_section
from viperleed.calc.sections.run_sections import section_loop


_MODULE = 'viperleed.calc.sections.run_sections'


@fixture(name='patch_common')
def fixture_patch_common(mocker):
    """Replace implementation details with mocks."""
    for func in ('viperleed.calc.files.parameters.update',
                 f'{_MODULE}.cleanup',
                 f'{_MODULE}.move_oldruns'):
        mocker.patch(func, return_value=None)


def make_fake_run_section(actions_per_index=None, every_call=None):
    """Return a stateful fake_run_section.

    Parameters
    ----------
    actions_per_index : dict, optional
        Keys are section indices, values are sequences of callables
        representing actions to perform when the corresponding
        section is executed. Each action is a callable taking
        a single `rpars` argument.
    every_call : dict, optional
        Keys are section indices, values are callables taking a
        single `rpars` argument, performed at every execution of
        the corresponding section.
    """
    call_counts = defaultdict(int)

    def fake_run_section(index, _slab, rpars):
        call_counts[index] += 1
        rpars.runHistory.append(index)

        if every_call and index in every_call:
            every_call[index](rpars)
        if actions_per_index and index in actions_per_index:
            action_list = actions_per_index[index]
            call_index = call_counts[index] - 1  # 0-based
            if call_index < len(action_list):
                action = action_list[call_index]
                action(rpars)

    return fake_run_section


class TestRunSection:
    """Tests for the run_section function."""

    def test_search_marks_domains_as_require_refcalc(self, mocker):
        """Check that all domains require a refcalc after a search."""
        rpars = Rparams()
        for file in rpars.fileLoaded:
            # Fake that all files have been read already to skip
            # all the code that loads files before running.
            rpars.fileLoaded[file] = True
        rpars.domainParams = [mocker.MagicMock(refcalc_required=False)]
        mock_search = mocker.patch('viperleed.calc.sections.search.search')
        run_section(3, mocker.MagicMock(name='slab'), rpars)
        mock_search.assert_called_once()
        assert all(d.refcalc_required for d in rpars.domainParams)


@pytest.mark.usefixtures('patch_common')
class TestSectionLoop:
    """Tests for the section_loop function."""

    @fixture(name='dummy_slab')
    def _make_dummy_slab(self, mocker):
        slab = mocker.MagicMock()
        slab.preprocessed = False
        slab.__iter__.return_value = []
        return slab

    @fixture(name='dummy_rp')
    def _make_dummy_rp(self):
        rpars = Rparams()
        rpars.HALTING = 3    # don't halt unless specified
        rpars.fileLoaded['EXPBEAMS'] = True
        return rpars

    def make_attr_setter_list(attr_name, values):
        """
        Returns a list of functions, each of which sets `rp.attr_name` to a
        specific value.

        Useful for use in `actions = {index: [func1, func2, ...]}` where each
        func is called per invocation.
        """
        return [lambda rp, val=val: setattr(rp, attr_name, val)
                for val in values]

    def make_is_too_far_by_section(which_calls):
        """Return a function that returns True only if it's called for the Nth
        time and N is in the which_calls argument."""
        call_count = {'count': -1}

        def is_too_far(_atom):
            # simulate one call per section
            call_count['count'] += 1
            # pylint: disable-next=unsupported-membership-test  # dict
            return call_count['count'] in which_calls
        return is_too_far

    def set_multi_search(rpars):
        rpars.disp_blocks = [('dummy_lines', 'search 1'),
                             ('dummy_lines', 'search 2')]

    def set_looped_search(rpars):
        rpars.disp_blocks = [('dummy_lines', 'search 1')]
        rpars.disp_loops = [(0, 0)]

    def set_nested_looped_search(rpars):
        """Inner loop at beginning"""
        rpars.disp_blocks = [('dummy_lines', 'search 1'),
                             ('dummy_lines', 'search 2'),]
        rpars.disp_loops = [(0, 0), (0, 1)]

    def set_nested_looped_search_2(rpars):
        """Inner loop at end"""
        rpars.disp_blocks = [('dummy_lines', 'search 1'),
                             ('dummy_lines', 'search 2'),]
        rpars.disp_loops = [(0, 1), (1, 1)]

    def raise_fake_error(_rpars):
        raise RuntimeError('Testing Error')

    def raise_keyboard_interrupt(_rpars):
        raise KeyboardInterrupt

    valid_runs = {  # name: (RUN, actions, expect)
        'init': ([0], {}, [0]),
        'halt after init': ([0, 1], {
            0: [lambda rp: setattr(rp, 'HALTING', 2)]
            }, [0]),
        'refcalc, with EXPBEAMS': ([0, 1], {}, [0, 1, 11]),
        'one search block': ([0, 1, 2, 3], {}, [0, 1, 11, 2, 3, 31, 12]),
        'explicit rfac': ([0, 1, 11, 2, 3, 31, 12], {},
                          [0, 1, 11, 2, 3, 31, 12]),
        '2 blocks': ([0, 1, 2, 3], {0: [set_multi_search]},
                     [0, 1, 11, 2, 3, 31, 12, 2, 3, 31, 12]),
        '2 blocks explicit': ([0, 1, 2, 3, 2, 3], {0: [set_multi_search]},
                              [0, 1, 11, 2, 3, 31, 12, 2, 3, 31, 12]),
        'loop': ([0, 1, 2, 3], {
                0: [set_looped_search],
                3: make_attr_setter_list('last_R', [0.2, 0.2])
                },
            [0, 1, 11] + [2, 3, 31, 12]*2),
        'loop with improvement': ([0, 1, 2, 3], {
            0: [set_looped_search],
            3: make_attr_setter_list('last_R', [0.3, 0.2, 0.2])
            },
            [0, 1, 11] + [2, 3, 31, 12]*3),
        'nested loop trivial': ([0, 1, 2, 3], {
            0: [set_nested_looped_search],
            3: make_attr_setter_list('last_R', [0.2]*5)
            },
            [0, 1, 11] + [2, 3, 31, 12]*5),
        'nested loop improvement': ([0, 1, 2, 3], {
            0: [set_nested_looped_search],
            3: make_attr_setter_list(
                'last_R', [0.3, 0.25, 0.25] + [0.24]*4
                ),
            },
            [0, 1, 11] + [2, 3, 31, 12]*7),
        'nested loop trivial 2': ([0, 1, 2, 3], {
            0: [set_nested_looped_search_2],
            3: make_attr_setter_list('last_R', [0.2]*5)
            },
            [0, 1, 11] + [2, 3, 31, 12]*5),
        'nested loop improvement 2': ([0, 1, 2, 3], {
            0: [set_nested_looped_search_2],
            3: make_attr_setter_list(
                'last_R', [0.3, 0.25] + [0.24]*4
                ),
            },
            [0, 1, 11] + [2, 3, 31, 12]*6),
        }

    domain_runs = {  # name: (RUN, actions, expect)
        'init': ([0], {}, [0]),
        'refcalc': ([0, 1], {}, [0, 1]),
        'one search block': ([0, 1, 2, 3], {}, [0, 1, 2, 3, 31, 12]),
        'explicit rfac': ([0, 1, 2, 3, 31, 12], {},
                          [0, 1, 2, 3, 31, 12]),
        '2 blocks': ([0, 1, 2, 3], {0: [set_multi_search]},
                     [0, 1, 2, 3, 31, 12, 2, 3, 31, 12]),
        'loop': ([0, 1, 2, 3], {
            0: [set_looped_search],
            3: make_attr_setter_list('last_R', [0.2, 0.2])
            },
            [0, 1] + [2, 3, 31, 12]*2),
        'loop with improvement': ([0, 1, 2, 3], {
            0: [set_looped_search],
            3: make_attr_setter_list('last_R', [0.3, 0.2, 0.2])
            },
            [0, 1] + [2, 3, 31, 12]*3),
        }

    max_disp_runs = {   # name: (RUN, actions, which, expect_code, expect)
        'default': ([0, 1, 2, 3], {0: [set_multi_search]}, MaxTLAction.REFCALC,
                    [0, 1, 11, 2, 3, 31, 12, 1, 11, 2, 3, 31, 12]),
        'ignore': ([0, 1, 2, 3], {0: [set_multi_search]}, MaxTLAction.IGNORE,
                   [0, 1, 11, 2, 3, 31, 12, 2, 3, 31, 12]),
        'stop': ([0, 1, 2, 3], {0: [set_multi_search]}, MaxTLAction.STOP,
                 [0, 1, 11, 2, 3, 31, 12]),
        'timeout': ([0, 1, 2, 3], {
            0: [set_multi_search],
            1: [lambda rp: setattr(rp, 'last_refcalc_time', 1e5)]
                }, MaxTLAction.REFCALC, [0, 1, 11, 2, 3, 31, 12]),
        'known time': ([0, 1, 2, 3], {
            0: [set_multi_search],
            1: [lambda rp: setattr(rp, 'last_refcalc_time', 1)]
                }, MaxTLAction.REFCALC, [0, 1, 11, 2, 3, 31, 12,
                                         1, 11, 2, 3, 31, 12]),
        'loop with ignore': ([0, 1, 2, 3], {
            0: [set_looped_search],
            3: make_attr_setter_list('last_R', [0.2, 0.2])
            },
            MaxTLAction.IGNORE,
            [0, 1, 11] + [2, 3, 31, 12]*2),
        }

    stopped_runs = {  # name: (RUN, actions, expect_code, expect_history)
        'user STOP': ([0, 1, 2, 3], {
            1: [lambda rp: setattr(rp, 'STOP', True)]}, 0, [0, 1, 11]),
        'halting': ([0, 1, 2, 3], {
            1: [lambda rp: setattr(rp, 'halt', 3)]}, 0, [0, 1]),
        'KeyboardInterrupt': ([0, 1, 2, 3], {
            1: [raise_keyboard_interrupt]}, 1, [0, 1]),
        'Exception': ([0, 1, 2, 3], {
            1: [raise_fake_error]}, 3, [0, 1]),
        }

    @parametrize('run,actions,expect', valid_runs.values(), ids=valid_runs)
    def test_section_loop_valid(self, run, actions, expect,
                                dummy_rp, dummy_slab, monkeypatch):
        dummy_rp.RUN = run[:]

        monkeypatch.setattr(f'{_MODULE}.run_section',
                            make_fake_run_section(actions))
        exit_code, _ = section_loop(dummy_rp, dummy_slab)

        assert exit_code == 0
        assert dummy_rp.runHistory == expect

    @parametrize('run,actions,expect', domain_runs.values(), ids=domain_runs)
    def test_section_loop_valid_with_domains(self, run, actions, expect,
                                             dummy_rp, dummy_slab,
                                             monkeypatch):
        dummy_rp.RUN = run[:]
        domain = DomainParameters('.', 'dummy_name')
        domain.rpars = Rparams()
        domain.rpars.HALTING = 3
        domain.slab = dummy_slab
        dummy_rp.domainParams = [domain]

        monkeypatch.setattr(f'{_MODULE}.run_section',
                            make_fake_run_section(actions))
        exit_code, _ = section_loop(dummy_rp, dummy_slab)

        assert exit_code == 0
        assert dummy_rp.runHistory == expect

    @pytest.mark.timeout(5)
    @parametrize('run,actions,which,expect', max_disp_runs.values(),
                 ids=max_disp_runs)
    def test_section_loop_valid_max_tl_disp(self, run, actions, which, expect,
                                            dummy_rp, dummy_slab, monkeypatch):
        dummy_rp.RUN = run[:]
        dummy_rp.MAX_TL_DISPLACEMENT.action = which

        # always exceed MAX_TL_DISPLACEMENT limit
        monkeypatch.setattr(
            f'{_MODULE}._check_exceeds_tl_limit',
            lambda *_args, **_kwargs: True)
        monkeypatch.setattr(f'{_MODULE}.run_section',
                            make_fake_run_section(actions))
        exit_code, _ = section_loop(dummy_rp, dummy_slab)

        assert exit_code == 0
        assert dummy_rp.runHistory == expect

    @parametrize('run,actions,expect_code,expect_history',
                 stopped_runs.values(), ids=stopped_runs)
    def test_section_loop_stops(self, run, actions,
                                expect_code, expect_history, dummy_rp,
                                dummy_slab, monkeypatch):
        dummy_rp.RUN = run[:]

        monkeypatch.setattr(f'{_MODULE}.run_section',
                            make_fake_run_section(actions))
        exit_code, _ = section_loop(dummy_rp, dummy_slab)

        assert exit_code == expect_code
        assert dummy_rp.runHistory == expect_history


@pytest.mark.usefixtures('patch_common')
class TestDomainRefcalcFlags:
    """Tests for which domains section_loop runs a refcalc for."""

    @fixture(name='rpars')
    def fixture_rpars(self, mocker):
        """Return main Rparams with two domains, none flagged."""
        rpars = Rparams()
        rpars.HALTING = 3
        rpars.fileLoaded['EXPBEAMS'] = False  # No inserted R factors
        slab = mocker.MagicMock(preprocessed=True)
        slab.__iter__.return_value = []
        rpars.domainParams = []
        for name in ('A', 'B'):
            domain = DomainParameters('.', name)
            domain.rpars = Rparams()
            domain.rpars.HALTING = 3
            domain.slab = slab
            rpars.domainParams.append(domain)
        return rpars

    @fixture(name='refcalcs')
    def fixture_refcalcs(self, mocker):
        """Patch run_section; return domains flagged at each refcalc."""
        flagged_at_refcalc = []

        def _refcalc_flagged(rpars):  # As refcalc_domains does
            flagged = [d for d in rpars.domainParams if d.refcalc_required]
            flagged_at_refcalc.append([d.name for d in flagged])
            for domain in flagged:
                domain.refcalc_required = False

        def _flag_all(rpars):  # As run_section does after a search
            for domain in rpars.domainParams:
                domain.refcalc_required = True

        mocker.patch(f'{_MODULE}.run_section',
                     make_fake_run_section(every_call={1: _refcalc_flagged,
                                                       3: _flag_all}))
        return flagged_at_refcalc

    _explicit = {
        'after deltas': ([0, 2, 1], [['A', 'B']]),
        'twice': ([0, 1, 2, 1], [['A', 'B'], ['A', 'B']]),
        }

    @parametrize('run,expect', _explicit.values(), ids=_explicit)
    def test_explicit_refcalc_all_domains(self, run, expect,
                                          rpars, refcalcs, mocker):
        """Check that an explicit refcalc runs for all domains."""
        rpars.RUN = run[:]
        exit_code, _ = section_loop(rpars, mocker.MagicMock())
        assert exit_code == 0
        assert refcalcs == expect

    _segment = {  # name: (RUN, flagged, history, refcalcs, message)
        'one flagged': ([0, 4], 'A', [0, 1, 2, 3], [['A']],
                        'reference calculations for domains A, then'),
        'none flagged': ([0, 4], '', [0, 2, 3], [],
                         'no domain requires a reference calculation'),
        'explicit around': ([0, 1, 4, 1], '',
                            [0, 1, 2, 3, 1], [['A', 'B'], ['A', 'B']],
                            'no domain requires a reference calculation'),
        'twice': ([0, 4, 4], '', [0, 2, 3, 1, 2, 3], [['A', 'B']],
                  'reference calculations for domains A, B, then'),
        'twice, one flagged': ([0, 4, 4], 'B', [0, 1, 2, 3, 1, 2, 3],
                               [['B'], ['A', 'B']],
                               'reference calculations for domains B, then'),
        }

    @parametrize('run,flagged,history,expect,message', _segment.values(),
                 ids=_segment)
    def test_domain_segment(self, run, flagged, history, expect, message,
                            rpars, refcalcs, caplog, mocker):
        """Check segment refcalcs run for flagged domains only."""
        rpars.RUN = run[:]
        for domain in rpars.domainParams:
            domain.refcalc_required = domain.name in flagged
        caplog.set_level('INFO')
        exit_code, _ = section_loop(rpars, mocker.MagicMock())
        assert exit_code == 0
        assert rpars.runHistory == history
        assert refcalcs == expect
        assert message in caplog.text

    def test_domain_segment_follow_ups(self, rpars, refcalcs, mocker):
        """Check R factors inserted after a domain segment refcalc."""
        rpars.fileLoaded['EXPBEAMS'] = True
        rpars.RUN = [0, 4, 4]
        exit_code, _ = section_loop(rpars, mocker.MagicMock())
        assert exit_code == 0
        assert rpars.runHistory == [0, 2, 3, 31, 12, 1, 11, 2, 3, 31, 12]
        assert refcalcs == [['A', 'B']]

    def test_inserted_refcalc_flagged_only(self, rpars, refcalcs, mocker):
        """Check that a MAX_TL_DISPLACEMENT refcalc is not for all.

        Only the domains flagged by the search (all of them, at the
        moment) need a reference calculation before the next block.
        """
        def _exceeds_with_one_flagged(rpars, _slab):
            rpars.domainParams[1].refcalc_required = False
            return True

        mocker.patch(f'{_MODULE}._check_exceeds_tl_limit',
                     side_effect=_exceeds_with_one_flagged)
        rpars.fileLoaded['EXPBEAMS'] = True
        rpars.disp_blocks = [('lines', 'block 1'), ('lines', 'block 2')]
        rpars.MAX_TL_DISPLACEMENT.action = MaxTLAction.REFCALC
        rpars.RUN = [0, 2, 3]
        exit_code, _ = section_loop(rpars, mocker.MagicMock())
        assert exit_code == 0
        assert rpars.runHistory == [0, 2, 3, 31, 12, 1, 11, 2, 3, 31, 12]
        assert refcalcs == [['A']]


@pytest.mark.usefixtures('patch_common')
class TestDomainMaxTLDisplacement:
    """Tests for MAX_TL_DISPLACEMENT checks on the slabs of all domains."""

    @staticmethod
    def _make_slab(mocker, shift):
        """Return a slab with an atom `shift` Angstrom from its oriState."""
        slab = mocker.MagicMock(preprocessed=True)
        slab.ucell = 5 * np.identity(3)
        site = Sitetype('Ni', 'top')
        site.vibamp = {'Ni': 0.1}
        site.oriState = Sitetype('Ni', 'top')
        site.oriState.vibamp = {'Ni': 0.1}
        atom = Atom('Ni', (0.2, 0.2, 0.2), 1, slab)
        atom.site = site
        atom.cartpos = np.array([1., 1., 1.]) + (shift, 0, 0)
        atom.oriState = Atom('Ni', (0.2, 0.2, 0.2), 1, slab)
        atom.oriState.cartpos = np.array([1., 1., 1.])
        slab.__iter__.return_value = [atom]
        return slab

    @fixture(name='make_rpars')
    def fixture_make_rpars(self, mocker):
        """Return a factory of Rparams with domains A and B."""
        def _make(action, shift_a, shift_b):
            rpars = Rparams()
            rpars.HALTING = 3
            rpars.fileLoaded['EXPBEAMS'] = True
            rpars.MAX_TL_DISPLACEMENT.action = action
            rpars.disp_blocks = [('lines', 'block 1'), ('lines', 'block 2')]
            rpars.RUN = [0, 2, 3]
            rpars.domainParams = []
            for name, shift in (('A', shift_a), ('B', shift_b)):
                domain = DomainParameters('.', name)
                domain.rpars = Rparams()
                domain.rpars.HALTING = 3
                domain.slab = self._make_slab(mocker, shift)
                rpars.domainParams.append(domain)
            return rpars
        return _make

    _over = 10 * Rparams().MAX_TL_DISPLACEMENT.geo
    _cases = {  # name: (action, shifts, history)
        'refcalc': (MaxTLAction.REFCALC, (0, _over),
                    [0, 2, 3, 31, 12, 1, 11, 2, 3, 31, 12]),
        'stop': (MaxTLAction.STOP, (0, _over), [0, 2, 3, 31, 12]),
        'ignore': (MaxTLAction.IGNORE, (0, _over),
                   [0, 2, 3, 31, 12, 2, 3, 31, 12]),
        'refcalc, first over': (MaxTLAction.REFCALC, (_over, 0),
                                [0, 2, 3, 31, 12, 1, 11, 2, 3, 31, 12]),
        'refcalc, both under': (MaxTLAction.REFCALC, (0, 0),
                                [0, 2, 3, 31, 12, 2, 3, 31, 12]),
        'stop, both under': (MaxTLAction.STOP, (0, 0),
                             [0, 2, 3, 31, 12, 2, 3, 31, 12]),
        }

    @parametrize('action,shifts,history', _cases.values(), ids=_cases)
    def test_any_domain_over_limit(self, action, shifts, history,
                                   make_rpars, mocker):
        """Check the action taken if any domain exceeds the limit."""
        rpars = make_rpars(action, *shifts)
        mocker.patch(f'{_MODULE}.run_section', make_fake_run_section())
        exit_code, _ = section_loop(rpars, mocker.MagicMock())
        assert exit_code == 0
        assert rpars.runHistory == history

    _logged = {
        'second': ((0, _over), 'domains B.'),
        'first': ((_over, 0), 'domains A.'),
        'both': ((_over, _over), 'domains A, B.'),
        }

    @parametrize('shifts,message', _logged.values(), ids=_logged)
    def test_log_names_domains(self, shifts, message, make_rpars,
                               caplog, mocker):
        """Check that the domains over the limit are logged."""
        rpars = make_rpars(MaxTLAction.IGNORE, *shifts)
        mocker.patch(f'{_MODULE}.run_section', make_fake_run_section())
        caplog.set_level('INFO')
        section_loop(rpars, mocker.MagicMock())
        assert f'exceed MAX_TL_DISPLACEMENT in {message}' in caplog.text

    def test_no_log_both_under(self, make_rpars, caplog, mocker):
        """Check that nothing is logged if no domain exceeds the limit."""
        rpars = make_rpars(MaxTLAction.IGNORE, 0, 0)
        mocker.patch(f'{_MODULE}.run_section', make_fake_run_section())
        caplog.set_level('INFO')
        section_loop(rpars, mocker.MagicMock())
        assert 'MAX_TL_DISPLACEMENT' not in caplog.text
