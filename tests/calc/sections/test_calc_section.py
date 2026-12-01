"""Tests for module calc_section of viperleed.calc.sections."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-24'
__license__ = 'GPLv3+'

import pytest
from pytest_cases import parametrize

from viperleed.calc.sections.calc_section import CalcSection as Section

_ALIASES = {
    Section.INITIALIZATION: ('0', 'ini', 'init', 'initialize',
                             'initialise', 'initialization',
                             'initialisation', 'INITIALIZATION'),
    Section.REFCALC: ('1', 'ref', 'fd', 'refcalc', 'ref_calc',
                      'reference', 'reference_calculation',
                      'fd_calc', 'full_dynamic', 'fulldynamic_calculation'),
    Section.RFACTOR_REFCALC: ('11', 'rfac', 'r_fac', 'rfactor', 'r_factor',
                              'RFACTOR_REFCALC'),
    Section.RFACTOR_SUPERPOS: ('12', 'rfacsuper', 'rfac_super',
                               'r_factor_superpos', 'RFACTOR_SUPERPOS'),
    Section.DELTAS: ('2', 'del', 'delta', 'deltas', 'delta_calculation',
                     'deltascalc', 'deltaamplitudes', 'delta_amplitudes',
                     'DELTA_AMPLITUDES'),
    Section.SEARCH: ('3', 'search', 'structure_search', 'struct_search',
                     'structsearch'),
    Section.SUPERPOS: ('31', 'sup', 'super', 'superpos'),
    Section.DOMAINS: ('4', 'dom', 'domain', 'domains',
                      'domain_calculation', 'domainscalc', 'domains_calc'),
    Section.ERRORCALC: ('5', 'err', 'error', 'errors', 'errorcalc',
                        'error_calculation', 'errors_calc',
                        'error_calculation'),
    Section.FD_OPTIMIZATION: ('6', 'opt', 'optimize', 'optimisation',
                              'fdopt', 'fd_opt', 'fd_optimization',
                              'full_dynamic_optimization',
                              'fulldynamic_optimise'),
    }


@parametrize('section,alias', ((section, alias)
                               for section, aliases in _ALIASES.items()
                               for alias in aliases))
def test_alias(section, alias):
    """Check that `alias` is interpreted as `section`."""
    assert Section(alias) is section


@parametrize(alias=('Ref', 'RefCalc', 'SuperPos', 'RFAC_Super', 'FD_Opt'))
def test_alias_case_insensitive(alias):
    """Check that aliases are not case sensitive."""
    assert Section(alias) is Section(alias.lower())


_STARTS_WITH_ALIAS = {
    'superposition': Section.SUPERPOS,
    'super_pos': Section.SUPERPOS,
    'rfactors': Section.RFACTOR_REFCALC,
    'rfac_refcalc': Section.RFACTOR_REFCALC,
    'rfactor_superposition': Section.RFACTOR_SUPERPOS,
    'refcalcx': Section.REFCALC,
    'fd_': Section.REFCALC,
    'fd_optimizer': Section.FD_OPTIMIZATION,
    'optim': Section.FD_OPTIMIZATION,
    'initt': Section.INITIALIZATION,
    'deltaz': Section.DELTAS,
    'Superposition': Section.SUPERPOS,
    }


@parametrize('name,section', _STARTS_WITH_ALIAS.items())
def test_starts_with_alias(name, section):
    """Check that names starting with an alias give the longest one."""
    assert Section(name) is section


_INVALID = ('unknown', 'xref', 'ref calc', 'ref-calc', 'ref-calcx',
            'delta-', 'delta-amplitudes', 'fd-opt', 'fd-optimization',
            '', 'ref:search', 'search:superpos', 'super:pos')


@parametrize(alias=_INVALID)
def test_invalid_alias(alias):
    """Check that an unknown section name is not accepted."""
    with pytest.raises(ValueError, match='is not a valid CalcSection'):
        Section(alias)


@parametrize('string_,expect', (
    ('ref:search', (Section.REFCALC, Section.DELTAS, Section.SEARCH)),
    ('init:ref', (Section.INITIALIZATION, Section.REFCALC)),
    ('delta:search', (Section.DELTAS, Section.SEARCH)),
    ('1:search', (Section.REFCALC, Section.DELTAS, Section.SEARCH)),
    ('search:superpos', (Section.SEARCH, Section.SUPERPOS)),
    ('ref:opt', (Section.REFCALC, Section.DELTAS, Section.SEARCH,
                 Section.FD_OPTIMIZATION)),
    ('init:superpos', (Section.INITIALIZATION, Section.REFCALC,
                       Section.DELTAS, Section.SEARCH, Section.SUPERPOS)),
    ('1:opt', (Section.REFCALC, Section.DELTAS, Section.SEARCH,
               Section.FD_OPTIMIZATION)),
    ('1-3', (Section.REFCALC, Section.DELTAS, Section.SEARCH)),
    ('1:3', (Section.REFCALC, Section.DELTAS, Section.SEARCH)),
    ('2-5', (Section.DELTAS, Section.SEARCH, Section.DOMAINS,
             Section.ERRORCALC)),
    ))
def test_range_of_sections(string_, expect):
    """Check that a range of sections is the expected sequence."""
    assert Section.sequence_from_string(string_) == expect


_HYPHEN_HINTS = {
    'ref-search': "Use 'ref:search' for a range",
    'init-ref': "Use 'init:ref' for a range",
    'delta-search': "Use 'delta:search' for a range",
    '1-search': "Use '1:search' for a range",
    '2-err': "Use '2-5' for the same sections",
    'ref-opt': "Use 'ref:opt' for a range",
    'init-error': "Use 'init:error' for a range",
    'ref-superpos': "Use 'ref:superpos' for a range",
    'ref-calc': "Use 'ref_calc': names contain no hyphen",
    'delta-amplitudes': "Use 'delta_amplitudes': names contain no hyphen",
    'fd-opt': "Use 'fd_opt': names contain no hyphen",
    'fd-optimization': "Use 'fd_optimization': names contain no hyphen",
    'ref-calc:search': "Use 'ref_calc:search': names contain no hyphen",
    }


@parametrize('string_,hint', _HYPHEN_HINTS.items(), ids=_HYPHEN_HINTS)
def test_hyphen_hint(string_, hint):
    """Check that misplaced hyphens are refused with the right hint."""
    with pytest.raises(ValueError, match=hint):
        Section.sequence_from_string(string_)


@parametrize(string_=('2-superpos', 'search-ref'))
def test_hyphen_no_hint_for_invalid_range(string_):
    """Check no hint for a hyphen range that has no valid spelling."""
    with pytest.raises(ValueError, match='CalcSection') as exc_info:
        Section.sequence_from_string(string_)
    assert 'Use ' not in str(exc_info.value)


_INVALID_RANGES = ('super:pos', 'fd-opt-x', 'ref:search:x', 'x:search',
                   'search:superpos:', 'search:ref', '1:2:3',
                   'ref:del:search', '1-3-5', '1--3', '+1-3', '1-', '-1',
                   '1 - 3')


@parametrize(string_=_INVALID_RANGES)
def test_invalid_range(string_):
    """Check that a string that is no section or range is refused."""
    with pytest.raises(ValueError, match='CalcSection') as exc_info:
        Section.sequence_from_string(string_)
    assert 'Use ' not in str(exc_info.value)
