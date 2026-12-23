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
                               'r_factor_superpos', 'RFACTOR_SUPERPOS',
                               'rfac_sup', 'rfacsup', 'rfactor_sup',
                               'r_fac_sup'),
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
    'rfac_supx': Section.RFACTOR_SUPERPOS,
    'refcalcx': Section.REFCALC,
    'fd_': Section.REFCALC,
    'fd_optimizer': Section.FD_OPTIMIZATION,
    'optim': Section.FD_OPTIMIZATION,
    'initt': Section.INITIALIZATION,
    'deltaz': Section.DELTAS,
    'Superposition': Section.SUPERPOS,
    }


@parametrize('number,section', (('01', Section.REFCALC),
                                ('031', Section.SUPERPOS),
                                ('00', Section.INITIALIZATION)))
def test_leading_zeros(number, section):
    """Check that a section number may have leading zeros."""
    assert Section(number) is section


@parametrize('name,section', _STARTS_WITH_ALIAS.items())
def test_starts_with_alias(name, section):
    """Check that names starting with an alias give the longest one."""
    assert Section(name) is section


_INVALID = ('unknown', 'xref', 'ref calc', 'ref-calc', 'ref-calcx',
            'delta-', 'delta-amplitudes', 'fd-opt', 'fd-optimization',
            '', 'ref:search', 'search:superpos', 'super:pos',
            # Only ASCII digits are section numbers
            '1_1', '0_3', '+1', '-1', ' 1', '1 ', '\u0663', '\uff13')


@parametrize(alias=_INVALID)
def test_invalid_alias(alias):
    """Check that an unknown section name is not accepted."""
    with pytest.raises(ValueError, match='is not a valid CalcSection'):
        Section(alias)


_CHAIN_RANGES = {
    '0-3': (0, 1, 2, 3),
    'init-search': (0, 1, 2, 3),
    'init:search': (0, 1, 2, 3),
    '1-3': (1, 2, 3),
    '1:3': (1, 2, 3),
    'ref-search': (1, 2, 3),
    'ref:search': (1, 2, 3),
    '1-search': (1, 2, 3),
    '1:search': (1, 2, 3),
    'init-ref': (0, 1),
    'delta-search': (2, 3),
    '0-2': (0, 1, 2),
    '3-31': (3, 31),
    'search-sup': (3, 31),
    'search:superpos': (3, 31),
    'ref-superposition': (1, 2, 3, 31),
    'init:superpos': (0, 1, 2, 3, 31),
    'Ref-Search': (1, 2, 3),
    '2-2': (2,),
    '0-11': (0, 1, 11),
    '1-11': (1, 11),
    'ref-rfac': (1, 11),
    'init:r_factor': (0, 1, 11),
    '3-12': (3, 31, 12),
    'search-rfac_super': (3, 31, 12),
    '2-12': (2, 3, 31, 12),
    'superpos:12': (31, 12),
    '0-12': (0, 1, 2, 3, 31, 12),
    '1-12': (1, 2, 3, 31, 12),
    'ref-rfac_super': (1, 2, 3, 31, 12),
    'ref:rfac_super': (1, 2, 3, 31, 12),
    '01-03': (1, 2, 3),
    '0-rfac_sup': (0, 1, 2, 3, 31, 12),
    'search:rfactor_sup': (3, 31, 12),
    # Repeated separators count as one
    '1--3': (1, 2, 3),
    '1----3': (1, 2, 3),
    '1::3': (1, 2, 3),
    'ref--search': (1, 2, 3),
    }


@parametrize('string_,expect', _CHAIN_RANGES.items(), ids=_CHAIN_RANGES)
def test_range_of_sections(string_, expect):
    """Check that a range of sections is the expected sequence."""
    assert Section.sequence_from_string(string_) == tuple(
        Section(value) for value in expect
        )


_INVALID_RANGE_ENDS = (
    # Side sections
    '1-6', '2-err', 'ref-opt', 'ref:opt', '4-5', '1-5', '2-4', '5-31',
    'dom-err', 'fd-opt', 'fd-optimization',
    # R-factor sections as start or after another section
    '11-12', '11-3', '12-31', 'rfac-search', '2-11', 'delta-rfac',
    '3-11', '4-12', '12-12',
    )


@parametrize(string_=_INVALID_RANGE_ENDS)
def test_invalid_range_ends(string_):
    """Check that a range reaching a side section is refused."""
    with pytest.raises(ValueError,
                       match=r'List other sections .*separated by spaces'):
        Section.sequence_from_string(string_)


def test_invalid_range_ends_message():
    """Check the whole message for a range reaching a side section."""
    expect = (
        "CalcSection: Invalid range '1-5'. A range contains only the "
        'sections 0, 1, 2, 3, and 31, in this order, and may end with '
        '11 (if it starts at 0 or 1) or 12. List other sections (e.g., '
        '4, 5, and 6) separated by spaces.'
        )
    with pytest.raises(ValueError, match='Invalid range') as exc_info:
        Section.sequence_from_string('1-5')
    assert str(exc_info.value) == expect


@parametrize(string_=('3-1', 'superpos-search', 'search:ref', '31-0',
                      'delta-init'))
def test_reversed_range(string_):
    """Check that a range in the wrong order is refused."""
    with pytest.raises(ValueError, match='is reversed'):
        Section.sequence_from_string(string_)


_HYPHEN_HINTS = {
    'ref-calc': "Use 'ref_calc': names contain no hyphen",
    'delta-amplitudes': "Use 'delta_amplitudes': names contain no hyphen",
    'fd-opt': "Use 'fd_opt': names contain no hyphen",
    'fd-optimization': "Use 'fd_optimization': names contain no hyphen",
    'ref-calc:search': "Use 'ref_calc:search': names contain no hyphen",
    'ref-calc:r-fac': "Use 'ref_calc:r_fac': names contain no hyphen",
    'ref-calc::search': "Use 'ref_calc::search': names contain no hyphen",
    'r-fac': "Use 'r_fac': names contain no hyphen",
    'rfac-super': "Use 'rfac_super': names contain no hyphen",
    'rfactor-refcalc': "Use 'rfactor_refcalc': names contain no hyphen",
    }


@parametrize('string_,hint', _HYPHEN_HINTS.items(), ids=_HYPHEN_HINTS)
def test_hyphen_hint(string_, hint):
    """Check that a hyphen inside a name is refused with a hint."""
    with pytest.raises(ValueError, match=hint):
        Section.sequence_from_string(string_)


_INVALID_RANGES = ('super:pos', 'fd-opt-x', 'ref:search:x', 'x:search',
                   'search:superpos:', '1:2:3', '0-1-2', '1-2:3',
                   'a:b:c', 'ref:del:search', '1-3-5', '+1-3',
                   '1-', '-1', '1 - 3', 'x-y', '1-:3', '-1-3', '1-3-',
                   '\uff10-\uff13', '\u0660:\u0663', '1_1-3', '0-0_3',
                   # Hyphen inside a name, but the underscored
                   # string is no valid range either: no hint
                   'search:fd-opt', 'search:r-fac', 'ref-calc:fd-opt',
                   # Underscoring all hyphens leaves no range
                   'ref-calc-r-fac')


@parametrize(string_=_INVALID_RANGES)
def test_invalid_range(string_):
    """Check that a string that is no section or range is refused."""
    with pytest.raises(ValueError, match='CalcSection') as exc_info:
        Section.sequence_from_string(string_)
    assert 'Use ' not in str(exc_info.value)
