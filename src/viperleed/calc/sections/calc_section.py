"""Module calc_section of viperleed.calc.sections.

Defines an enumeration of calculation sections.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    'Alexandra Mia Imre (@alexmiame)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-01-23'
__license__ = 'GPLv3+'

from enum import Enum
from itertools import chain
import re

from viperleed.calc.lib.string_utils import RANGE_SEPARATORS
from viperleed.calc.lib.string_utils import harvard_commas
from viperleed.calc.lib.string_utils import split_string_range


# Regular expressions for the aliases of each section. They are
# matched against the whole lower-case string first, then against its
# beginning. White space is not allowed, as it separates items in RUN.
# Names never contain hyphens or colons, which separate the ends of
# a range. Longer alternatives come first, so that matching the
# beginning of a string finds the longest alias.
_ALIAS_PATTERNS = {
    'INITIALIZATION': r'init(iali[sz](e|ation))?|ini',
    'REFCALC': r'(ref(erence)?|fd|full_?dynamic)(_?calc(ulation)?)?',
    'RFACTOR_REFCALC': r'r_?fac(tor)?',
    'RFACTOR_SUPERPOS': r'r_?fac(tor)?_?sup(er(pos)?)?',
    'DELTAS': r'deltas?(_?(calc(ulation)?|amplitudes?))?|del',
    'SEARCH': r'(struct(ure)?_?)?search',
    'SUPERPOS': r'sup(er(pos)?)?',
    'DOMAINS': r'domains?(_?calc(ulation)?)?|dom',
    'ERRORCALC': r'err(ors?)?(_?calc(ulation)?)?',
    'FD_OPTIMIZATION': (r'opt(imi[sz](e|ation))?'
                        r'|(fd|full_?dynamic)_?opt(imi[sz](e|ation))?'),
    }
_ALIASES = {name: re.compile(pattern)
            for name, pattern in _ALIAS_PATTERNS.items()}
_PREFIX_NAME = re.compile(r'\w+')
# Section numbers: only ASCII digits, no sign, white space or
# underscores, unlike what int() accepts.
_DIGITS = re.compile(r'[0-9]+')
_OR = 'or'
# A run of range separators counts as one, as in split_string_range
_ANY_SEPARATOR = '|'.join(re.escape(separator)
                          for separator in RANGE_SEPARATORS)
_RANGE_SEPARATOR = re.compile(f'(?:{_ANY_SEPARATOR})+')
# Values of the main chain of sections, the only ones a range walks
# through, in this order.
_RANGE_CHAIN = (0, 1, 2, 3, 31)
# R-factor sections that may end a range, and the sections of the
# main chain that such a range may start from. The last start is the
# chain section that the R-factor end follows.
_RFACTOR_RANGE_STARTS = {11: (0, 1), 12: _RANGE_CHAIN}
_RFACTOR_AFTER = {rfactor: starts[-1]
                  for rfactor, starts in _RFACTOR_RANGE_STARTS.items()}


class CalcSection(Enum):
    """An enumeration of calculation sections."""
    INITIALIZATION = 0
    REFCALC = 1
    RFACTOR_REFCALC = 11
    RFACTOR_SUPERPOS = 12
    DELTAS = 2
    SEARCH = 3
    SUPERPOS = 31
    DOMAINS = 4
    ERRORCALC = 5
    FD_OPTIMIZATION = 6

    def __lt__(self, other):  # Not sure if we need to implement the others too
        """Return whether self comes before other."""
        try:
            other = self.__class__(other)
        except ValueError:
            return NotImplemented
        return _SECTION_ORDERING[self] < _SECTION_ORDERING[other]

    @classmethod
    def _missing_(cls, value):  # Used only with __call__ in EnumMeta!
        """Attempt returning an element from its aliases."""
        if not isinstance(value, str):
            return None
        value = value.lower()
        # See if value is a section number
        if _DIGITS.fullmatch(value):
            return cls(int(value))

        # Try with the capitalized version of the string
        try:
            return cls[value.upper()]
        except KeyError:
            pass

        # Try with the aliases instead
        for name, alias in _ALIASES.items():
            if alias.fullmatch(value):
                return cls[name]
        return cls._from_alias_prefix(value)

    @property
    def history_tag(self):
        """Return an identifier suitable for history records."""
        _history_sections = (CalcSection.REFCALC,
                             CalcSection.DELTAS,
                             CalcSection.SEARCH)
        return self.name[0] if self in _history_sections else ''

    @property
    def long_name(self):
        """Return a descriptive name for self."""
        return _LONG_NAMES[self]

    @classmethod
    def sequence_from_string(cls, string_):
        """Return a tuple of sections from a string.

        Parameters
        ----------
        string_ : str
            A single section (e.g., 'ref' or '1'), or a range of
            sections 'start-stop' or 'start:stop', whose ends are
            section numbers or names (e.g., '1-3', 'ref-search',
            '1:search'). Both ends are on the main chain 0, 1, 2, 3,
            31 (initialization, reference calculation, delta
            amplitudes, search, superpos), `stop` not before `start`.
            The R-factor section 12 may also be `stop`, and so may 11
            if the range starts at 0 or 1.

        Returns
        -------
        tuple of CalcSection
            The sections in `string_`. A range contains the sections
            of the main chain from its start to its stop, in this
            order, followed by the R-factor section if that is its
            stop (e.g., '0-11' gives 0, 1, 11; '3-12' gives 3, 31, 12;
            '0-12' gives 0, 1, 2, 3, 31, 12).

        Raises
        ------
        ValueError
            If `string_` is neither a section nor a range of two
            sections, if one of the ends of a range is not a section,
            if it is a section that is not allowed as such an end
            (e.g., '1-5', '2-11', '12-31'), or if the range is
            reversed (e.g., '3-1').
        """
        # See if string is a single section
        try:
            return (cls(string_),)
        except ValueError:
            pass

        # May be a range
        first, last = cls._range_ends(string_)
        chain_last = _RFACTOR_AFTER.get(last, last)
        if (first not in _RANGE_CHAIN
                or chain_last not in _RANGE_CHAIN
                or (last in _RFACTOR_RANGE_STARTS
                    and first not in _RFACTOR_RANGE_STARTS[last])):
            raise ValueError(cls._range_ends_message(string_)
                             + cls._hyphen_hint(string_))
        first_at = _RANGE_CHAIN.index(first)
        last_at = _RANGE_CHAIN.index(chain_last)
        if first_at > last_at:
            raise ValueError(
                f'{cls.__name__}: Range {string_!r} is reversed. The '
                'sections of a range follow the order '
                f'{harvard_commas(*_RANGE_CHAIN)}.'
                )
        values = _RANGE_CHAIN[first_at:last_at+1]
        if last != chain_last:
            values += (last,)
        return tuple(cls(v) for v in values)

    @classmethod
    def _from_alias_prefix(cls, value):
        """Return the section of the longest alias that starts `value`.

        This keeps names like 'superposition' working, which earlier
        versions accepted as they start with an alias. Only names made
        of letters, digits and underscores are accepted here: hyphens,
        colons and white space separate ranges and items in RUN.
        """
        if not _PREFIX_NAME.fullmatch(value):
            return None
        longest, best_name = 0, None
        for name, alias in _ALIASES.items():
            match = alias.match(value)
            if match and match.end() > longest:
                longest, best_name = match.end(), name
        return cls[best_name] if best_name else None

    @classmethod
    def _hyphen_hint(cls, string_):
        """Return a suggestion for a `string_` with misplaced hyphens.

        A hyphen inside a name (e.g., 'fd-opt') suggests the spelling
        with an underscore, if that is valid. Other strings get no hint.
        Every hyphen is tried as part of a name, also one that might
        separate a range: the hint needs the other range separators to
        split the underscored string into valid names.
        """
        underscored = string_.replace('-', '_')
        if underscored == string_:  # No hyphen
            return ''
        if not all(cls._is_exact_name(part)
                   for part in _RANGE_SEPARATOR.split(underscored)):
            return ''
        try:
            cls.sequence_from_string(underscored)
        except ValueError:
            return ''
        return f' Use {underscored!r}: names contain no hyphen.'

    @classmethod
    def _is_exact_name(cls, string_):
        """Return whether `string_` is a whole section name or value."""
        if _DIGITS.fullmatch(string_):
            return int(string_) in {section.value for section in cls}
        lower = string_.lower()
        return (string_.upper() in cls.__members__
                or any(alias.fullmatch(lower) for alias in _ALIASES.values()))

    @classmethod
    def _range_ends(cls, string_):
        """Return the section values at the ends of range `string_`."""
        try:
            start, stop = split_string_range(string_)
        except ValueError:
            raise ValueError(
                f'{cls.__name__}: {string_!r} is neither a valid '
                'section nor a valid range of sections.'
                + cls._hyphen_hint(string_)
                ) from None
        try:
            return cls(start).value, cls(stop).value
        except ValueError:
            raise ValueError(
                f'{cls.__name__}: Could not interpret one of '
                f'{start!r} and/or {stop!r} as a valid section.'
                + cls._hyphen_hint(string_)
                ) from None

    @classmethod
    def _range_ends_message(cls, string_):
        """Return the error message for bad ends of range `string_`."""
        rfactor_ends = []
        for rfactor, starts in _RFACTOR_RANGE_STARTS.items():
            if starts == _RANGE_CHAIN:
                rfactor_ends.append(rfactor)
                continue
            any_start = harvard_commas(*starts, sep=_OR)
            rfactor_ends.append(f'{rfactor} (if it starts at {any_start})')
        side_sections = [section.value for section in cls
                         if section.value not in _RANGE_CHAIN
                         and section.value not in _RFACTOR_RANGE_STARTS]
        return (
            f'{cls.__name__}: Invalid range {string_!r}. A range '
            f'contains only the sections {harvard_commas(*_RANGE_CHAIN)}, '
            'in this order, and may end with '
            f'{harvard_commas(*rfactor_ends, sep=_OR)}. List '
            f'other sections (e.g., {harvard_commas(*side_sections)}) '
            'separated by spaces.'
            )


_LONG_NAMES = {
    CalcSection.INITIALIZATION: 'INITIALIZATION',
    CalcSection.REFCALC: 'REFERENCE CALCULATION',
    CalcSection.DELTAS: 'DELTA-AMPLITUDES',
    CalcSection.SEARCH: 'SEARCH',
    CalcSection.RFACTOR_REFCALC: 'R-FACTOR CALCULATION',
    CalcSection.RFACTOR_SUPERPOS: 'R-FACTOR CALCULATION',
    CalcSection.SUPERPOS: 'SUPERPOS',
    CalcSection.ERRORCALC: 'ERROR CALCULATION',
    CalcSection.FD_OPTIMIZATION: 'FULL-DYNAMIC OPTIMIZATION',
    }


_SECTION_ORDERING = {  # Default order of execution
    v: i
    for i, v in enumerate((
        CalcSection.INITIALIZATION,
        CalcSection.REFCALC,
        CalcSection.FD_OPTIMIZATION,
        CalcSection.RFACTOR_REFCALC,
        CalcSection.DELTAS,
        CalcSection.SEARCH,
        CalcSection.SUPERPOS,
        CalcSection.RFACTOR_SUPERPOS,
        CalcSection.DOMAINS,
        CalcSection.ERRORCALC
        ))
    }


_REQUIRED_FILES = {  # Required input files per section
    CalcSection.INITIALIZATION: (
        'IVBEAMS',
        'PARAMETERS',
        'POSCAR',
        'VIBROCC',
        ),
    CalcSection.REFCALC: (
        'BEAMLIST',
        'IVBEAMS',
        'PARAMETERS',
        'PHASESHIFTS',
        'POSCAR',
        'VIBROCC',
        ),
    CalcSection.DELTAS: (
        'BEAMLIST',
        'DISPLACEMENTS',
        'IVBEAMS',
        'PARAMETERS',
        'PHASESHIFTS',
        'POSCAR',
        'VIBROCC',
        ),
    CalcSection.SEARCH: (
        'BEAMLIST',
        'DISPLACEMENTS',
        'EXPBEAMS',
        'IVBEAMS',
        'PARAMETERS',
        'PHASESHIFTS',
        'POSCAR',
        'VIBROCC',
        ),
    CalcSection.RFACTOR_REFCALC: (
        'BEAMLIST',
        'EXPBEAMS',
        'IVBEAMS',
        'PARAMETERS',
        ),
    CalcSection.RFACTOR_SUPERPOS: (
        'BEAMLIST',
        'PARAMETERS',
        'IVBEAMS',
        'EXPBEAMS',
        ),
    CalcSection.SUPERPOS: (
        'BEAMLIST',
        'DISPLACEMENTS',
        'IVBEAMS',
        'PARAMETERS',
        'POSCAR',
        'VIBROCC',
        ),
    CalcSection.ERRORCALC: (
        'BEAMLIST',
        'DISPLACEMENTS',
        'EXPBEAMS',
        'IVBEAMS',
        'PARAMETERS',
        'PHASESHIFTS',
        'POSCAR',
        'VIBROCC',
        ),
    CalcSection.FD_OPTIMIZATION: (
        'BEAMLIST',
        'EXPBEAMS',
        'IVBEAMS',
        'PARAMETERS',
        'PHASESHIFTS',
        'POSCAR',
        'VIBROCC',
        ),
    }

# set of all input files
ALL_INPUT_FILES = set(chain.from_iterable(_REQUIRED_FILES.values()))

# allowed names for the file containing the experimental beams
# files will be used in precedence from left to right
EXPBEAMS_NAMES = ('EXPBEAMS.csv', 'EXPBEAMS')
ALL_INPUT_FILES.update(set(EXPBEAMS_NAMES))
