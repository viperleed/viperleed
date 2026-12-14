"""Tests for module known_parameters of viperleed.calc.files.parameters."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-10-15'
__license__ = 'GPLv3+'

import logging

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.files.parameters import errors
from viperleed.calc.files.parameters.known_parameters import KNOWN_PARAMS
from viperleed.calc.files.parameters.known_parameters import _DEPRECATED
from viperleed.calc.files.parameters.known_parameters import _PARAM_ALIAS
from viperleed.calc.files.parameters.known_parameters import did_you_mean
from viperleed.calc.files.parameters.known_parameters import from_alias
from viperleed.calc.files.parameters.known_parameters import is_removed
from viperleed.calc.files.parameters.known_parameters import raise_if_removed
from viperleed.calc.files.parameters.known_parameters import warn_if_deprecated


class TestFromAlias:
    """Collection of tests for the from_alias function."""
    _known = {        # (arg_to_from_alias, result)
        'correct_name': ('LOG_LEVEL', 'LOG_LEVEL'),
        'no_underscore': ('symmetryeps', 'SYMMETRY_EPS'),
        'alias': ('ivplot', 'PLOT_IV'),
        'lowercase': ('tl_version', 'TL_VERSION'),
        'mix_case': ('SymmetryFix', 'SYMMETRY_FIX'),
        }

    @parametrize('alias,expected', _known.values(), ids=_known)
    def test_known(self, alias, expected):
        """Check correct return value for known parameters."""
        param = from_alias(alias)
        assert param == expected

    _invalid = {
        'unknown': ('unknown_parameter', errors.ParameterNotRecognizedError),
        'empty': ('', errors.ParameterNotRecognizedError),
        'spaces': ('   ', errors.ParameterNotRecognizedError),
        'non-string': (123, TypeError),
        }

    @parametrize('invalid_arg,exc', _invalid.values(), ids=_invalid)
    def test_unknown(self, invalid_arg, exc):
        """Check complaints for unknown parameters."""
        with pytest.raises(exc):
            from_alias(invalid_arg)

    def test_two_aliases(self):
        """Check that two aliases of the same parameter match."""
        param1 = from_alias('fdoptimize')
        param2 = from_alias('fdoptimization')
        assert param1 == param2 == 'OPTIMIZE'


class TestDidYouMean:
    """Collection of tests for function did_you_mean."""

    def test_known_params(self, subtests):
        """Check that the close match of known parameters is itself."""
        for known_param in KNOWN_PARAMS:
            with subtests.test(known_param):
                assert did_you_mean(known_param) == known_param

    def test_aliases(self, subtests):
        """Check that the close match of an alias is the known parameter."""
        for alias, known_param in _PARAM_ALIAS.items():
            with subtests.test(alias):
                assert did_you_mean(alias) == known_param

    valid = {
        'sotp': 'STOP',
        'bulkliek': 'BULK_LIKE_BELOW',
        'bluk_bellow': 'BULK_LIKE_BELOW',
        'cmprssn': 'ZIP_COMPRESSION_LEVEL',
        'plt': 'PLOT_IV',
        'T_deb': 'T_DEBYE',
        'Tensot': 'TENSOR_OUTPUT',
        'level': 'LOG_LEVEL',
        'vers': 'TL_VERSION',
        }
    invalid = ('zip', 'zi', 'suprel', 'super', 'asdf', 'unknown_param')

    @parametrize('typo,known', valid.items(), ids=valid)
    def test_close_typos(self, typo, known):
        """Check correct identification of a parameter from a typo."""
        assert did_you_mean(typo) == known

    @parametrize(typo=invalid)
    def test_far_typos(self, typo):
        """Ensure far typos raise exceptions."""
        with pytest.raises(errors.ParameterNotRecognizedError):
            did_you_mean(typo)

    def test_type_error(self):
        """Check complaints when passing a non-string."""
        with pytest.raises(TypeError):
            did_you_mean(5)


@fixture(name='mock_deprecated')
def fixture_mock_deprecated(mocker):
    """Replace the known deprecated parameters with fake ones."""
    mocker.patch.dict(
        _DEPRECATED,
        {
            'fakedeprecated': ('0.11.0', None),
            'fakeremoved': ('0.11.0', '0.15.0'),
            },
        clear=True,
        )


@pytest.mark.usefixtures('mock_deprecated')
class TestDeprecated:
    """Collection of tests for the reporting of parameter deprecation."""

    not_deprecated = {  # parameter, current version
        'param': ('FORTRAN_COMP', '0.10.0'),
        'will be deprecated': ('FakeDeprecated', '0.10.0'),
        'unknown': ('invalid_param', '0.11.0'),
        'removed': ('FAKE_REMOVED', '0.15.0'),
        }

    @parametrize('param,version', not_deprecated.values(), ids=not_deprecated)
    def test_not_deprecated(self, param, version, caplog):
        """Check a non-deprecated parameter."""
        with caplog.at_level(logging.WARNING):
            is_deprecated = warn_if_deprecated(param, version)
        assert not is_deprecated
        assert 'deprecated' not in caplog.text

    deprecated = {  # parameter, current version
        'current': ('FAKE_DEPRECATED', '0.11.0'),
        'was deprecated': ('FAKEdeprecated', '1.0.0'),
        'not yet removed': ('FAKE_REMOVED', '0.14.2'),
        }

    @parametrize('param,version', deprecated.values(), ids=deprecated)
    def test_deprecated(self, param, version, caplog):
        """Check a deprecated parameter."""
        with caplog.at_level(logging.WARNING):
            is_deprecated = warn_if_deprecated(param, version)
        assert is_deprecated
        assert all(s in caplog.text for s in ('deprecated', param, version))

    @parametrize('param,version', deprecated.values(), ids=deprecated)
    def test_deprecated_does_not_raise(self, param, version):
        """Check that a still-deprecated parameter does not raise."""
        assert not is_removed(param, version)
        raise_if_removed(param, version)

    @pytest.mark.skip(reason='No parameter has been revived yet')
    def test_revived(self, caplog):
        """Check that a revived PARAMETER is not deprecarted."""
        self.test_not_deprecated('FAKE_REMOVED', '2.3.0', caplog)


@pytest.mark.usefixtures('mock_deprecated')
class TestRemoved:
    """Collection of tests for parameters that were removed."""

    removed = {  # parameter, current version
        'current': ('FAKE_REMOVED', '0.15.0'),
        'alias': ('fakeRemoved', '0.15.0'),
        'later': ('FAKE_REMOVED', '1.0.0'),
        }

    @parametrize('param,version', removed.values(), ids=removed)
    def test_is_removed(self, param, version):
        """Check that a removed parameter is recognized as such."""
        assert is_removed(param, version)

    @parametrize('param,version', removed.values(), ids=removed)
    def test_raises(self, param, version):
        """Check complaints about a removed parameter."""
        with pytest.raises(errors.ParameterRemovedError) as exc:
            raise_if_removed(param, version)
        assert exc.match(f'{param}.*removed.*0.15.0')

    @parametrize(param=('FAKE_DEPRECATED', 'FORTRAN_COMP', 'invalid_param'))
    def test_not_removed(self, param):
        """Check that other parameters are not flagged as removed."""
        assert not is_removed(param, '1.0.0')
        raise_if_removed(param, '1.0.0')


def test_parabola_fit_removed():
    """Check that PARABOLA_FIT is flagged as removed."""
    assert is_removed('PARABOLA_FIT', '0.15.0')
    assert not is_removed('PARABOLA_FIT', '0.14.2')
