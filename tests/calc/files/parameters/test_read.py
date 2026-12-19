"""Tests for modules read/reader of viperleed.calc.files.parameters."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-10-17'
__license__ = 'GPLv3+'

import logging
import sys

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize
from pytest_cases import parametrize_with_cases

from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.files.parameters.errors import ParameterHasNoValueError
from viperleed.calc.files.parameters.errors import ParameterNotRecognizedError
from viperleed.calc.files.parameters.errors import ParameterRemovedError
from viperleed.calc.files.parameters.interpret import interpret
from viperleed.calc.files.parameters.read import read, update
from viperleed.calc.files.parameters.reader import ParametersReader
from viperleed.calc.files.parameters.reader import RawLineParametersReader
from viperleed.calc.files.parameters.utils import Assignment
from viperleed.plugins import api as plugins_api

from ....helpers import duplicate_all
from ....helpers import exclude_tags
from ...tags import CaseTag
from .case_parameters import CasesParametersFile


_NOT_RAISING = {'cases': CasesParametersFile,
                'filter': exclude_tags(CaseTag.RAISES)}


class TestReadSuccessful:
    """Collection of tests for successfully reading from a PARAMETERS file."""

    @parametrize_with_cases('args', **_NOT_RAISING)
    def test_reads_rpars(self, args, read_parameters):
        """Check that reading of file succeeds."""
        _, rpars = read_parameters(args)
        assert isinstance(rpars, Rparams)

    @parametrize_with_cases('args', **_NOT_RAISING)
    def test_read_not_empty(self, args, read_parameters):
        """Check that reading of file succeeds."""
        _, rpars = read_parameters(args)
        info, _ = args
        if 'PARAMETERS_empty' in info.parameters.param_path:
            pytest.skip(reason='File is empty')
        assert rpars.readParams

    @parametrize_with_cases('args', **_NOT_RAISING)
    def test_read_expected(self, args, read_parameters):
        """Check that reading of file succeeds."""
        info, _ = args
        _, rpars = read_parameters(args)
        assert set(rpars.readParams.keys()) == set(info.parameters.expected)

    def test_stop_commented_out(self, data_path, read_parameters, re_match):
        """Check that a 'STOP' is commented out when reading."""
        args = CasesParametersFile().case_stop(data_path)
        fpath, _ = read_parameters(args)
        with fpath.open('r', encoding='utf-8') as parameters_file:
            assert re_match(r'.*[\s\S]*[!%#]\s*STOP\s*! Disabled',
                            parameters_file.read())


class TestReadFailing:
    """Collection of tests for reading from an improper PARAMETERS file."""

    def test_file_not_found(self):
        """Check complaints if no PARAMETERS file is found."""
        with pytest.raises(FileNotFoundError):
            read('__not_a_PARAMETERS_file')

    def test_missing_equals_logs(self, data_path, read_parameters,
                                 caplog, re_match):
        """Check that a PARAMETERS files without an '=' causes complaints."""
        args = CasesParametersFile().case_misses_equals(data_path)
        with caplog.at_level(logging.WARNING):
            _, rpars = read_parameters(args)
        # Notice the [\s\S] to match also newlines
        assert re_match(r'.*[\s\S]*line.*without.*=.*sign.*SKIPPED',
                        caplog.text)
        assert rpars.halt >= 2

    def test_missing_value_raises(self, data_path, read_parameters):
        """Check complaints when reading an unknown parameter from file."""
        args = CasesParametersFile().case_no_value_parameter(data_path)
        with pytest.raises(ParameterHasNoValueError):
            read_parameters(args)

    def test_unknown_parameter_raises(self, data_path, read_parameters):
        """Check complaints when reading an unknown parameter from file."""
        args = CasesParametersFile().case_unknown_parameter(data_path)
        with pytest.raises(ParameterNotRecognizedError):
            read_parameters(args)

    def test_typo(self, data_path, read_parameters):
        """Check suggestions when a typo is present."""
        args = CasesParametersFile().case_typo(data_path)
        with pytest.raises(ParameterNotRecognizedError) as exc:
            read_parameters(args)
        assert exc.match(".*ENERGEIS:\n.*Did you mean 'THEO_ENERGIES'?")

    @parametrize(noisy=[True, False])
    def test_removed_parameter_raises(self, noisy, tmp_path):
        """Check complaints when reading a removed parameter."""
        fpath = tmp_path / 'PARAMETERS'
        fpath.write_text('PARABOLA_FIT = type linear\n', encoding='utf-8')
        reader = ParametersReader(fpath, noisy=noisy)
        with reader, pytest.raises(ParameterRemovedError) as exc:
            next(reader)
        assert exc.match('PARABOLA_FIT.*removed.*0.15.0')
        assert exc.value.removed_in == '0.15.0'

    def test_removed_parameter_read_raises(self, tmp_path):
        """Check that read raises for a removed parameter."""
        (tmp_path / 'PARAMETERS').write_text('parabola_fit = off\n',
                                             encoding='utf-8')
        with pytest.raises(ParameterRemovedError):
            read(tmp_path / 'PARAMETERS')

    def test_removed_parameter_skipped(self, tmp_path):
        """Check that read can ignore a removed parameter."""
        (tmp_path / 'PARAMETERS').write_text(
            'PARABOLA_FIT = type linear\nV0_IMAG = 5.0\n',
            encoding='utf-8',
            )
        rpars = read(tmp_path / 'PARAMETERS', skip_removed=True)
        assert set(rpars.readParams) == {'V0_IMAG'}


class TestReadPluginParameters:
    """Tests for reading parameters of plugins from PARAMETERS."""

    _unknown = {  # contents, match_
        'no close match': ('XYZXYZ = 1', 'not recognized. If this is a'),
        'close match': ('THEO_ENERGEIS = 1', "THEO_ENERGIES'. If this is a"),
        'plugin typo': ('FAKE_BOOOL = 1', "Did you mean 'FAKE_BOOL'"),
        }

    @fixture(name='modules')
    def fixture_modules(self, fake_plugin_parameters):
        """Register a fake plugin, and return its modules."""
        return fake_plugin_parameters()

    @fixture(name='write_parameters')
    def factory_write_parameters(self, tmp_path):
        """Return a function that writes a PARAMETERS file."""
        def _write(contents):
            work = tmp_path / 'work'
            work.mkdir()
            fpath = work / 'PARAMETERS'
            fpath.write_text(contents, encoding='utf-8')
            return fpath
        return _write

    def test_backend_not_imported(self, modules, write_parameters):
        """Check that reading imports only the parameters of plugins."""
        fpath = write_parameters('BACKEND search = fakesearch\n'
                                 'FAKE_NUMBER = 3\n'
                                 'FAKE_BOOL = T\n')
        read(fpath)
        assert modules['parameters'] in sys.modules
        assert modules['backend'] not in sys.modules

    def test_backend_not_selected_not_imported(self, modules,
                                               write_parameters):
        """Check that backends of plugins not used are not imported."""
        fpath = write_parameters('FAKE_NUMBER = 3\n')
        rpars = read(fpath)
        interpret(rpars)
        assert not rpars.backend_settings
        assert modules['parameters'] in sys.modules
        assert modules['backend'] not in sys.modules

    @pytest.mark.usefixtures('modules')
    def test_no_plugins(self, write_parameters):
        """Check that plugin parameters are unknown if disabled."""
        plugins_api.set_external_plugins_enabled(False)
        fpath = write_parameters('FAKE_BOOL = True\n')
        with pytest.raises(ParameterNotRecognizedError, match='--no-plugins'):
            read(fpath)

    @pytest.mark.usefixtures('modules')
    def test_read(self, write_parameters):
        """Check that plugin parameters are read via their aliases."""
        fpath = write_parameters('fake_switch = yes\n'
                                 'FAKE_LIST a = 1\n'
                                 'FakeList b = 2\n')
        rpars = read(fpath)
        assert rpars.readParams == {
            'FAKE_BOOL': [Assignment('yes', 'FAKE_BOOL')],
            'FAKE_LIST': [Assignment('1', 'FAKE_LIST', flags_str='a'),
                          Assignment('2', 'FAKE_LIST', flags_str='b')],
            }

    @parametrize('contents,match_', _unknown.values(), ids=_unknown)
    @pytest.mark.usefixtures('modules')
    def test_unknown(self, contents, match_, write_parameters):
        """Check the hints for unknown parameters."""
        fpath = write_parameters(contents)
        with pytest.raises(ParameterNotRecognizedError, match=match_):
            read(fpath)


class TestUpdate:
    """Collection of tests for updating from a PARAMETERS file."""

    def test_file_not_found(self):
        """Check exceptions raised when no PARAMETERS file is found."""
        with pytest.raises(FileNotFoundError):
            update(None)

    def test_nothing_updated(self, read_one_param_file):
        """Check that nothing is changed if no PARAMETERS is unchanged."""
        fpath, rpars = read_one_param_file
        before, *_ = duplicate_all(rpars.readParams)
        update(rpars, update_from=fpath.parent)
        assert rpars.readParams == before

    def test_updated_irrelevant(self, read_one_param_file):
        """Check nothing changes if a non-watched parameter is changed."""
        fpath, rpars = read_one_param_file
        before, *_ = duplicate_all(rpars.readParams)
        with fpath.open('a', encoding='utf-8') as parameters_file:
            parameters_file.write('BULK_LIKE_BELOW = 0.25\n')
        update(rpars, update_from=fpath.parent)
        assert rpars.readParams == before

    def test_updated_irrelevant_typo(self, read_one_param_file):
        """Check no complaints when a wrong parameter is written."""
        fpath, rpars = read_one_param_file
        before, *_ = duplicate_all(rpars.readParams)
        with fpath.open('a', encoding='utf-8') as parameters_file:
            parameters_file.write('SURFACE_ABOVE = 0.25\n')
        update(rpars, update_from=fpath.parent)
        assert rpars.readParams == before

    def test_updated_relevant(self, read_one_param_file):
        """Check no stopping occurs if STOP=False is written."""
        fpath, rpars = read_one_param_file
        with fpath.open('a', encoding='utf-8') as parameters_file:
            parameters_file.write('SEARCH_CONVERGENCE dgen = 2519 1.5\n')
        update(rpars, update_from=fpath.parent)
        assert rpars.searchConvInit['dgen']['dec'] == 2519
        assert rpars.SEARCH_MAX_DGEN['dec'] == 2519
        assert rpars.SEARCH_MAX_DGEN_SCALING['dec'] == 1.5

    def test_updated_stop_false(self, read_one_param_file):
        """Check no stopping occurs if STOP=False is written."""
        fpath, rpars = read_one_param_file
        with fpath.open('a', encoding='utf-8') as parameters_file:
            parameters_file.write('STOP = false\n')
        update(rpars, update_from=fpath.parent)
        assert not rpars.STOP

    def test_updated_stop_true(self, read_one_param_file):
        """Check no stopping occurs if STOP=False is written."""
        fpath, rpars = read_one_param_file
        with fpath.open('a', encoding='utf-8') as parameters_file:
            parameters_file.write('STOP\n')
        update(rpars, update_from=fpath.parent)
        assert rpars.STOP


class TestReader:
    """Collection of simple tests for ParametersReader classes."""

    @fixture(name='path_to_params', scope='session')
    def fixture_path_to_params(self, data_path):
        """Return the path to a PARAMETERS file."""
        _, fpath = CasesParametersFile().case_stop(data_path)
        return fpath

    def test_reader(self, path_to_params):
        """Check the lines returned by a ParametersReader."""
        with ParametersReader(path_to_params) as reader:
            # pylint: disable=protected-access
            assert next(reader)[1] == Assignment('1-3', 'RUN')
            assert reader._current_line == 3
            assert next(reader)[1] == Assignment('50 700 3', 'THEO_ENERGIES')
            assert reader._current_line == 4

    def test_raw_reader(self, path_to_params):
        """Check the lines returned by a RawLineParametersReader."""
        expected_lines = (
            ('', None, '! ####### GLOBAL PARAMETERS #######\n'),
            ('', None, '\n'),
            ('RUN', Assignment('1-3', 'RUN'), 'RUN = 1-3\n'),
            )
        expected_lines += ((
            'THEO_ENERGIES',
            Assignment('50 700 3', 'THEO_ENERGIES'),
            'THEO_ENERGIES =   50 700 3\n'
            ),)

        with RawLineParametersReader(path_to_params) as reader:
            # pylint: disable=protected-access
            for i, (expected, _read) in enumerate(zip(expected_lines, reader)):
                assert _read == expected
                assert reader._current_line == i + 1
