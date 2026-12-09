"""Tests for module iodeltas of viperleed.calc.files."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-07-08'
__license__ = 'GPLv3+'

from pathlib import Path
import zipfile

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.files.iodeltas import _fetch_auxbeams
from viperleed.calc.files.iodeltas import _read_header_integers
from viperleed.calc.files.iodeltas import _read_file_with_newline
from viperleed.calc.files.iodeltas import checkDelta
from viperleed.calc.files.iodeltas import collect_static_input_files
from viperleed.calc.files.iodeltas import read_delta_energy_range
from viperleed.calc.files.iodeltas import write_delta_input_file
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.version import Version

from ...helpers import TEST_DATA
from ...helpers import write_delta_stub


_AG100_DELTAS = TEST_DATA / 'Ag(100)' / 'search' / 'Deltas' / 'Deltas_z.zip'
_MODULE = 'viperleed.calc.files.iodeltas'


@fixture(name='rpars')
def fixture_rpars(mocker):
    """Return a fake Rparams."""
    return mocker.MagicMock()


class TestCheckDelta:
    """Tests for the checkDelta function."""

    @parametrize('header,current',
                 (('  8 12  5\n', '1.7.0'),
                  ('    8   12    5\n', '1.6.0')),
                 ids=('3I3 read as 3I5', '3I5 read as 3I3'))
    def test_header_from_other_version(self, header, current, rpars,
                                       tmp_path, mocker, caplog):
        """Check that another TensErLEED header format is no match."""
        rpars.TL_VERSION = Version(current)
        delta = tmp_path/'DEL_1_Ag'
        delta.write_text(f'title\n{header}', encoding='utf-8')
        atom = mocker.MagicMock()
        result = checkDelta(str(delta), atom, 'vac', rpars)
        assert not result
        assert 'DEL_1_Ag' in caplog.text


class TestCollectStaticInputFiles:
    """Tests for function collect_static_input_files."""

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details of the deltas function with mocks."""
        return {
            'delta_basic': mocker.patch(f'{_MODULE}.generateDeltaBasic'),
            'fetch_aux': mocker.patch(f'{_MODULE}._fetch_auxbeams'),
            'read': mocker.patch(f'{_MODULE}._read_file_with_newline'),
            }

    def test_implementation(self, mocks, mocker):
        """Check delegation to helper functions."""
        _, mock_rpars = mock_args = mocker.MagicMock(), mocker.MagicMock()
        result = collect_static_input_files(*mock_args)
        mocks['delta_basic'].assert_called_once_with(*mock_args)
        mocks['fetch_aux'].assert_called_once_with(mock_rpars)
        read_calls = [
            mocker.call(mocks['fetch_aux'].return_value),
            mocker.call('PHASESHIFTS'),
            ]
        assert mocks['read'].mock_calls == read_calls
        expect = (
            mocks['delta_basic'].return_value,
            mocks['read'].return_value,
            mocks['read'].return_value,
            )
        assert result == expect

    @parametrize(exc=(BaseException, Exception))
    def test_propagate_exceptions(self, exc, mocks):
        """Check that no exceptions are caught."""
        for mock in mocks.values():
            mock.side_effect = exc
            with pytest.raises(exc):
                collect_static_input_files('mock_slab', 'mock_rpars')


class TestFetchAuxbeams:
    """Tests for the _fetch_auxbeams helper."""

    @fixture(name='mocks')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details of the deltas function with mocks."""
        return {
            'is_file': mocker.patch('pathlib.Path.is_file', return_value=True),
            'copy': mocker.patch('shutil.copy2'),
            'writeAUXBEAMS': mocker.patch(
                'viperleed.calc.files.beams.writeAUXBEAMS',
                ),
            }

    @fixture(name='call')
    # pylint: disable-next=unused-argument  # Cannot .mark fixtures
    def fixture_call(self, rpars, mocks):
        """Call _fetch_auxbeams and check the return value."""
        def _call():
            result = _fetch_auxbeams(rpars)
            assert result == Path('AUXBEAMS')
        return _call

    def test_exists(self, call, mocks):
        """Check that nothing happens if AUXBEAMS is present in CWD."""
        call()
        not_called = (
            'copy',
            'writeAUXBEAMS',
            )
        for mock_name in not_called:
            mocks[mock_name].assert_not_called()

    def test_fetch_from_supp(self, call, rpars, mocks):
        """Check pulling AUXBEAMS from SUPP."""
        mocks['is_file'].return_value = False
        call()
        mocks['copy'].assert_called_once()
        # writeAUXBEAMS is called because is_file()
        # returns False twice for Path('AUXBEAMS')
        mocks['writeAUXBEAMS'].assert_called_once_with(ivbeams=rpars.ivbeams,
                                                       beamlist=rpars.beamlist)

    def test_fetch_from_supp_fails(self, call, rpars, mocks, caplog):
        """Check failing to copy AUXBEAMS from SUPP causes log warnings."""
        mocks['copy'].side_effect = OSError
        self.test_fetch_from_supp(call, rpars, mocks)
        expect_log = 'Failed to copy AUXBEAMS from SUPP'
        assert expect_log in caplog.text

    def test_not_found(self, call, rpars, mocks):
        """Check behavior when AUXBEAMS is not present in CWD or SUPP."""
        mocks['copy'].side_effect = FileNotFoundError
        self.test_fetch_from_supp(call, rpars, mocks)

    def test_write_anew_fails(self, call, rpars, mocks):
        """Check that failures in writeAUXBEAMS are propagated."""
        mocks['writeAUXBEAMS'].side_effect = Exception('writeAUXBEAMS failed')
        with pytest.raises(Exception, match='writeAUXBEAMS failed'):
            self.test_fetch_from_supp(call, rpars, mocks)


class TestReadFileWithNewline:
    """Tests for the _read_file_with_newline helper."""

    def test_cant_read_file(self, mocker, caplog):
        """Check that failures to read a necessary file are propagated."""
        mocker.patch('pathlib.Path.read_text', side_effect=OSError)
        file = 'read_fails'
        with pytest.raises(OSError):
            _read_file_with_newline(file)
        expect_log = f'Could not read {file} for delta'
        assert expect_log in caplog.text

    def test_file_has_newline(self, mocker):
        """Check that deltas reads existing static input files."""
        with_newline = 'contents\n'
        mocker.patch('pathlib.Path.read_text', return_value=with_newline)
        result = _read_file_with_newline('file')
        assert result == with_newline

    def test_file_no_newline(self, mocker):
        """Check that static input files always end with a newline."""
        no_newline = '''
Missing
newline
at the end'''
        mocker.patch('pathlib.Path.read_text', return_value=no_newline)
        result = _read_file_with_newline('file')
        expect = no_newline + '\n'
        assert result == expect


class TestWriteDeltaInputFile:
    """Tests for the write_delta_input_file function."""

    @fixture(name='mock_tasks')
    def fixture_mock_tasks(self, mocker):
        """Return fake compile and run tasks."""
        compile_tasks = (
            mocker.MagicMock(param='param 1. Has one runtaks'),
            mocker.MagicMock(param='param 2. Has multiple runtasks'),
            mocker.MagicMock(param='param 3. Has no runtasks'),
            )
        run_tasks = (
            mocker.MagicMock(comptask=compile_tasks[0],
                             deltaname='DEL_runtask_1',
                             din_short='comp 1, short 1'),
            mocker.MagicMock(comptask=compile_tasks[1],
                             deltaname='DEL_runtask_2',
                             din_short='comp 2, short 1'),
            mocker.MagicMock(comptask=compile_tasks[1],
                             deltaname='DEL_runtask_3',
                             din_short='comp 2, short 2'),
            )
        return compile_tasks, run_tasks

    def test_success(self, tmp_path, mock_tasks):
        """Check the successful writing of a delta-input file."""
        with execute_in_dir(tmp_path):
            write_delta_input_file(*mock_tasks)
        contents = (tmp_path/'delta-input').read_text(encoding='utf-8')
        expect_contents = '''\
# ABOUT THIS FILE:
# Input for the delta-calculations is collected here. The blocks of data are
# new 'PARAM' files, which are used to recompile the fortran code, and input
# for generation of specific DELTA files. Lines starting with '#' are comments
# on the function of the next block of data.
# In the DELTA file blocks, [AUXBEAMS] and [PHASESHIFTS] denote where the
# entire contents of the AUXBEAMS and PHASESHIFTS files should be inserted.

#### NEW 'PARAM' FILE: ####

param 1. Has one runtaks

#### INPUT for new DELTA file DEL_runtask_1: ####

comp 1, short 1

#### NEW 'PARAM' FILE: ####

param 2. Has multiple runtasks

#### INPUT for new DELTA file DEL_runtask_2: ####

comp 2, short 1

#### INPUT for new DELTA file DEL_runtask_3: ####

comp 2, short 2

#### NEW 'PARAM' FILE: ####

param 3. Has no runtasks
'''
        assert contents == expect_contents

    def test_write_fails(self, mock_tasks, mocker, caplog):
        """Check that failure to write the input file is tolerated."""
        input_file_name = 'delta-input'
        mocker.patch('pathlib.Path.write_text', side_effect=OSError)
        write_delta_input_file(*mock_tasks)
        expect_log = f'Failed to write file {input_file_name!r}'
        assert expect_log in caplog.text


class TestReadDeltaEnergyRange:
    """Tests for function read_delta_energy_range."""

    @parametrize(old_format=(False, True), ids=('v1.7+', 'v1.6'))
    def test_energy_range(self, old_format, tmp_path):
        """Check the energies are those of the energy headers."""
        file = tmp_path / 'DEL_1_Ag_1'
        write_delta_stub(file, (27.2114, 54.4228, 81.6342),
                         old_format=old_format)
        e_min, e_max = read_delta_energy_range(file)
        assert e_min == pytest.approx(27.2114, abs=1e-3)
        assert e_max == pytest.approx(81.6342, abs=1e-3)

    @parametrize(e_min=(50, 200, 300))
    def test_energy_range_v16(self, e_min, tmp_path):
        """Check energies of TensErLEED v1.6, which rounds Hartree."""
        file = tmp_path / 'DEL_1_Ag_1'
        write_delta_stub(file, (e_min, 350), old_format=True)
        e_min_read, e_max_read = read_delta_energy_range(file)
        assert e_min_read == pytest.approx(e_min, abs=1e-3)
        assert e_max_read == pytest.approx(350, abs=1e-3)

    @parametrize('line,expect', (('    9  100   18', (9, 100, 18)),
                                 ('  9100 18', (9, 100, 18))))
    def test_header_integers(self, line, expect):
        """Check reading of the beam, atom, and step counts."""
        assert tuple(_read_header_integers(line)) == expect

    def test_real_file(self, tmp_path):
        """Check the energy range of a delta file from Ag(100)."""
        with zipfile.ZipFile(_AG100_DELTAS) as archive:
            file = Path(archive.extract('DEL_1_Ag_1', tmp_path))
        e_min, e_max = read_delta_energy_range(file)
        assert e_min == pytest.approx(50, abs=1e-3)
        assert e_max == pytest.approx(350, abs=1e-3)

    def test_no_energies(self, tmp_path):
        """Check complaints when there is no energy block."""
        file = tmp_path / 'DEL_1_Ag_1'
        file.write_text('0.0000000E+000.0000000E+00\n', encoding='utf-8')
        with pytest.raises(ValueError, match='No energies'):
            read_delta_energy_range(file)
