"""Tests for function search of viperleed.calc.sections.

This module contains tests for the implementation of the
search function of viperleed.calc.sections. They mock away
parts of the function that actually do execute a search.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2025-06-06'
__license__ = 'GPLv3+'

from contextlib import nullcontext
from pathlib import Path

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.executable import CompileTaskError
from viperleed.calc.classes.executable import IS_WINDOWS
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.version import Version
from viperleed.calc.sections.search import search

from .conftest import _MODULE


HASHING_FNAME = 'intarr_hashing'
TL_173 = '1.7.3'
use = pytest.mark.usefixtures


@fixture(name='mock_compile')
def fixture_mock_implementation_compilation(rpars,
                                            mock_no_run,
                                            tmp_path,
                                            mocker):
    """Replace details of function search till the compilation step."""
    mock_compile = {
        'tenserleed': mocker.patch.object(
            rpars,
            'get_tenserleed_directory',
            # Returns a files.tenserleed.TensErLEEDSource object
            return_value=mocker.MagicMock(path=tmp_path/'tenserleed_source'),
            ),
        'copy': mocker.patch('shutil.copy2'),
        'checksum': mocker.patch(
            'viperleed.calc.lib.checksums.validate_multiple_files',
            ),
        'compile': mocker.patch(f'{_MODULE}.leedbase.fortran_compile_batch'),
        }
    return {**mock_no_run, **mock_compile}


@fixture(name='mock_no_run')
def fixture_mock_implementation_no_execution(mocker):
    """Replace details of function search for when no execution happens."""
    return {
        'read_disp': mocker.patch(f'{_MODULE}.readDISPLACEMENTS_block'),
        'get_deltas': mocker.patch(f'{_MODULE}.leedbase.getDeltas'),
        'write_rfinfo': mocker.patch(f'{_MODULE}.iosearch.writeRfInfo'),
        'write_input': mocker.patch(f'{_MODULE}.iosearch.generateSearchInput'),
        'write_output': mocker.patch(f'{_MODULE}.iosearch.writeSearchOutput'),
        }


@fixture(name='mock_run')
def fixture_mock_implementation_run(rpars, mock_compile, mocker):
    """Replace details of function search till the execution step."""
    def _make_sdtl(*_, **__):
        Path('SD.TL').touch()

    # Patch away the stuff that does not exist on Windows,
    # with the sole purpose of actually running the tests.
    mock_missing_on_windows = {
        'os.getpgid': mocker.patch('os.getpgid', create=True),
        'os.killpg': mocker.patch('os.killpg', create=True),
        }
    # os.setsid is not in the dictionary because it will
    # not be called as we mock subprocess.Popen below.
    mocker.patch('os.setsid', create=True)

    mock_process = mocker.MagicMock()
    mock_process.poll.side_effect = (None, 'search finished')
    mock_process.communicate = _make_sdtl
    mock_eval_timer = mocker.MagicMock()
    mock_eval_timer.has_expired.return_value=True
    rpars.searchEvalTime = 0.05  # Seconds
    rpars.output_interval = 1    # Generations
    mock_run = {
        'sleep': mocker.patch('time.sleep'),  # Make tests faster
        'popen': mocker.patch('subprocess.Popen', return_value=mock_process),
        'results': mocker.patch(f'{_MODULE}.processSearchResults'),
        'update_rpars': mocker.patch(f'{_MODULE}.parameters.update'),
        'eval_timer': mocker.patch(f'{_MODULE}.ExpiringTimerWithDeadline',
                                   return_value=mock_eval_timer),
        'os.waitpid': mocker.patch('os.waitpid'),
        }
    mocks = {**mock_compile, **mock_missing_on_windows, **mock_run}
    # When running, writeSearchOutput is called as part of
    # processSearchResults, which we mock away above. This
    # means it will never be called in the tests.
    del mocks['write_output']
    return mocks


@fixture(name='mock_src_files')
@parametrize(hashing=(True, False))
def fixture_mock_glob_src_files(hashing, tmp_path, mocker):
    """Fake globbing of Fortran source files."""
    fortran_src_files = {  # glob_pattern: files_to_return
        'src/search*': ('search_src_file', 'search.mpi_src_file'),
        'src/search.mpi*': ('search.mpi_src_file', ),
        'lib/lib.search*': ('lib.search_src_file', 'lib.search.mpi_src_file'),
        'lib/lib.search.mpi*': ('lib.search.mpi_src_file', ),
        f'lib/{HASHING_FNAME}*.f90': (
            ('intarr_hashing_src_file.f90', ) if hashing else ()
            ),
        'src/GLOBAL': ('GLOBAL_src_file', ),
        '*': (),  # No files to clean up
        }
    fortran_src_files = {
        pattern: tuple(tmp_path/'source_folder'/f for f in files)
        for pattern, files in fortran_src_files.items()
        }
    def _mock_glob(_, pattern):
        yield from fortran_src_files[pattern]
    mocker.patch('pathlib.Path.glob', _mock_glob)
    return fortran_src_files


@fixture(name='mpirun_available')
@parametrize(available=(True, False))
def fixture_mock_mpirun_available(available, mocker):
    """Fake the presence of mpirun on the system."""
    mocker.patch('shutil.which', return_value=available)
    return available


@fixture(name='n_cores')
@parametrize(n_cores=(None, 1, 999999))
def fixture_mock_n_cores(rpars, n_cores):
    """Assign rpars.N_CORES."""
    rpars.N_CORES = n_cores
    return n_cores


@fixture(name='rpars')
def fixture_mock_rpars():
    """Return an Rparams with attributes set to dummy values."""
    rpars = Rparams()
    rpars.disp_blocks.append('avoid IndexError at readDISPLACEMENTS_block')
    return rpars


@fixture(name='tl_version')
@parametrize(version=('1.6.1', '1.7.3', '1.7.4', '2.0.0', '9999.99.99'))
def fixture_mock_tl_version(rpars, version):
    """Assign rpars.TL_VERSION."""
    rpars.TL_VERSION = Version(version)
    return rpars.TL_VERSION


@fixture(name='vary')
def fixture_mock_stuff_to_vary(rpars):
    """Fake the presence of some parameters to be varied."""
    rpars.indyPars = 5


class TestSearch:
    """Collection of tests for the search function."""

    @use('n_cores')
    def test_no_displacements(self, rpars, mock_no_run, tmp_path, mocker):
        """Check behavior when no displacements are defined."""
        with execute_in_dir(tmp_path):
            search(mocker.MagicMock(name='slab'), rpars)
        assert rpars.N_CORES is not None
        for mock in mock_no_run.values():
            mock.assert_called_once()

    @use('n_cores', 'vary', 'tl_version')
    def test_supress_exec(self, rpars, mock_no_run, tmp_path, mocker):
        """Check that nothing is executed when execution is suppressed."""
        rpars.SUPPRESS_EXECUTION = True
        not_called = mock_no_run.pop('write_output')
        self.test_no_displacements(rpars, mock_no_run, tmp_path, mocker)
        not_called.assert_not_called()
        # pylint: disable-next=magic-value-comparison
        assert rpars.halt >= 3

    @use('n_cores',
         'vary',
         'mpirun_available',
         'tl_version',
         'mock_src_files')
    def test_compile_and_run(self, rpars, mock_run, tmp_path, mocker):
        """Check successful compilation and execution of a search."""
        rpars.SUPPRESS_EXECUTION = False
        called_more_than_once = (
            # The following mocks are called multiple times,
            # while test_no_displacements uses assert_called_once.
            'copy',
            'os.getpgid',
            )
        mocks_called_multiple_times = [mock_run.pop(n)
                                       for n in called_more_than_once]
        self.test_no_displacements(rpars, mock_run, tmp_path, mocker)
        for mock in mocks_called_multiple_times:
            mock.assert_called()

    @staticmethod
    def _expected_validated_files(use_mpi, version, hashing, tmp_path, mock):
        validated_src_file_names = {
            'search.mpi_src_file' if use_mpi else 'search_src_file',
            ('lib.search.mpi_src_file' if use_mpi and version<=TL_173
             else 'lib.search_src_file'),
            'GLOBAL_src_file',
            }
        if hashing:
            validated_src_file_names.add('intarr_hashing_src_file.f90')
        expect_validated_src_files = {tmp_path/'source_folder'/f if f else f
                                      for f in validated_src_file_names}
        return expect_validated_src_files

    @staticmethod
    def _expected_compiles(rpars, use_mpi, tl_version, has_hashing):
        pre, post = getattr(rpars,
                            'FORTRAN_COMP_MPI' if use_mpi else 'FORTRAN_COMP')
        expect_compile_args = [
            (f'{pre} -o lib.search.o -c',
             'lib.search.mpi_src_file' if use_mpi and tl_version<=TL_173
             else 'lib.search_src_file',
             post),
            ]
        if has_hashing:
            expect_compile_args.append(
                (f'{pre} -o {HASHING_FNAME}.o -c',
                 'intarr_hashing_src_file.f90',
                 post)
                )
        is_gfortran = any(s in pre
                          for s in ('gfortran', 'mpifort'))
        fixed_flag = (
            '' if not has_hashing
            # We always have a fixed-format flag because hashing is f90
            else '--fixed-form' if is_gfortran else '-fixed'
            )
        expect_compile_args.extend((
            (f'{pre} -o search.o -c {fixed_flag}',
             'search.mpi_src_file' if use_mpi else 'search_src_file',
             post),
            (f'{pre} -o restrict.o -c', 'restrict.f', post),
            ))
        link = 'lib.search.o'
        if has_hashing:
            link += f' {HASHING_FNAME}.o'
        link += ' search.o restrict.o'
        if tl_version <= TL_173:
            link += ' '
            link += 'MPIrandom_.o' if use_mpi else 'random_.o'
        suffix = '.exe' if IS_WINDOWS else ''
        expect_compile_args.append(
            (f'{pre} -o search-{rpars.timestamp}{suffix}', link, post)
            )
        return tuple(expect_compile_args)

    @use('vary')
    @parametrize(compiler=('ifort', 'gfortran', 'mpifort'))
    # pylint: disable-next=too-many-arguments  # 7/9 fixtures
    def test_compile_calls(self,
                           compiler,
                           rpars,
                           mock_run,
                           mock_src_files,
                           mpirun_available,
                           tl_version,
                           n_cores,
                           tmp_path):
        """Check relevant calls for compilation of a search executable."""
        rpars.FORTRAN_COMP[0] = compiler
        rpars.FORTRAN_COMP_MPI[0] = compiler
        with execute_in_dir(tmp_path):
            search('fake_slab', rpars)
        if n_cores is None:
            pytest.skip(reason='Auto-determined cores case is covered already')
        use_mpi = mpirun_available and n_cores > 1
        has_hashing = any(mock_src_files[f'lib/{HASHING_FNAME}*.f90'])
        expect_validated_src_files = self._expected_validated_files(
            use_mpi,
            tl_version,
            has_hashing,
            tmp_path,
            mock_run,
            )
        validated_files = set(mock_run['checksum'].call_args[0][0])
        assert validated_files == expect_validated_src_files

        expect_compile_args = self._expected_compiles(rpars,
                                                      use_mpi,
                                                      tl_version,
                                                      has_hashing)
        mock_compile = mock_run['compile']
        mock_compile.assert_called_once_with(expect_compile_args,
                                             logname='compile-search.log')

    @use('mock_run', 'vary', 'mock_src_files', 'tl_version')
    def test_compiler_present(self, rpars, mpirun_available, tmp_path, mocker):
        """Check that branches that collect the compiler are not executed."""
        rpars.SUPPRESS_EXECUTION = False
        if mpirun_available:
            get_compile_attr = 'getFortranMpiComp'
            rpars.FORTRAN_COMP_MPI[0] = 'MPI compiler'
            rpars.N_CORES = 5
        else:
            rpars.N_CORES = 1
            get_compile_attr = 'getFortranComp'
            rpars.FORTRAN_COMP[0] = 'normal compiler'
        get_compiler = mocker.patch.object(rpars, get_compile_attr)
        with execute_in_dir(tmp_path):
            search(mocker.MagicMock(name='slab'), rpars)
        get_compiler.assert_not_called()

    @use('vary', 'mock_src_files', 'tl_version', 'mpirun_available')
    def test_dont_validate_files(self, rpars, mock_run, tmp_path, mocker):
        """Check the condition for skipping checksum validation."""
        rpars.TL_IGNORE_CHECKSUM = True
        validate = mock_run.pop('checksum')
        self.test_compile_and_run(rpars, mock_run, tmp_path, mocker)
        validate.assert_not_called()


class TestSearchFails:
    """Tests for conditions that cause the search to stop early."""

    @use('n_cores',
         'vary',
         'mpirun_available',
         'tl_version',
         'mock_src_files')
    def test_compile_raises(self, rpars, mock_run, tmp_path, mocker):
        """Check behavior when compilation fails."""
        mock_run['compile'].side_effect = Exception
        copy_log = mocker.patch(f'{_MODULE}.leedbase.copy_compile_log')
        with execute_in_dir(tmp_path):
            with pytest.raises(Exception):
                search('fake_slab', rpars)
        copy_log.assert_called_once_with(rpars,
                                         tmp_path/'compile-search.log',
                                         'search-compile')

    @use('mock_run',
         'vary',
         'mpirun_available')
    @parametrize(fail_copy=('search',
                            'lib.search',
                            HASHING_FNAME,
                            'GLOBAL',
                            'random_.o'))
    @parametrize(exc=(OSError, FileNotFoundError))
    # pylint: disable-next=too-many-arguments  # 5/7 fixtures
    def test_copy_src_files_fails(self, fail_copy, exc,
                                  rpars, tl_version, mock_src_files,
                                  tmp_path, mocker):
        """Check complaints if source files can't be copied."""
        def _copy_raises(_, dest):
            try:
                dest = dest.name
            except AttributeError:  # Not a Path
                pass
            if dest.startswith(fail_copy) or dest.endswith(fail_copy):
                raise exc
        context = pytest.raises(CompileTaskError)
        # pylint: disable-next=magic-value-comparison
        if 'random' in fail_copy and tl_version>TL_173:
            context = nullcontext()  # Not needed for new versions
        has_hashing = any(mock_src_files[f'lib/{HASHING_FNAME}*.f90'])
        # pylint: disable-next=magic-value-comparison
        if 'hashing' in fail_copy and not has_hashing:
            context = nullcontext()  # No complaints without hashing
        mocker.patch('shutil.copy2', _copy_raises)
        with execute_in_dir(tmp_path):
            with context:
                search('fake_slab', rpars)

    @use('mock_run', 'vary', 'mock_src_files', 'tl_version', 'mpirun_available')
    def test_find_compiler_fails(self, rpars, tmp_path, mocker):
        """Check complaints when finding a compiler fails."""
        mocker.patch.object(rpars, 'getFortranComp', side_effect=Exception)
        mocker.patch.object(rpars, 'getFortranMpiComp', side_effect=Exception)
        with execute_in_dir(tmp_path):
            with pytest.raises(FileNotFoundError):
                search(mocker.MagicMock(name='slab'), rpars)

    @use('mock_run', 'vary', 'tl_version', 'mpirun_available')
    @parametrize(fail_glob=('src/search',
                            'lib/lib.search',
                            f'lib/{HASHING_FNAME}'))
    def test_find_src_files_fails(self, fail_glob, rpars, tmp_path, mocker):
        """Check complaints if source files can't be found."""
        # pylint: disable-next=magic-value-comparison
        has_hashing = HASHING_FNAME not in fail_glob
        def _glob_raises(_, pattern):
            if pattern.startswith(fail_glob):
                return
            yield tmp_path/'file_found'
        mocker.patch('pathlib.Path.glob', _glob_raises)
        context = (pytest.raises(FileNotFoundError) if has_hashing
                   else nullcontext())  # hashing is optional
        with execute_in_dir(tmp_path):
            with context:
                search('fake_slab', rpars)
