"""Tests for module domain_params of viperleed.calc.classes.rparams.

This module contains tests for the methods responsible of collecting
input files for a single domain.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-02-19'
__license__ = 'GPLv3+'

import errno
import logging
from pathlib import Path
import shutil
from zipfile import BadZipFile
from zipfile import ZipFile

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.rparams.domain_params import _DOMAIN_INPUT_FILES
from viperleed.calc.lib import leedbase

from .....helpers import filesystem_from_dict
from .....helpers import filesystem_to_dict

_MODULE = 'viperleed.calc.classes.rparams.domain_params'
_REAL_MAX_INDEX = leedbase.getMaxTensorIndex


def _mock_max_tensor_index(mocker, domain, src_index=0, src=None):
    """Mock getMaxTensorIndex for `src` and an empty work folder.

    The work folder holds the Tensors that a mocked unpacking would
    produce, but they are not there yet when the index is looked up.
    Other folders (e.g., results) are looked up for real.
    """
    def _max_index(home='', **kwargs):
        if Path(home) == domain.workdir:
            return 0
        if src is not None and Path(home) == src:
            return src_index
        return _REAL_MAX_INDEX(home, **kwargs)
    mocker.patch(f'{_MODULE}.leedbase.getMaxTensorIndex',
                 side_effect=_max_index)


def _raise_no_filename(*_):
    """Raise FileNotFoundError without a filename.

    shutil.copy2 does so on Windows with Python 3.12+.
    """
    raise FileNotFoundError(errno.ENOENT, 'no')


@fixture(name='domain')
def fixture_domain(make_domain, tmp_path):
    """Return an initialized DomainParameters."""
    return make_domain(tmp_path/'fake_workdir', 'fake_domain')


@fixture(name='src_dir')
def fixture_src_dir(tmp_path):
    """Return a temporary source directory for domain inputs."""
    src = tmp_path / 'source_dir'
    src.mkdir()
    return src


@fixture(name='src_tensor')
def fixture_src_tensor(tmp_path):
    """Return the path to a temporary tensor file as domain source."""
    src = tmp_path / 'source_tensor.zip'
    src.touch()
    return src


@fixture(name='collect_with_tensors')
def fixture_collect_with_tensors(domain, src_dir, mocker):
    """Return a function calling _collect_inputs_from_directory.

    The source folder and the unpacked Tensors in the work folder are
    real files. Unpacking Tensors itself is mocked. With `results_dir`,
    the public collect_input_files is called.
    """
    def _call(src_tree, tensor_files=None, index=1, results_dir=None):
        if tensor_files is None:
            tensor_files = dict.fromkeys(_DOMAIN_INPUT_FILES + ('IVBEAMS',),
                                         '')
        tensor_dir = f'Tensors_{index:03d}'
        filesystem_from_dict({'Tensors': {tensor_dir: tensor_files}},
                             domain.workdir)
        filesystem_from_dict(src_tree, src_dir)
        _mock_max_tensor_index(mocker, domain, index, src_dir)
        mocker.patch(f'{_MODULE}.iotensors.fetch_unpacked_tensor')
        if results_dir is not None:
            domain.collect_input_files(src_dir, results_dir)
            return
        # pylint: disable-next=protected-access           # OK in tests
        domain._collect_inputs_from_directory(src_dir)
    return _call


class TestCollectInputsForDomain:
    """Tests for the collect_input_files method."""

    @fixture(name='mock_implementation')
    def fixture_mock_implementation(self, domain, mocker):
        """Replace implementation details of collect_input_files."""
        def _mock(is_tensor=False, is_dir=False,
                  dir_raises=None, tensor_raises=None):
            patch = mocker.patch
            patch('pathlib.Path.is_file', return_value=is_tensor)
            patch('pathlib.Path.is_dir', return_value=is_dir)
            return {
                'dir': patch.object(domain,
                                    '_collect_inputs_from_directory',
                                    side_effect=dir_raises),
                'tensor' : patch.object(domain,
                                        '_collect_inputs_from_tensor_file',
                                        side_effect=tensor_raises),
                }
        return _mock

    @fixture(name='collect')
    def fixture_collect(self, domain, mock_implementation, caplog):
        """Call collect_input_files at a given path."""
        def _call(src, **kwargs):
            caplog.set_level(logging.INFO)
            mocks = mock_implementation(**kwargs)
            domain.collect_input_files(src)
            return mocks
        return _call

    @staticmethod
    def check_log_written(caplog):
        """Ensure the expected log messages are emitted."""
        expect_log = 'Fetching input files for domain fake_domain'
        assert expect_log in caplog.text

    def test_fetch_folder(self, collect, src_dir, caplog):
        """Check dispatch to _collect_inputs_from_directory."""
        mocks = collect(src_dir, is_dir=True)
        mocks['dir'].assert_called_once_with(src_dir)
        mocks['tensor'].assert_not_called()
        self.check_log_written(caplog)

    def test_fetch_folder_fails(self, collect, src_dir):
        """Check complaints when collection fails."""
        _raises = pytest.raises(RuntimeError,
                                match='Error getting domain input files')
        with _raises:
            collect(src_dir, is_dir=True, dir_raises=OSError)

    def test_fetch_tensor(self, collect, src_tensor, caplog):
        """Check dispatch to _collect_inputs_from_tensor_file."""
        mocks = collect(src_tensor, is_tensor=True)
        mocks['tensor'].assert_called_once_with(src_tensor)
        mocks['dir'].assert_not_called()
        self.check_log_written(caplog)

    def test_fetch_nowhere(self, collect, caplog):
        """Check no dispatch if src is neither a folder nor a directory."""
        mocks = collect(Path.cwd())
        for mock in mocks.values():
            mock.assert_not_called()
        self.check_log_written(caplog)

    @parametrize(exc=(OSError, BadZipFile))
    def test_fetch_tensor_fails(self, exc, collect, src_tensor):
        """Check complaints when collection fails."""
        _raises = pytest.raises(RuntimeError,
                                match='Error getting domain input files')
        with _raises:
            collect(src_tensor, is_tensor=True, tensor_raises=exc)


class TestCollectFromDirectory:
    """Tests for the _collect_inputs_from_directory method."""

    @fixture(name='mock_implementation')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        def _mock(max_index=1, mock_copy=True, copy_raises=None):
            mocks = {
                'index': mocker.patch(f'{_MODULE}.leedbase.getMaxTensorIndex',
                                      return_value=max_index),
                'get_tensor': mocker.patch(
                    f'{_MODULE}.iotensors.fetch_unpacked_tensor'
                    ),
                }
            if mock_copy or copy_raises:
                mocks['copy'] = mocker.patch('shutil.copy2',
                                             side_effect=copy_raises)
            return mocks
        return _mock

    @fixture(name='collect')
    def fixture_collect(self, domain, src_dir, mock_implementation):
        """Call _collect_inputs_from_directory."""
        def _call(mock=True, **kwargs):
            mocks = mock_implementation(**kwargs) if mock or kwargs else {}
            # pylint: disable-next=protected-access       # OK in tests
            domain._collect_inputs_from_directory(src_dir)
            return mocks
        return _call

    @parametrize(exc=(OSError, FileNotFoundError, BadZipFile))
    def test_input_file_fails(self, exc, collect):
        """Check complaints when failing to fetch an input file."""
        with pytest.raises(exc):
            collect(max_index=0, copy_raises=exc)

    @parametrize(exc=(OSError, FileNotFoundError))
    def test_phaseshifts_fails(self, exc, domain, collect):
        """Check no complaints if PHASESHIFTS can't be fetched from src_dir."""
        def _copy_raises(src, _):
            # pylint: disable-next=magic-value-comparison
            if src.name == 'PHASESHIFTS':
                raise exc
        mocks = collect(max_index=0, copy_raises=_copy_raises)
        assert domain.refcalc_required  # Because index==0
        assert mocks['copy'].call_count == len(_DOMAIN_INPUT_FILES)

    def test_refcalc_required(self, domain, collect):
        """Check successful fetching of inputs when no tensor is found."""
        mocks = collect(max_index=0)
        mocks['get_tensor'].assert_not_called()
        assert domain.refcalc_required
        assert mocks['copy'].call_count == len(_DOMAIN_INPUT_FILES)

    def test_tensor_found(self, domain, collect):
        """Check successful collection when a tensor file is found."""
        # Mock the result of iotensors.fetch_unpacked_tensor
        tensor_input_files = _DOMAIN_INPUT_FILES + ('IVBEAMS',)
        unzipped_tensor = {'Tensors': {'Tensors_001': {
            f: None for f in tensor_input_files
            }}}
        filesystem_from_dict(unzipped_tensor, domain.workdir)
        mocks = collect()
        assert not domain.refcalc_required
        for mock in mocks.values():
            mock.assert_called()
        assert mocks['copy'].call_count == len(tensor_input_files)

    @parametrize(exc=(OSError, BadZipFile))
    def test_tensor_found_but_fetch_fails(self,
                                          exc,
                                          domain,
                                          mock_implementation,
                                          collect):
        """Check fallback to source when failing to fetch a Tensor file."""
        mocks = mock_implementation()
        mocks['get_tensor'].side_effect = exc
        collect(mock=False)
        assert domain.refcalc_required
        for mock in mocks.values():
            mock.assert_called()
        assert mocks['copy'].call_count == len(_DOMAIN_INPUT_FILES)

    def test_tensor_found_but_file_missing(self, domain, src_dir, collect):
        """Check fallback to source if input files in Tensor are missing."""
        # No inputs in the unzipped tensor...
        unzipped_tensor = {'Tensors': {'Tensors_001': {}}}
        filesystem_from_dict(unzipped_tensor, domain.workdir)
        # ... but they're there in the source directory
        src_inputs = dict.fromkeys(_DOMAIN_INPUT_FILES, '')
        filesystem_from_dict(src_inputs, src_dir)
        mocks = collect(mock_copy=False)
        assert domain.refcalc_required
        for mock in mocks.values():
            mock.assert_called()
        work_tree = filesystem_to_dict(domain.workdir)
        assert work_tree == {**unzipped_tensor, **src_inputs}

    def test_tensor_file_missing_no_filename(self, domain, collect, caplog):
        """Check that the missing file is named without a filename."""
        unzipped_tensor = {'Tensors': {'Tensors_001': {}}}
        filesystem_from_dict(unzipped_tensor, domain.workdir)
        def _copy_raises(src, _):
            # pylint: disable-next=magic-value-comparison
            if src.parent.name == 'Tensors_001':
                _raise_no_filename()
        caplog.set_level(logging.WARNING)
        collect(copy_raises=_copy_raises)
        assert domain.refcalc_required
        missing = _DOMAIN_INPUT_FILES[0]
        assert f'Input file {missing} is missing' in caplog.text


class TestDeltasFromFolder:
    """Tests for copying Deltas along with the latest Tensors."""

    def test_deltas_copied(self, domain, collect_with_tensors):
        """Check that Deltas of the same index reach the work folder."""
        collect_with_tensors({'Deltas': {'Deltas_003.zip': 'right',
                                         'Deltas_004.zip': 'wrong',
                                         'Deltas_002.zip': 'wrong'}},
                             index=3)
        assert filesystem_to_dict(domain.workdir / 'Deltas') == {
            'Deltas_003.zip': 'right'
            }

    def test_no_deltas_of_same_index(self, domain, collect_with_tensors):
        """Check that Deltas of another index are not copied."""
        collect_with_tensors({'Deltas': {'Deltas_002.zip': 'wrong'}},
                             index=3)
        assert not (domain.workdir / 'Deltas').exists()

    def test_no_deltas(self, domain, collect_with_tensors):
        """Check that missing Deltas are no error."""
        collect_with_tensors({}, index=3)
        assert not (domain.workdir / 'Deltas').exists()
        assert not domain.refcalc_required

    def test_copy_fails(self, domain, collect_with_tensors, mocker, caplog):
        """Check that failing to copy Deltas only emits a warning."""
        real_copy = shutil.copy2
        def _copy(src, dest):
            if Path(src).suffix == '.zip':
                raise OSError
            return real_copy(src, dest)
        mocker.patch('shutil.copy2', side_effect=_copy)
        collect_with_tensors({'Deltas': {'Deltas_003.zip': ''}}, index=3)
        assert not domain.refcalc_required
        assert 'will be recalculated' in caplog.text


class TestResultsInOtherFolder:
    """Tests for a folder source whose results go to another folder."""

    @fixture(name='results')
    def fixture_results(self, tmp_path):
        """Return a results folder that is not the source folder."""
        results = tmp_path / 'Domain_fake_domain'
        results.mkdir()
        return results

    def test_tensors_zip_kept(self, domain, collect_with_tensors, results):
        """Check that the source Tensors zip goes to the work folder.

        It takes the first free index in the empty results folder.
        """
        collect_with_tensors({'Tensors': {'Tensors_003.zip': 'zip'},
                              'Deltas': {'Deltas_003.zip': 'deltas'}},
                             index=3, results_dir=results)
        assert domain.keep_tensors
        work = domain.workdir
        assert (work / 'Tensors/Tensors_001.zip').read_text() == 'zip'
        assert (work / 'Deltas/Deltas_001.zip').read_text() == 'deltas'

    def test_unpacked_tensors_archived(self, domain, collect_with_tensors,
                                       results):
        """Check that Tensors given only as a folder are archived."""
        collect_with_tensors({}, index=3, results_dir=results)
        assert domain.keep_tensors
        expect = set(_DOMAIN_INPUT_FILES + ('IVBEAMS',))
        with ZipFile(domain.workdir / 'Tensors/Tensors_001.zip') as archive:
            assert set(archive.namelist()) == expect

    def test_results_in_source(self, domain, collect_with_tensors, src_dir):
        """Check that no Tensors are kept for results in the source."""
        collect_with_tensors({'Tensors': {'Tensors_003.zip': 'zip'}},
                             index=3, results_dir=src_dir)
        assert not domain.keep_tensors
        assert not (domain.workdir / 'Tensors/Tensors_003.zip').exists()

    def test_existing_results_kept(self, domain, collect_with_tensors,
                                   results):
        """Check that Tensors in the results get the next free index."""
        filesystem_from_dict({'Tensors': {'Tensors_004.zip': 'old'},
                              'Deltas': {'Deltas_004.zip': 'old'}}, results)
        collect_with_tensors({'Tensors': {'Tensors_003.zip': 'zip'},
                              'Deltas': {'Deltas_003.zip': 'deltas'}},
                             index=3, results_dir=results)
        assert filesystem_to_dict(domain.workdir / 'Deltas') == {
            'Deltas_005.zip': 'deltas',
            }
        tensors = domain.workdir / 'Tensors'
        assert (tensors / 'Tensors_005.zip').read_text() == 'zip'
        assert (tensors / 'Tensors_005').is_dir()
        assert not (tensors / 'Tensors_003').exists()
        assert (domain.workdir / 'POSCAR').is_file()

    def test_kept_info(self, collect_with_tensors, results, caplog):
        """Check that the name of the kept Tensors is logged."""
        caplog.set_level(logging.INFO)
        collect_with_tensors({'Tensors': {'Tensors_003.zip': 'zip'}},
                             index=3, results_dir=results)
        kept = results / 'Tensors' / 'Tensors_001.zip'
        assert f'will be kept as {kept}' in caplog.text


class TestRootInputsOverTensors:
    """Tests for domain folders with both root inputs and Tensors."""

    @staticmethod
    def _inputs(origin, files=_DOMAIN_INPUT_FILES + ('IVBEAMS',)):
        """Return input files with distinguishable contents."""
        return {f: f'{origin} {f}' for f in files}

    def read(self, domain, file):
        """Return the contents of a file in the domain work folder."""
        return (domain.workdir / file).read_text()

    def test_root_poscar_wins(self, domain, collect_with_tensors, caplog):
        """Check that a POSCAR in the domain root wins over Tensors."""
        caplog.set_level(logging.INFO)
        collect_with_tensors(self._inputs('root'), self._inputs('tensors'))
        assert not domain.refcalc_required
        assert self.read(domain, 'POSCAR') == 'root POSCAR'
        assert 'POSCAR' in caplog.text
        assert 'rather than from Tensors' in caplog.text

    def test_per_file_fallback(self, domain, collect_with_tensors):
        """Check that files missing in the root come from Tensors."""
        collect_with_tensors(self._inputs('root', ('POSCAR',)),
                             self._inputs('tensors'))
        assert not domain.refcalc_required
        assert self.read(domain, 'POSCAR') == 'root POSCAR'
        for file in set(_DOMAIN_INPUT_FILES) - {'POSCAR'}:
            assert self.read(domain, file) == f'tensors {file}'

    @parametrize(file=_DOMAIN_INPUT_FILES)
    def test_each_root_input_wins(self, file, domain, collect_with_tensors):
        """Check that any input file in the root wins over Tensors."""
        collect_with_tensors(self._inputs('root', (file,)),
                             self._inputs('tensors'))
        assert self.read(domain, file) == f'root {file}'
        for other in set(_DOMAIN_INPUT_FILES) - {file}:
            assert self.read(domain, other) == f'tensors {other}'

    def test_root_input_unreadable(self, collect_with_tensors, src_dir,
                                   mocker, caplog):
        """Check that failing to copy a root input is an error."""
        real_copy = shutil.copy2
        def _copy(src, dest):
            if Path(src).parent == src_dir:
                raise OSError
            return real_copy(src, dest)
        mocker.patch('shutil.copy2', side_effect=_copy)
        with pytest.raises(OSError):
            collect_with_tensors(self._inputs('root', ('POSCAR',)),
                                 self._inputs('tensors'))
        assert 'Error copying file POSCAR' in caplog.text

    def test_ivbeams_from_tensors(self, domain, collect_with_tensors):
        """Check that IVBEAMS is always taken from the Tensors."""
        collect_with_tensors(self._inputs('root'), self._inputs('tensors'))
        assert self.read(domain, 'IVBEAMS') == 'tensors IVBEAMS'

    def test_no_root_inputs(self, domain, collect_with_tensors):
        """Check that Tensors inputs are used if the root has none."""
        collect_with_tensors({}, self._inputs('tensors'))
        assert not domain.refcalc_required
        assert self.read(domain, 'POSCAR') == 'tensors POSCAR'

    def test_tensors_incomplete(self, domain, collect_with_tensors):
        """Check that incomplete Tensors still require a refcalc."""
        collect_with_tensors(self._inputs('root'),
                             self._inputs('tensors', ('POSCAR',)))
        assert domain.refcalc_required
        assert self.read(domain, 'POSCAR') == 'root POSCAR'


class TestTensorsDirRecorded:
    """Tests for the Tensors folder that a domain records."""

    def test_from_folder(self, domain, collect_with_tensors):
        """Check that Tensors unpacked from a source folder are recorded."""
        collect_with_tensors({}, index=3)
        assert domain.tensors_dir == domain.workdir / 'Tensors/Tensors_003'

    def test_from_folder_other_results(self, domain, collect_with_tensors,
                                       tmp_path):
        """Check that the renamed Tensors folder is the one recorded."""
        collect_with_tensors({}, index=3, results_dir=tmp_path/'results')
        assert domain.tensors_dir == domain.workdir / 'Tensors/Tensors_001'
        assert domain.tensors_dir.is_dir()

    def test_keep_tensors_fails(self, domain, collect_with_tensors, mocker,
                                tmp_path):
        """Check that Tensors that could not be kept are not recorded."""
        mocker.patch(f'{_MODULE}.shutil.make_archive', side_effect=OSError)
        root = dict.fromkeys(_DOMAIN_INPUT_FILES, '')
        collect_with_tensors(root, index=3, results_dir=tmp_path/'results')
        assert domain.refcalc_required
        assert domain.tensors_dir is None

    def test_keep_zip_fails(self, domain, src_tensor, mocker):
        """Check that a Tensors zip that cannot be kept is not recorded."""
        tensor_files = dict.fromkeys(_DOMAIN_INPUT_FILES + ('IVBEAMS',), '')
        filesystem_from_dict({'Tensors': {'Tensors_002': tensor_files}},
                             domain.workdir)
        mocker.patch(f'{_MODULE}.leedbase.getMaxTensorIndex', return_value=1)
        mocker.patch(f'{_MODULE}.iotensors.unpack_tensor_file')
        mocker.patch.object(domain, '_keep_tensors', side_effect=OSError)
        with pytest.raises(RuntimeError):
            domain.collect_input_files(src_tensor)
        assert domain.tensors_dir is None

    def test_no_tensors(self, domain, src_dir):
        """Check that no Tensors folder is recorded without Tensors."""
        filesystem_from_dict(dict.fromkeys(_DOMAIN_INPUT_FILES, ''), src_dir)
        domain.collect_input_files(src_dir)
        assert domain.refcalc_required
        assert domain.tensors_dir is None

    def test_tensors_incomplete(self, domain, collect_with_tensors):
        """Check that incomplete Tensors are not recorded."""
        root = dict.fromkeys(_DOMAIN_INPUT_FILES, '')
        collect_with_tensors(root, {'POSCAR': ''})
        assert domain.refcalc_required
        assert domain.tensors_dir is None


class TestRootIvbeamsIgnored:
    """Tests for the message about an IVBEAMS in the domain root."""

    expect_log = 'Ignoring IVBEAMS'

    @parametrize(with_tensors=(True, False))
    @parametrize(has_ivbeams=(True, False))
    def test_info_message(self, has_ivbeams, with_tensors, domain, src_dir,
                          collect_with_tensors, caplog, mocker):
        """Check the info about an IVBEAMS in the root of the source."""
        caplog.set_level(logging.INFO)
        root = dict.fromkeys(_DOMAIN_INPUT_FILES, '')
        if has_ivbeams:
            root['IVBEAMS'] = ''
        if with_tensors:
            collect_with_tensors(root)
        else:
            filesystem_from_dict(root, src_dir)
            mocker.patch(f'{_MODULE}.leedbase.getMaxTensorIndex',
                         return_value=0)
            # pylint: disable-next=protected-access       # OK in tests
            domain._collect_inputs_from_directory(src_dir)
        assert domain.refcalc_required is not with_tensors
        assert (self.expect_log in caplog.text) is has_ivbeams
        if has_ivbeams:
            assert str(src_dir) in caplog.text


class TestCollectFromZip:
    """Tests for the _collect_inputs_from_tensor_file method."""

    @fixture(name='mock_implementation')
    def fixture_mock_implementation(self, mocker):
        """Replace implementation details with mocks."""
        def _mock(mock_copy=True):
            mocks = {
                'index': mocker.patch(f'{_MODULE}.leedbase.getMaxTensorIndex',
                                      return_value=1),
                'zip': mocker.patch(f'{_MODULE}.iotensors.unpack_tensor_file'),
                }
            if mock_copy:
                mocks['copy'] = mocker.patch('shutil.copy2')
            return mocks
        return _mock

    @fixture(name='collect')
    def fixture_collect(self, mock_implementation, domain, src_tensor):
        """Call _collect_inputs_from_tensor_file."""
        def _call(mock=True, **kwargs):
            mocks = mock_implementation(**kwargs) if mock else {}
            # pylint: disable-next=protected-access       # OK in tests
            domain._collect_inputs_from_tensor_file(src_tensor)
            return mocks
        return _call

    def test_success(self, collect, domain):
        """Check the successful collection of inputs from a tensor file."""
        # Fake the result of the patched unpack_tensor_file
        tensor_input_files = _DOMAIN_INPUT_FILES + ('IVBEAMS',)
        unzipped_tensor = {'Tensors': {'Tensors_002': {
            f: None for f in tensor_input_files
            }}}
        filesystem_from_dict(unzipped_tensor, domain.workdir)
        mocks = collect()
        for mock in mocks.values():
            mock.assert_called()
        # The input files, plus the Tensors archive
        assert mocks['copy'].call_count == len(tensor_input_files) + 1

    @fixture(name='zip_in_tensors')
    def fixture_zip_in_tensors(self, tmp_path, domain, mocker):
        """Return a function unpacking a Tensors zip in tmp_path."""
        def _call(src_tree, zip_path='Tensors/Tensors_005.zip',
                  tensor_files=None, results_dir=None, work_index=1):
            if tensor_files is None:
                tensor_files = dict.fromkeys(
                    _DOMAIN_INPUT_FILES + ('IVBEAMS',), ''
                    )
            filesystem_from_dict(src_tree, tmp_path)
            tensor_dir = f'Tensors_{work_index:03d}'
            filesystem_from_dict({'Tensors': {tensor_dir: tensor_files}},
                                 domain.workdir)
            _mock_max_tensor_index(mocker, domain)
            mocker.patch(f'{_MODULE}.iotensors.unpack_tensor_file')
            if results_dir is not None:
                domain.collect_input_files(tmp_path / zip_path, results_dir)
                return
            # pylint: disable-next=protected-access       # OK in tests
            domain._collect_inputs_from_tensor_file(tmp_path / zip_path)
        return _call

    def test_tensors_dir_recorded(self, domain, zip_in_tensors):
        """Check that the Tensors unpacked from the zip are recorded."""
        zip_in_tensors({'Tensors': {'Tensors_005.zip': ''}})
        assert domain.tensors_dir == domain.workdir / 'Tensors/Tensors_001'

    def test_deltas_next_to_tensors(self, domain, zip_in_tensors):
        """Check that Deltas next to the zip get the new index."""
        zip_in_tensors({'Tensors': {'Tensors_005.zip': ''},
                        'Deltas': {'Deltas_005.zip': 'deltas'}})
        assert filesystem_to_dict(domain.workdir / 'Deltas') == {
            'Deltas_001.zip': 'deltas'
            }

    def test_no_deltas_next_to_tensors(self, domain, zip_in_tensors):
        """Check that missing Deltas next to the zip are no error."""
        zip_in_tensors({'Tensors': {'Tensors_005.zip': ''}})
        assert not (domain.workdir / 'Deltas').exists()

    def test_no_deltas_for_renamed_zip(self, domain, zip_in_tensors):
        """Check that a zip not named Tensors_NNN gets no Deltas."""
        zip_in_tensors({'Tensors': {'Old_003.zip': ''},
                        'Deltas': {'Deltas_003.zip': 'deltas'}},
                       zip_path='Tensors/Old_003.zip')
        assert not (domain.workdir / 'Deltas').exists()

    def test_tensors_copy_kept(self, domain, zip_in_tensors):
        """Check that inputs come from the zip, not its neighbors."""
        zip_in_tensors(
            {'POSCAR': 'root POSCAR', 'Tensors': {'Tensors_005.zip': ''}},
            tensor_files={f: f'zip {f}'
                          for f in _DOMAIN_INPUT_FILES + ('IVBEAMS',)},
            )
        assert (domain.workdir/'POSCAR').read_text() == 'zip POSCAR'

    def test_no_deltas_for_zip_outside_tensors(self, domain, zip_in_tensors):
        """Check that Deltas are taken only for a zip in Tensors."""
        zip_in_tensors({'other': {'Tensors_005.zip': ''},
                        'Deltas': {'Deltas_005.zip': 'deltas'}},
                       zip_path='other/Tensors_005.zip')
        assert not (domain.workdir / 'Deltas').exists()

    def test_tensors_zip_kept(self, domain, zip_in_tensors):
        """Check that the zip is copied next to the unpacked Tensors."""
        zip_in_tensors({'Tensors': {'Tensors_005.zip': 'zip'}})
        assert (domain.workdir/'Tensors/Tensors_001.zip').read_text() == 'zip'
        assert domain.keep_tensors

    def test_existing_results_kept(self, domain, zip_in_tensors, tmp_path):
        """Check that Tensors in the results are never overwritten."""
        results = tmp_path / 'Domain_fake_domain'
        filesystem_from_dict({'Tensors': {'Tensors_001.zip': 'old'},
                              'Deltas': {'Deltas_001.zip': 'old'}}, results)
        zip_in_tensors({'Tensors': {'Tensors_005.zip': 'zip'},
                        'Deltas': {'Deltas_005.zip': 'deltas'}},
                       results_dir=results, work_index=2)
        work = domain.workdir
        assert (work / 'Tensors/Tensors_002.zip').read_text() == 'zip'
        assert filesystem_to_dict(work / 'Deltas') == {
            'Deltas_002.zip': 'deltas',
            }

    def test_results_are_source(self, domain, zip_in_tensors, tmp_path):
        """Check that a zip in the results gets a new index."""
        zip_in_tensors({'Tensors': {'Tensors_001.zip': 'zip'},
                        'Deltas': {'Deltas_001.zip': 'deltas'}},
                       zip_path='Tensors/Tensors_001.zip',
                       results_dir=tmp_path, work_index=2)
        work = domain.workdir
        assert (work / 'Tensors/Tensors_002.zip').read_text() == 'zip'
        assert (work / 'Deltas/Deltas_002.zip').read_text() == 'deltas'
        assert (tmp_path / 'Tensors/Tensors_001.zip').read_text() == 'zip'
    def test_folder_source_keeps_no_tensors(self, domain, src_dir, mocker):
        """Check that a folder source does not flag Tensors to keep."""
        mocker.patch.object(domain, '_collect_inputs_from_directory')
        domain.collect_input_files(src_dir)
        assert not domain.keep_tensors

    def test_inputs_missing(self, collect):
        """Check complaints when no tensors exist."""
        with pytest.raises(FileNotFoundError):
            collect(mock_copy=False)

    def test_inputs_missing_no_filename(self, collect, mocker, caplog):
        """Check that the missing file is named without a filename."""
        mocker.patch('shutil.copy2', side_effect=_raise_no_filename)
        with pytest.raises(FileNotFoundError) as exc_info:
            collect(mock_copy=False)
        missing = _DOMAIN_INPUT_FILES[0]
        assert Path(exc_info.value.filename).name == missing
        assert f'Required file {missing} ' in caplog.text

    @parametrize(exc=(OSError, BadZipFile))
    def test_unzip_fails(self, exc, mock_implementation, collect):
        """Check complaints if unzipping tensors fails."""
        mocks = mock_implementation()
        mocks['zip'].side_effect = exc
        with pytest.raises(exc):
            collect(mock=False)
