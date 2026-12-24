"""Tests for module leedbase of viperleed.calc.lib."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2024-10-31'
__license__ = 'GPLv3+'

from fnmatch import fnmatch  # To simulate globbing
from pathlib import Path

import numpy as np
import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.classes.beam import Beam
from viperleed.calc.constants import COMPILE_LOGS_DIRNAME
from viperleed.calc.constants import DEFAULT_SUPP
from viperleed.calc.constants import DEFAULT_TENSORS
from viperleed.calc.lib.leedbase import H_BAR_SQ_OVER_2M
from viperleed.calc.lib.leedbase import fortran_compile
from viperleed.calc.lib.leedbase import fortran_compile_batch
from viperleed.calc.lib.leedbase import get_beam_energies
from viperleed.calc.lib.leedbase import get_max_beamlist_energy
from viperleed.calc.lib.leedbase import get_tensor_indices
from viperleed.calc.lib.leedbase import getMaxTensorIndex


_MODULE = 'viperleed.calc.lib.leedbase'


@fixture(name='mock_tensor')
def factory_mock_tensor(mocker):
    """Return a fake Tensor file with a given stem."""
    def _make(stem, **kwargs):
        suffix = kwargs.get('suffix', '')
        # Only one between "is_file" and "is_dir" can be True:
        is_file, is_dir = kwargs.get('is_file'), kwargs.get('is_dir')
        if is_file:
            kwargs['is_dir'] = False
        elif is_dir:
            kwargs['is_file'] = False
        else:  # Neither file nor directory (e.g., symlink)
            kwargs['is_file'] = kwargs['is_dir'] = False
        # Replace the relevant is_file/is_dir with a callable
        for key in ('is_file', 'is_dir'):
            kwargs[key] = mocker.MagicMock(return_value=kwargs[key])
        mocked = mocker.MagicMock(spec=Path, stem=stem, **kwargs)
        mocked.name = stem+suffix
        return mocked
    return _make


def mock_glob(*fake_files):
    """Return a callable that yields items in fake_files matching a pattern."""
    def _iter(pattern):
        yield from (f for f in fake_files if fnmatch(f.name, pattern))
    return _iter


@fixture(name='patch_path')
def fixture_patch_path(mock_path, mocker):
    """Patch leedbase.Path to return `mock_path` instead."""
    mock_path.resolve = mocker.MagicMock(return_value=mock_path)
    mock_path.is_dir.return_value = True
    return mocker.patch(f'{_MODULE}.Path', return_value=mock_path)


@pytest.mark.usefixtures('patch_path')
class TestGetMaxTensorIndex:
    """Tests for the getMaxTensorIndex function."""

    def test_no_files(self, mock_path):
        """Test getMaxTensorIndex without tensor files/directories."""
        mock_path.glob.return_value = []
        index = getMaxTensorIndex()
        assert not index

    def test_files_and_folders(self, mock_path, mock_tensor):
        """Test getMaxTensorIndex with files/folders with different indices."""
        mock_path.glob.side_effect = mock_glob(
            mock_tensor(f'{DEFAULT_TENSORS}_001', is_dir=True),
            mock_tensor(f'{DEFAULT_TENSORS}_002', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_003', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_004', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_005', is_dir=True),
            mock_tensor(f'{DEFAULT_TENSORS}_bad_file', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_bad_folder', is_dir=True),
            mock_tensor(f'{DEFAULT_TENSORS}_009'),  # Not a file/folder
            mock_tensor('Not_a_tensor_012', is_dir=True),
            )
        expect_index = 5  # From folder 'Tensors_005'
        assert getMaxTensorIndex() == expect_index

    def test_zip_only(self, mock_path, mock_tensor):
        """Test getMaxTensorIndex with zip_only=True."""
        mock_path.glob.side_effect = mock_glob(
            mock_tensor(f'{DEFAULT_TENSORS}_001', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_004', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_008',  # A folder
                        is_dir=True),
            mock_tensor(f'{DEFAULT_TENSORS}_009',  # A non-zip file
                        is_file=True),
            )
        result = getMaxTensorIndex(zip_only=True)
        expect_index = 4  # From file 'Tensors_004.zip'
        assert result == expect_index

    def test_mixed_files(self, mock_path, mock_tensor):
        """Test getMaxTensorIndex with a mix of .zip, folders, and files."""
        mock_path.glob.side_effect = mock_glob(
            mock_tensor(f'{DEFAULT_TENSORS}_002', is_dir=True),
            mock_tensor(f'{DEFAULT_TENSORS}_005', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_010', suffix='.zip', is_file=True),
            )
        index = getMaxTensorIndex()
        expect_index = 10
        assert index == expect_index


@pytest.mark.usefixtures('patch_path')
class TestGetTensorIndices:
    """Tests for the get_tensor_indices function."""

    def test_files_and_folders(self, mock_path, mock_tensor):
        """Test get_tensor_indices with tensor files/directories present."""
        mock_path.glob.side_effect = mock_glob(
            mock_tensor(f'{DEFAULT_TENSORS}_001', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_002', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_003', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_004', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_005', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_005', is_dir=True),  # Unzipped
            mock_tensor(f'{DEFAULT_TENSORS}_123456',
                        suffix='.zip',
                        is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_bad', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_099_not_int', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_bad_folder', is_dir=True),
            mock_tensor(f'{DEFAULT_TENSORS}_123_not_int_folder', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_009'),  # Not a file/folder
            mock_tensor('Not_a_tensor_012', is_dir=True),
            )
        result = set(get_tensor_indices())
        assert result == {1, 2, 3, 4, 5, 123456}

    def test_invalid_files(self, mock_path, mock_tensor):
        """Test get_tensor_indices with files that do not match the pattern."""
        mock_path.glob.side_effect = mock_glob(
            mock_tensor(f'{DEFAULT_TENSORS}_abc', is_dir=True),
            mock_tensor('SomeOtherFile_123', is_file=True),
            )
        with pytest.raises(StopIteration):
            next(get_tensor_indices())

    def test_no_files(self, mock_path):
        """Test get_tensor_indices when Tensors folder is empty."""
        mock_path.glob.return_value = []
        with pytest.raises(StopIteration):
            next(get_tensor_indices())

    def test_no_tensor_folder(self, mock_path):
        """Test get_tensor_indices when the Tensors folder does not exist."""
        mock_path.is_dir.return_value = False
        with pytest.raises(StopIteration):
            next(get_tensor_indices())

    def test_zip_files_only(self, mock_path, mock_tensor):
        """Test get_tensor_indices with zip_only=True."""
        mock_path.glob.side_effect = mock_glob(
            mock_tensor(f'{DEFAULT_TENSORS}_001', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_002', suffix='.zip', is_file=True),
            mock_tensor(f'{DEFAULT_TENSORS}_003', is_dir=True),  # A folder
            )
        result = set(get_tensor_indices(zip_only=True))
        assert result == {1, 2}


class TestFortranCompileFailureHint:
    """Tests for pointing users to the compilation logs on failure."""

    hint = f'{DEFAULT_SUPP}/{COMPILE_LOGS_DIRNAME}'

    @parametrize(returncode=(2, 1))
    def test_fortran_compile(self, returncode, mocker, tmp_path):
        """Check the hint in the error of a failing compiler call."""
        mocker.patch(
            f'{_MODULE}.subprocess.run',
            return_value=mocker.MagicMock(returncode=returncode),
        )
        with pytest.raises(RuntimeError, match=self.hint):
            fortran_compile(
                pre='gfortran',
                filename='some.f',
                post='-o out',
                logname=str(tmp_path / 'fortran-compile.log'),
            )

    @parametrize('error,retry',
                 (('unknown', True), ('mcmodel', False)),
                 ids=('unknown error', 'mcmodel, no retry'))
    def test_fortran_compile_batch(self, error, retry, mocker, tmp_path):
        """Check the hint in the error of a failed batch compilation."""
        mocker.patch(f'{_MODULE}.fortran_compile', return_value=error)
        with pytest.raises(RuntimeError, match=self.hint):
            fortran_compile_batch(
                [('gfortran', 'some.f', '-o out')],
                retry=retry,
                logname=str(tmp_path / 'fortran-compile.log'),
            )


class TestGetBeamEnergies:
    """Tests for the get_beam_energies function."""

    @fixture(name='bulk')
    def fixture_bulk(self, mocker):
        """Return an oblique bulk."""
        return mocker.Mock(ab_cell=np.array([[2.5, 0.4], [0, 3.1]]))

    _beams = [Beam(hk) for hk in ((1, 0), (-1, 0), (0, 1), (2, -3))]

    @parametrize(theta=(0, 2, 30, 80))
    @parametrize(phi=(0, 75, 200))
    def test_emergence(self, theta, phi, bulk):
        """Check that beams emerge exactly at the energies returned."""
        energies = get_beam_energies(self._beams, bulk, (theta, phi))
        theta, phi = np.radians((theta, phi))
        recip = 2 * np.pi * np.linalg.inv(bulk.ab_cell)
        for beam, energy in zip(self._beams, energies):
            for scale, propagates in ((0.999, False), (1.001, True)):
                k_vacuum = np.sqrt(energy * scale / H_BAR_SQ_OVER_2M)
                k_in = -k_vacuum * np.sin(theta) * np.array((np.cos(phi),
                                                             np.sin(phi)))
                k_out = np.linalg.norm(k_in + np.dot(beam.hk, recip))
                assert (k_out < k_vacuum) == propagates

    @parametrize(theta=(0, 10, 90))
    def test_specular(self, theta, bulk):
        """Check that the specular beam is never evanescent."""
        assert get_beam_energies([Beam((0, 0))], bulk, (theta, 0)) == [0]

    def test_grazing_never_emerges(self, bulk):
        """Check beams that are evanescent at all energies."""
        energy, = get_beam_energies([Beam((-1, 0))], bulk, (90, 0))
        assert energy == np.inf

    def test_no_beams(self, bulk):
        """Check that an empty list of beams is acceptable."""
        assert not get_beam_energies([], bulk).size


class TestGetMaxBeamlistEnergy:
    """Tests for the get_max_beamlist_energy function."""

    def test_max(self):
        """Check the energy from lines as written by viperleed."""
        lines = (
            '    2\n',
            '   0.00000   0.00000  1  1          E =      0.0000  NR.    1\n',
            '   1.00000   0.00000  1  1          E =     18.1342  NR.    2\n',
            '    1\n',
            '   0.50000   0.00000  1  1          E =      4.5335  NR.    3\n',
            )
        assert get_max_beamlist_energy(lines) == 18.1342

    def test_empty(self):
        """Check that there is no limit without beams."""
        assert get_max_beamlist_energy([]) == np.inf
