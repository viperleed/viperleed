"""Tests of the stored eeasisss outputs and of how they are checked.

The run_phaseshift fixture replaces eeasisss by stored raw outputs for
the slabs of MOCKED_CASES (see stored_eeasisss.py). The release check
writes the stored data of each of these slabs anew with the real
eeasisss, as by the regeneration command, and compares it with the
stored one. This takes long (Al2O3/NiAl(111) about 13 min on one
core), so it only runs with --release. The other tests, in the
default tier, check the tolerance of the comparison, the tree in
which the release check runs eeasisss, that the tier tables list
the mocked slabs, and the regeneration and the release check with
eeasisss replaced by the stored outputs of one slab.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-25'
__license__ = 'GPLv3+'

import shutil
import subprocess
from types import SimpleNamespace
import zipfile

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from ...harness import tiers
from . import stored_eeasisss

_FIXTURE = 'run_phaseshift'  # The fixture that uses the stored data
_WINDOWS_EXECUTABLE = 'eeasisss.exe'  # What psgen runs on Windows
_CASE_ID = 'poscar_fe3o4_001_cod'  # Of MOCKED_CASES, little stored data
_STORED_DATA = stored_eeasisss.STORED_PATH / _CASE_ID


@pytest.mark.release
@parametrize('case_id', stored_eeasisss.MOCKED_CASES)
def test_stored_data_up_to_date(case_id, tensorleed_path, tmp_path):
    """Check that the real eeasisss gives the stored data of a slab."""
    stored_eeasisss.check_stored_data(case_id, tensorleed_path, tmp_path)


def test_real_tree_on_windows(tmp_path, mocker):
    """Check that the copied tree has the executable psgen runs."""
    mocker.patch.object(stored_eeasisss, 'os',
                        SimpleNamespace(name=stored_eeasisss.WINDOWS))
    real_parent = tmp_path / 'real'
    real_parent.mkdir()
    real_tree = stored_eeasisss.make_stub_eeasisss_tree(real_parent)
    tree = stored_eeasisss.copy_real_tree(tmp_path, real_tree)
    assert (tree / _WINDOWS_EXECUTABLE).is_file()


def test_tier_tables_list_mocked_cases():
    """Check that tiers.py has the mocked and real ids of the slabs."""
    case_ids = set(stored_eeasisss.MOCKED_CASES)
    mocked_ids = {case_id + stored_eeasisss.MOCKED_SUFFIX
                  for case_id in case_ids}
    assert set(tiers.MOCKED_CASES[_FIXTURE]) == mocked_ids
    assert set(tiers.RELEASE_CASES[_FIXTURE]) == case_ids


class TestFirstMismatch:
    """Tests for the tolerance with which written data is compared."""

    # Excerpts of the formats of PS.r.* files and of PHASESHIFTS
    _stored = """\
 17  -9.70   -2.99 PS.r.14.100   stored-input 260101-000000
    20.0 -0.1947  0.2808  1.2E-05  0.0000
-0.6222-0.1719-0.1963 0.0150
"""
    _within_tolerance = {
        'identical': _stored,
        'other whitespace': _stored.replace('    20.0', ' 20.0'),
        'up': _stored.replace('0.2808', '0.2958'),
        'down': _stored.replace('0.2808', '0.2658'),
        'at the tolerance': _stored.replace('0.2808', '0.3008'),
        'in packed fields': _stored.replace('-0.1719', '-0.1869'),
        'with exponent': _stored.replace('1.2E-05', '9.9E-05'),
        'Fortran exponent': _stored.replace('1.2E-05', '1.2D-05'),
        'sign of zero': _stored.replace(' 0.0000', '-0.0000'),
        }
    _beyond_tolerance = {
        'up': _stored.replace('0.2808', '0.3009'),
        'down': _stored.replace('0.2808', '0.2607'),
        'in packed fields': _stored.replace('-0.1719', '-0.1920'),
        'with exponent': _stored.replace('1.2E-05', '1.2E-01'),
        'other name': _stored.replace('PS.r.14.100', 'PS.r.14.101'),
        'other integer': _stored.replace(' 17 ', ' 18 '),
        'number for name': _stored.replace('stored-input', '0.1234'),
        'token missing': _stored.replace(' 0.0150', ''),
        'token added': _stored.replace('0.0150', '0.0150 0.0000'),
        'packed field missing': _stored.replace('-0.1719-0.1963', '-0.1719'),
        'fewer decimals': _stored.replace('0.2808', '0.28'),
        'more decimals': _stored.replace('0.0150', '0.01509'),
        }

    @parametrize('written',
                 _within_tolerance.values(),
                 ids=tuple(_within_tolerance))
    def test_mismatch_within_tolerance(self, written):
        """Check that numbers within PHASESHIFTS_TOLERANCE match."""
        assert stored_eeasisss.first_mismatch(self._stored, written) is None

    @parametrize('written',
                 _beyond_tolerance.values(),
                 ids=tuple(_beyond_tolerance))
    def test_mismatch_beyond_tolerance(self, written):
        """Check that larger or non-numeric differences are reported."""
        assert stored_eeasisss.first_mismatch(self._stored, written)


def _archive_contents(folder):
    """Return (name, bytes) of the files in the raw-output archive.

    Unlike stored_eeasisss._archive_names, keep the order of the files
    and their bytes, which the regeneration must reproduce exactly.
    """
    archive_path = folder / stored_eeasisss.RAW_OUTPUT_ARCHIVE
    with zipfile.ZipFile(archive_path) as archive:
        return [(name, archive.read(name)) for name in archive.namelist()]


def _assert_same_data(written, stored):
    """Check that the data in folder `written` is that in `stored`."""
    for name in (stored_eeasisss.INPUT_NAME, stored_eeasisss.REFERENCE):
        assert (written / name).read_bytes() == (stored / name).read_bytes()
    assert _archive_contents(written) == _archive_contents(stored)


@fixture(name='fake_eeasisss')
def fixture_fake_eeasisss(mocker):
    """Make subprocess.run 'produce' the stored outputs of _CASE_ID.

    The regeneration replaces the subprocess module seen by psgen
    with one whose run function runs eeasisss via subprocess.run.
    Patching subprocess.run replaces the real eeasisss there.
    """
    return mocker.patch.object(
        stored_eeasisss.subprocess,
        'run',
        side_effect=stored_eeasisss.produce_stored_outputs(_STORED_DATA),
        )


@fixture(name='stored_copy')
def fixture_stored_copy(tmp_path, mocker):
    """Return a copy of the stored data of _CASE_ID, used as stored."""
    stored_path = tmp_path / 'stored'
    copy = stored_path / _CASE_ID
    shutil.copytree(_STORED_DATA, copy)
    mocker.patch.object(stored_eeasisss, 'STORED_PATH', stored_path)
    return copy


class TestRegenerate:
    """Tests for the regeneration of the stored data."""

    def test_regenerate_in_place(self,
                                 fake_eeasisss,
                                 stored_copy,
                                 stub_eeasisss_tree):
        """Check that regeneration overwrites a case's stored data."""
        shutil.rmtree(stored_copy)
        stored_eeasisss.regenerate(_CASE_ID, stub_eeasisss_tree)
        fake_eeasisss.assert_called_once()
        _assert_same_data(stored_copy, _STORED_DATA)

    def test_regenerate_eeasisss_fails(self,
                                       stub_eeasisss_tree,
                                       tmp_path,
                                       mocker):
        """Check that regeneration stops if eeasisss fails."""
        mocker.patch.object(
            stored_eeasisss.subprocess,
            'run',
            return_value=subprocess.CompletedProcess('eeasisss',
                                                     1,
                                                     '',
                                                     'boom'),
            )
        with pytest.raises(RuntimeError, match='eeasisss failed:\nboom'):
            stored_eeasisss.regenerate(_CASE_ID,
                                       stub_eeasisss_tree,
                                       tmp_path / 'store')

    @parametrize(case_ids=((), (_CASE_ID,)))
    def test_main(self, case_ids, mocker):
        """Check which cases the regeneration command regenerates."""
        get_tree = mocker.patch.object(stored_eeasisss, 'get_tensorleed_path')
        regenerate = mocker.patch.object(stored_eeasisss, 'regenerate')
        stored_eeasisss.main(list(case_ids))
        expected = case_ids or stored_eeasisss.MOCKED_CASES
        assert regenerate.call_args_list == [
            mocker.call(case_id, get_tree.return_value)
            for case_id in expected
            ]


class TestCheckStoredData:
    """Tests for the release check of the stored data."""

    _added_output = 'PS.r.99.1'  # Not among the stored raw outputs
    _encoding = stored_eeasisss._ENCODING  # pylint: disable=protected-access
    _written_number = '-10.33'  # First number of PHASESHIFTS and PS.r.*
    _edited_number = '-10.36'   # The same, beyond the tolerance

    @staticmethod
    def _write_archive(folder, contents):
        """Write (name, bytes) `contents` as the raw-output archive."""
        archive_path = folder / stored_eeasisss.RAW_OUTPUT_ARCHIVE
        with zipfile.ZipFile(archive_path, 'w') as archive:
            for name, file_contents in contents:
                archive.writestr(name, file_contents)

    def _edit_input(self, stored):
        """Append a line to the stored eeasisss input."""
        stored_input = stored / stored_eeasisss.INPUT_NAME
        with stored_input.open('a', encoding=self._encoding) as file:
            file.write('edited\n')
        return f'{stored_eeasisss.INPUT_NAME} differs from the stored one'

    def _edit_phaseshifts(self, stored):
        """Change a stored PHASESHIFTS number beyond tolerance."""
        phaseshifts = stored / stored_eeasisss.REFERENCE
        text = phaseshifts.read_text(encoding=self._encoding)
        phaseshifts.write_text(text.replace(self._written_number,
                                            self._edited_number,
                                            1),
                               encoding=self._encoding)
        return (f"{stored_eeasisss.REFERENCE}: line 1: "
                f"'{self._written_number}' instead of '{self._edited_number}'")

    def _add_raw_output(self, stored):
        """Add to the stored archive a raw output eeasisss lacks."""
        archive_path = stored / stored_eeasisss.RAW_OUTPUT_ARCHIVE
        with zipfile.ZipFile(archive_path, 'a') as archive:
            archive.writestr(self._added_output, '')
        return f'{self._added_output}: not written'

    def _remove_raw_output(self, stored):
        """Remove the last raw output from the stored archive."""
        *kept, (removed, _) = _archive_contents(stored)
        self._write_archive(stored, kept)
        return f'{removed}: not among the stored files'

    def test_check_stored_data(self,
                               fake_eeasisss,
                               stub_eeasisss_tree,
                               tmp_path):
        """Check that the release check passes for the same data."""
        stored_eeasisss.check_stored_data(_CASE_ID,
                                          stub_eeasisss_tree,
                                          tmp_path)
        fake_eeasisss.assert_called_once()
        _assert_same_data(tmp_path / _CASE_ID, _STORED_DATA)

    def test_raw_output_values_ignored(self,
                                       fake_eeasisss,
                                       stored_copy,
                                       stub_eeasisss_tree,
                                       tmp_path):
        """Check that the values of the raw outputs are not compared."""
        (name, contents), *kept = _archive_contents(stored_copy)
        edited = contents.decode(self._encoding).replace(self._written_number,
                                                         self._edited_number,
                                                         1)
        assert edited != contents.decode(self._encoding)
        self._write_archive(stored_copy,
                            [(name, edited.encode(self._encoding)), *kept])
        stored_eeasisss.check_stored_data(_CASE_ID,
                                          stub_eeasisss_tree,
                                          tmp_path)
        fake_eeasisss.assert_called_once()

    # The edits are the functions defined above, called with self
    @parametrize(edit=(_edit_input,
                       _edit_phaseshifts,
                       _add_raw_output,
                       _remove_raw_output))
    def test_check_stored_data_fails(self,
                                     edit,
                                     fake_eeasisss,
                                     stored_copy,
                                     stub_eeasisss_tree,
                                     tmp_path):
        """Check that the release check fails if the data differs."""
        expected = edit(self, stored_copy)
        with pytest.raises(pytest.fail.Exception) as exc_info:
            stored_eeasisss.check_stored_data(_CASE_ID,
                                              stub_eeasisss_tree,
                                              tmp_path)
        fake_eeasisss.assert_called_once()
        assert expected in str(exc_info.value)
