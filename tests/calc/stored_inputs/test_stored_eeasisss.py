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
_ADDED_OUTPUT = 'PS.r.99.1'  # Not among the stored raw outputs
_ENCODING = stored_eeasisss._ENCODING  # pylint: disable=protected-access
_WRITTEN_NUMBER = '-10.33'  # First number of PHASESHIFTS and PS.r.*
_EDITED_NUMBER = '-10.35'   # The same, beyond the tolerance
_STORED_DATA = stored_eeasisss.STORED_PATH / _CASE_ID

# Excerpts of the formats of PS.r.* files and of PHASESHIFTS
_STORED = """\
 17  -9.70   -2.99 PS.r.14.100   stored-input 260101-000000
    20.0 -0.1947  0.2808  1.2E-05  0.0000
-0.6222-0.1719-0.1963 0.0150
"""
_WITHIN_TOLERANCE = {
    'identical': _STORED,
    'other whitespace': _STORED.replace('    20.0', ' 20.0'),
    'one unit up': _STORED.replace('0.2808', '0.2809'),
    'one unit down': _STORED.replace('0.2808', '0.2807'),
    'one unit in packed fields': _STORED.replace('-0.1719', '-0.1720'),
    'one unit with exponent': _STORED.replace('1.2E-05', '1.3E-05'),
    'Fortran exponent': _STORED.replace('1.2E-05', '1.2D-05'),
    'sign of zero': _STORED.replace(' 0.0000', '-0.0000'),
    }
_BEYOND_TOLERANCE = {
    'two units': _STORED.replace('0.2808', '0.2810'),
    'few units in packed fields': _STORED.replace('-0.1719', '-0.1722'),
    'few units with exponent': _STORED.replace('1.2E-05', '1.5E-05'),
    'other name': _STORED.replace('PS.r.14.100', 'PS.r.14.101'),
    'other integer': _STORED.replace(' 17 ', ' 18 '),
    'number for name': _STORED.replace('stored-input', '0.1234'),
    'token missing': _STORED.replace(' 0.0150', ''),
    'token added': _STORED.replace('0.0150', '0.0150 0.0000'),
    'packed field missing': _STORED.replace('-0.1719-0.1963', '-0.1719'),
    'fewer decimals': _STORED.replace('0.2808', '0.28'),
    'more decimals': _STORED.replace('0.0150', '0.01509'),
    }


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


@parametrize('written',
             _WITHIN_TOLERANCE.values(),
             ids=tuple(_WITHIN_TOLERANCE))
def test_mismatch_within_tolerance(written):
    """Check that numbers off by one unit in the last digit match."""
    assert stored_eeasisss.first_mismatch(_STORED, written) is None


@parametrize('written',
             _BEYOND_TOLERANCE.values(),
             ids=tuple(_BEYOND_TOLERANCE))
def test_mismatch_beyond_tolerance(written):
    """Check that larger or non-numeric differences are reported."""
    assert stored_eeasisss.first_mismatch(_STORED, written)


def _archive_contents(folder):
    """Return (name, bytes) of the files in the raw-output archive.

    Unlike stored_eeasisss._read_archive, keep the order of the files
    and their bytes, which the regeneration must reproduce exactly.
    """
    archive_path = folder / stored_eeasisss.RAW_OUTPUT_ARCHIVE
    with zipfile.ZipFile(archive_path) as archive:
        return [(name, archive.read(name)) for name in archive.namelist()]


def _write_archive(folder, contents):
    """Replace the raw-output archive with (name, bytes) `contents`."""
    archive_path = folder / stored_eeasisss.RAW_OUTPUT_ARCHIVE
    with zipfile.ZipFile(archive_path, 'w') as archive:
        for name, file_contents in contents:
            archive.writestr(name, file_contents)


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


def test_regenerate_in_place(fake_eeasisss,
                             stored_copy,
                             stub_eeasisss_tree):
    """Check that regeneration overwrites the stored data of a case."""
    shutil.rmtree(stored_copy)
    stored_eeasisss.regenerate(_CASE_ID, stub_eeasisss_tree)
    fake_eeasisss.assert_called_once()
    _assert_same_data(stored_copy, _STORED_DATA)


def test_regenerate_eeasisss_fails(stub_eeasisss_tree, tmp_path, mocker):
    """Check that regeneration stops if eeasisss fails."""
    mocker.patch.object(
        stored_eeasisss.subprocess,
        'run',
        return_value=subprocess.CompletedProcess('eeasisss', 1, '', 'boom'),
        )
    with pytest.raises(RuntimeError, match='eeasisss failed:\nboom'):
        stored_eeasisss.regenerate(_CASE_ID,
                                   stub_eeasisss_tree,
                                   tmp_path / 'store')


@parametrize(case_ids=((), (_CASE_ID,)))
def test_main(case_ids, mocker):
    """Check which cases the regeneration command regenerates."""
    get_tree = mocker.patch.object(stored_eeasisss, 'get_tensorleed_path')
    regenerate = mocker.patch.object(stored_eeasisss, 'regenerate')
    stored_eeasisss.main(list(case_ids))
    regenerated = [call.args for call in regenerate.call_args_list]
    expected = case_ids or stored_eeasisss.MOCKED_CASES
    assert regenerated == [(case_id, get_tree.return_value)
                           for case_id in expected]


def test_check_stored_data(fake_eeasisss, stub_eeasisss_tree, tmp_path):
    """Check that the release check passes if the data is the same."""
    stored_eeasisss.check_stored_data(_CASE_ID, stub_eeasisss_tree, tmp_path)
    fake_eeasisss.assert_called_once()
    _assert_same_data(tmp_path / _CASE_ID, _STORED_DATA)


def _edit_input(stored):
    """Append a line to the stored eeasisss input."""
    stored_input = stored / stored_eeasisss.INPUT_NAME
    with stored_input.open('a', encoding=_ENCODING) as file:
        file.write('edited\n')
    return f'{stored_eeasisss.INPUT_NAME} differs from the stored one'


def _edit_phaseshifts(stored):
    """Change a number in the stored PHASESHIFTS beyond tolerance."""
    phaseshifts = stored / stored_eeasisss.REFERENCE
    text = phaseshifts.read_text(encoding=_ENCODING)
    phaseshifts.write_text(text.replace(_WRITTEN_NUMBER, _EDITED_NUMBER, 1),
                           encoding=_ENCODING)
    return (f"{stored_eeasisss.REFERENCE}: line 1: '{_WRITTEN_NUMBER}' "
            f"instead of '{_EDITED_NUMBER}'")


def _edit_raw_output(stored):
    """Change a number in the first raw output beyond tolerance."""
    (name, contents), *kept = _archive_contents(stored)
    edited = contents.decode(_ENCODING).replace(_WRITTEN_NUMBER,
                                                _EDITED_NUMBER,
                                                1)
    _write_archive(stored, [(name, edited.encode(_ENCODING)), *kept])
    return f"{name}: line 1: '{_WRITTEN_NUMBER}' instead of '{_EDITED_NUMBER}'"


def _add_raw_output(stored):
    """Add a raw output to the stored archive, which eeasisss lacks."""
    archive_path = stored / stored_eeasisss.RAW_OUTPUT_ARCHIVE
    with zipfile.ZipFile(archive_path, 'a') as archive:
        archive.writestr(_ADDED_OUTPUT, '')
    return f'{_ADDED_OUTPUT}: not written'


def _remove_raw_output(stored):
    """Remove the last raw output from the stored archive."""
    *kept, (removed, _) = _archive_contents(stored)
    _write_archive(stored, kept)
    return f'{removed}: not among the stored files'


@parametrize(edit=(_edit_input,
                   _edit_phaseshifts,
                   _edit_raw_output,
                   _add_raw_output,
                   _remove_raw_output))
def test_check_stored_data_fails(edit,
                                 fake_eeasisss,
                                 stored_copy,
                                 stub_eeasisss_tree,
                                 tmp_path):
    """Check that the release check fails if the data differs."""
    expected = edit(stored_copy)
    with pytest.raises(pytest.fail.Exception) as exc_info:
        stored_eeasisss.check_stored_data(_CASE_ID,
                                          stub_eeasisss_tree,
                                          tmp_path)
    fake_eeasisss.assert_called_once()
    assert expected in str(exc_info.value)
