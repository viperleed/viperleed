"""Tests for the input files of a reference calculation.

The files written by viperleed.calc.sections.refcalc and
viperleed.calc.files.iorefcalc are compared to stored references, for
each version group of TensErLEED (see conftest.py). Neither a
TensErLEED tree nor a compiler is needed: the execution is suppressed
after the input files are written.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-11'
__license__ = 'GPLv3+'

from unittest import mock

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.sections import refcalc

from . import cases_stored_inputs
from .cases_stored_inputs import REFCALC
from .conftest import REFCALC_GROUPS
from .conftest import copy_case_state
from .conftest import group_case_domains
from .conftest import reference_group
from .conftest import reference_params

PARAM_FILE = 'refcalc-PARAM'
FIN_FILE = 'refcalc-FIN'
PHASESHIFTS = 'PHASESHIFTS'
# PHASESHIFTS is an input that refcalc-FIN contains verbatim. It is
# stored as a placeholder, rather than copied to each reference.
PHASESHIFTS_PLACEHOLDER = (
    f'<{PHASESHIFTS}: verbatim copy of the work-dir {PHASESHIFTS}>\n'
    )
# TensErLEED v1.7.0 and later have no muftin.f to compile, v1.7.3
# and later do not use an AUXBEAMS file
_FILES = ('AUXLATGEO', 'AUXNONSTRUCT', 'AUXGEO', 'BEAMLIST', FIN_FILE,
          PARAM_FILE)
FILES_BY_GROUP = {
    '1.6.0-1.6.1': (*_FILES, 'AUXBEAMS', 'muftin.f'),
    '1.7.3-': _FILES,
    # No reference for PARAM: ref-calc reads the sizes from FIN
    '3.0.0': tuple(name for name in _FILES if name != PARAM_FILE),
    }
assert set(FILES_BY_GROUP) == {reference_group(group)
                               for group in REFCALC_GROUPS}


def _file_names(group, _):
    """Return the names of the reference files of a group."""
    return FILES_BY_GROUP[reference_group(group)]


PARAMS = reference_params(REFCALC, _file_names, REFCALC_GROUPS)


@fixture(scope='session', name='refcalc_folder')
def factory_refcalc_folder(initialized_case,
                           tmp_path_factory):
    """Return a function that writes the refcalc inputs (cached).

    Check that refcalc needs neither a TensErLEED tree nor a compiler.
    """
    cache = {}

    def _write(group, inputs, domain):
        key = group, inputs, domain
        if key in cache:
            return cache[key]
        initialized = initialized_case(inputs, group)
        slab, rpars, source = initialized.domains[domain]
        folder = tmp_path_factory.mktemp('refcalc')
        slab, rpars = copy_case_state(source, folder, slab, rpars)
        rpars.SUPPRESS_EXECUTION = True
        patch_tensorleed = mock.patch.object(rpars,
                                             'get_tenserleed_directory')
        patch_compiler = mock.patch.object(rpars, 'getFortranComp')
        with patch_tensorleed as get_tensorleed, \
                patch_compiler as get_compiler, \
                execute_in_dir(folder):
            refcalc.refcalc(slab, rpars)
        get_tensorleed.assert_not_called()
        get_compiler.assert_not_called()
        cache[key] = folder
        return folder
    return _write


@fixture(name='written_and_reference')
@parametrize('group,inputs,domain,ref_name,name', PARAMS)
# pylint: disable-next=too-many-arguments,too-many-positional-arguments
def fixture_written_and_reference(group, inputs, domain, ref_name, name,
                                  refcalc_folder, data_path):
    """Return a written file and its reference.

    Preparing the inputs (once per case) happens in this fixture, so
    that the time of the test itself is that of the comparison.
    """
    reference = (data_path / 'stored_inputs/refcalc' / ref_name
                 / reference_group(group) / name)
    return refcalc_folder(group, inputs, domain) / name, reference


def _with_phaseshifts_placeholder(fin_file, tmp_path):
    """Return a copy of `fin_file` with PHASESHIFTS as a placeholder."""
    phaseshifts = (fin_file.parent / PHASESHIFTS).read_text(encoding='utf-8')
    if not phaseshifts.endswith('\n'):  # As in collectFIN
        phaseshifts += '\n'
    fin = fin_file.read_text(encoding='utf-8')
    assert fin.count(phaseshifts) == 1
    result = tmp_path / FIN_FILE
    result.write_text(fin.replace(phaseshifts, PHASESHIFTS_PLACEHOLDER),
                      encoding='utf-8')
    return result


def test_refcalc_input(written_and_reference, check_reference, tmp_path):
    """Check a file written for a reference calculation."""
    written, reference = written_and_reference
    if written.name == FIN_FILE:
        written = _with_phaseshifts_placeholder(written, tmp_path)
    check_reference(written, reference)


def test_no_param_file_for_prebuilt(refcalc_folder):
    """Check that no PARAM is written for prebuilt executables."""
    folder = refcalc_folder('3.0.0', cases_stored_inputs.case_ag100(), None)
    assert not (folder / PARAM_FILE).exists()


# The PHASESHIFTS of the preset cases are written by the case set-up
# itself, and have no stored input to compare with.
_STORED_PHASESHIFTS = [
    pytest.param(group,
                 inputs,
                 domain,
                 id=f'{group}-{case_id}-{domain or case_id}')
    for group, case_id, inputs, domain in group_case_domains(REFCALC,
                                                             REFCALC_GROUPS)
    if not inputs.preset
    ]


@fixture(name='phaseshifts_and_stored')
@parametrize('group,inputs,domain', _STORED_PHASESHIFTS)
def fixture_phaseshifts_and_stored(group, inputs, domain, refcalc_folder,
                                  data_path):
    """Return the work-dir PHASESHIFTS and the stored input."""
    source = data_path / inputs.source
    if domain:
        source /= domain
    written = refcalc_folder(group, inputs, domain) / PHASESHIFTS
    return written, source / PHASESHIFTS


def test_phaseshifts_is_stored_input(phaseshifts_and_stored):
    """Check that the PHASESHIFTS in refcalc-FIN is the stored input."""
    written, stored = phaseshifts_and_stored
    assert written.read_bytes() == stored.read_bytes()


@parametrize(group=tuple(REFCALC_GROUPS))
def test_mixed_inputs_as_ag100(group, refcalc_folder):
    """Check that ag100_mixed writes the refcalc inputs of ag100.

    Its VIBROCC offsets and DISPLACEMENTS only matter after a search,
    so ag100_mixed has no refcalc references of its own.
    """
    ag100 = refcalc_folder(group, cases_stored_inputs.case_ag100(), None)
    mixed = refcalc_folder(group,
                           cases_stored_inputs.case_ag100_mixed(),
                           None)
    for name in FILES_BY_GROUP[reference_group(group)]:
        written = (mixed / name).read_text(encoding='utf-8')
        assert written == (ag100 / name).read_text(encoding='utf-8'), name
