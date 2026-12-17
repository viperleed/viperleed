"""Tests for viperleed.calc section refcalc.

This module contains tests for an actual execution of a reference
calculation for a single-domain setup.
"""

__authors__ = (
    'Alexandra Mia Imre (@alexmiame)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-07-28'
__license__ = 'GPLv3+'

import shutil

from pytest_cases import parametrize

from viperleed.calc.files import tenserleed

from ..conftest import BaseCalcFilesSetup

# The phase shifts of one of the telluride_stacking domains are the
# only ones in the test data with L up to 18 that are not zero there.
# At 804 eV, the energy used for LMAX, their largest value at L=18
# is 0.02, i.e., well above the tight PHASESHIFT_EPS used below.
_LMAX_18_PARAMETERS = """\
THEO_ENERGIES = 800 803 3
PHASESHIFT_EPS = 0.001
"""


class TestRefCalc:
    """Test the successful outcome of a full-dynamical calculation."""

    def test_successful_run(self, refcalc_files):
        """Check that refcalc exits without errors."""
        assert refcalc_files.section_ran('refcalc')

    @parametrize(expected_file=('THEOBEAMS.csv',))
    def test_refcalc_files_present(self, refcalc_files, expected_file):
        """Ensure the expected output files were generated."""
        assert refcalc_files.expected_file_exists(expected_file)


def test_lmax_18(tensorleed_path, tmp_path):
    """Check a reference calculation with the largest possible LMAX."""
    refcalc = BaseCalcFilesSetup(
        surface_dir='domains/telluride_stacking',
        tmp_test_path=tmp_path,
        copy_dirs=['deltas/STA'],
        )
    # Replace the LMAX range and the energies with a few high energies
    # for which phase shifts above PHASESHIFT_EPS exist up to L=18.
    shutil.copy(refcalc.inputs_path/'deltas'/'IVBEAMS', refcalc.work_path)
    params_file = refcalc.work_path/'PARAMETERS'
    kept = (line for line in params_file.read_text().splitlines()
            if not line.startswith(('LMAX', 'THEO_ENERGIES')))
    params_file.write_text('\n'.join(kept) + f'\n{_LMAX_18_PARAMETERS}')

    refcalc.run_calc_from_setup(
        source=tensorleed_path,
        preset_params={'RUN': [0, 1],
                       'TL_VERSION': tenserleed.CURRENT_TL_VERSION},
        )

    assert refcalc.section_ran('refcalc')
    refcalc_param = (refcalc.work_path/'refcalc-PARAM').read_text()
    assert 'MLMAX = 18' in refcalc_param
    refcalc_fin = (refcalc.work_path/'refcalc-FIN').read_text()
    assert any(line.split()[:2] == ['18', 'LMAX']
               for line in refcalc_fin.splitlines())
