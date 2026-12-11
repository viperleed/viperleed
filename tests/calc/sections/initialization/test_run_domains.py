"""Tests for a multi-domain execution of section initialization."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2025-02-07'
__license__ = 'GPLv3+'

import shutil

import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.constants import DEFAULT_OUT
from viperleed.calc.constants import DEFAULT_SUPP
from viperleed.calc.constants import DEFAULT_TENSORS
from viperleed.calc.constants import LOG_PREFIX
from viperleed.calc.constants import ORIGINAL_INPUTS_DIR_NAME
from viperleed.calc.files import parameters
from viperleed.calc.files.tenserleed import CURRENT_TL_VERSION
from viperleed.calc.lib.string_utils import strip_comments
from viperleed.calc.sections import initialization as _init_module

from ....helpers import filesystem_to_dict
from ..conftest import DomainsCalcFilesSetup
from .test_run_one_domain import TestInitialization as _TestBasic


class TestInitializationDomains:
    """Collection of tests for running the initialization for DOMAINS."""

    def check_path_contains(self, path_tree, expect_contents):
        """Check that all `expect_contents` are in `path_tree`."""
        for name, contents in expect_contents.items():
            assert name in path_tree
            if isinstance(contents, str):
                assert path_tree[name] == contents
            else:
                self.check_path_contains(path_tree[name], contents)

    def test_beamlist_copied(self, init_domains):
        """Check that domain folders have copies of main BEAMLIST."""
        main_beamlist = (init_domains.work_path/'BEAMLIST').read_text()
        for domain in init_domains.work_domains.values():
            domain_beamlist = (domain/'BEAMLIST').read_text()
            assert domain_beamlist == main_beamlist

    def test_domain_directories_created(self, init_domains):
        """Check that work contains the right domain directories."""
        assert len(init_domains.src_folders) == len(init_domains.work_domains)

    def test_domain_output_copied(self, init_domains):
        """Check that the results of the main calculation are copied back."""
        # NB: Not actually copied back, since we only run_calc
        manifest = init_domains.read_manifest()
        for domain_path in init_domains.work_domains.values():
            assert f'{domain_path.name}/{DEFAULT_SUPP}' in manifest
            assert f'{domain_path.name}/{DEFAULT_OUT}' in manifest

    def test_domain_paths_edited(self, init_domains):
        """Check that the PARAMETERS file was updated with the new paths."""
        out_path = init_domains.work_path/DEFAULT_OUT
        param_out = out_path/'PARAMETERS'
        edited_assignments = parameters.read(param_out).readParams['DOMAIN']
        edited = {a.values_str for a in edited_assignments}
        work_paths = (f'./{p.name}' for p in init_domains.work_domains.values())
        assert all(new_path in edited for new_path in work_paths)

    def test_ivbeams_generated(self, init_domains):
        """Check that domain folders contain copies of the main IVBEAMS."""
        main_ivbeams = (init_domains.work_path/'IVBEAMS').read_text()
        for domain in init_domains.work_domains.values():
            if (domain/DEFAULT_TENSORS).exists():
                continue   # IVBEAMS copied from tensor
            domain_ivbeams = (domain/'IVBEAMS').read_text()
            assert domain_ivbeams == main_ivbeams

    def test_main_output_copied(self, init_domains, re_match):
        """Check that the results of the main calculation are copied back."""
        # NB: Not actually copied back, since we only run_calc
        manifest = init_domains.read_manifest()
        assert any(re_match(rf'{LOG_PREFIX}', line) for line in manifest)
        assert DEFAULT_SUPP in manifest
        assert DEFAULT_OUT in manifest

    def test_original_inputs_copied(self, init_domains):
        """Check that all original_inputs were copied correctly."""
        # Prepare the contents that we expect
        test_src = next(p for p in init_domains.input_files_paths
                        # pylint: disable-next=magic-value-comparison
                        if p.name == 'initialization')
        original_inputs = filesystem_to_dict(test_src)
        expect_original_inputs = {
            # The ones in root
            DEFAULT_SUPP: {
                ORIGINAL_INPUTS_DIR_NAME: {f: c
                                           for f, c in original_inputs.items()
                                           if isinstance(c, str)},
                },
            }
        # And the ones in each domain folder
        for src_path, domain_folder in init_domains.work_domains.items():
            expect_original_inputs[domain_folder.name] = {
                DEFAULT_SUPP: {
                    ORIGINAL_INPUTS_DIR_NAME: original_inputs[src_path],
                    },
                }
        work_tree = filesystem_to_dict(init_domains.work_path)
        self.check_path_contains(work_tree, expect_original_inputs)

    def test_parameters_inherited(self, init_domains):
        """Ensure that domain PARAMETERS are updated from the main ones."""
        updated_params = (
            'THEO_ENERGIES',
            'BEAM_INCIDENCE',
            # There would also be LMAX for TL_VERSION <= 1.6.0
            )
        for domain in init_domains.work_domains.values():
            params_lines = [
                line for line in (domain/'PARAMETERS').read_text().splitlines()
                if strip_comments(line)
                ]
            for updated in updated_params:
                assert any(line for line in params_lines if updated in line)

    def test_phaseshifts_generated(self, init_domains):
        """Check that PHASESHIFTS files were generated in the right places."""
        def _collect_ps_firstline(tree):
            first_line_only = {}
            for folder, files in tree.items():
                try:
                    ps_contents = files['PHASESHIFTS']
                except (KeyError, TypeError):
                    continue
                first, *_ = ps_contents.splitlines()
                # skip the comment at the end, convert to numbers
                *items, _ = first.split()
                first_line_only[folder] = (int(items[0]),
                                           *(float(i) for i in items[1:]))
            return first_line_only

        # Collect the expected file contents. Keeping the first
        # line should be enough to identify different elements.
        expected_ps = _collect_ps_firstline(
            filesystem_to_dict(
                init_domains.test_path/'_expect/work'
                )
            )
        work_ps = _collect_ps_firstline(
            filesystem_to_dict(init_domains.work_path)
            )
        for folder, expect in expected_ps.items():
            assert work_ps[folder] == pytest.approx(expect)

    def test_successful_run(self, init_domains):
        """Check that initialization exits without errors."""
        _TestBasic.test_successful_run(self, init_domains)


_MAIN_RUN_WIDE = '''
PHASESHIFT_EPS = 0.05
BULKDOUBLING_EPS = 0.002
V0_REAL = {}
'''
_OWN_V0_REAL = {  # Resolved from the PHASESHIFTS of each domain
    'Ag': [-10.85, 0.0, -67.85, 13.74],
    'Bi': [-13.04, -0.03, -93.59, 18.72],
    }
_DOMAIN_DIRS = {'Ag': 'silver', 'Bi': 'bismuth'}
# Main V0_REAL, expected domain V0_REAL, whether domains have their
# own PHASESHIFTS. The domain PHASESHIFTS are otherwise generated,
# and their first line then does not come from V0_REAL.
_MAIN_V0_REAL = {
    'explicit': ('RUNDGREN -9 -60 20 50',
                 {name: [-9.0, -60.0, 20.0, 50.0] for name in _OWN_V0_REAL},
                 True),
    'default': ('default', _OWN_V0_REAL, False),
    }
_LMAX_MAX = {'Ag': 14, 'Bi': 15}  # With PHASESHIFT_EPS = 0.05


def _read_ps_firstline(ps_firstline):
    """Return the four V0_REAL values in a PHASESHIFTS first line."""
    _, *v0_real = ps_firstline.split()[:5]
    return [float(v) for v in v0_real]


@fixture(name='inherited_domains', scope='class')
@parametrize(case=tuple(_MAIN_V0_REAL.values()), ids=tuple(_MAIN_V0_REAL))
def fixture_inherited_domains(case, tmp_path_factory, tensorleed_path):
    """Return a setup, and the domains, after initialization.

    The main PARAMETERS gives only run-wide parameters (and no
    values for the domains) in addition to those of the test data.
    """
    main_v0_real, expect_v0_real, domains_have_ps = case
    setup = DomainsCalcFilesSetup(
        surface_dir='silver_and_bismuth',
        tmp_test_path=tmp_path_factory.mktemp('inherit_run_wide'),
        required_files=['PHASESHIFTS'],
        copy_dirs=['initialization'],
        )
    for path in (setup.test_path, setup.work_path):
        with (path/'PARAMETERS').open('a', encoding='utf-8') as params:
            params.write(_MAIN_RUN_WIDE.format(main_v0_real))
        if not domains_have_ps:
            continue
        for domain_dir in _DOMAIN_DIRS.values():
            shutil.copy2(setup.test_path/'_expect/work'/domain_dir
                         /'PHASESHIFTS',
                         path/domain_dir/'PHASESHIFTS')

    domains = []
    # pylint: disable-next=protected-access
    original = _init_module._run_initialization_for_domain

    def _collect_domain(domain, main_rpars):
        original(domain, main_rpars)
        domains.append(domain)

    with pytest.MonkeyPatch.context() as patcher:
        patcher.setattr(_init_module, '_run_initialization_for_domain',
                        _collect_domain)
        setup.run_calc_from_setup(
            source=tensorleed_path,
            preset_params={'RUN': [0], 'TL_VERSION': CURRENT_TL_VERSION},
            )
    assert not setup.failed
    return setup, {d.name: d for d in domains}, expect_v0_real


class TestDomainsInheritRunWide:
    """Tests for domains inheriting run-wide parameters from main."""

    def test_values_reach_domains(self, inherited_domains):
        """Check the values that domain inputs end up with."""
        _, domains, expect_v0_real = inherited_domains
        assert set(domains) == set(_LMAX_MAX)
        for name, domain in domains.items():
            rpars = domain.rpars
            assert rpars.V0_REAL == pytest.approx(expect_v0_real[name])
            assert rpars.PHASESHIFT_EPS == 0.05
            assert rpars.BULKDOUBLING_EPS == 0.002
            assert rpars.LMAX.max == _LMAX_MAX[name]

    def test_v0_real_in_phaseshifts(self, inherited_domains):
        """Check the first line of domain PHASESHIFTS for V0_REAL."""
        _, domains, expect_v0_real = inherited_domains
        for name, domain in domains.items():
            expect = pytest.approx(expect_v0_real[name], abs=0.006)
            on_disk = (domain.workdir/'PHASESHIFTS').read_text('utf-8')
            first_line, *_ = on_disk.splitlines()
            assert _read_ps_firstline(first_line) == expect
            in_rpars = domain.rpars.phaseshifts_firstline
            assert _read_ps_firstline(in_rpars) == expect

    def test_original_inputs_untouched(self, inherited_domains):
        """Check that original_inputs holds the user's PARAMETERS."""
        setup, *_ = inherited_domains
        source = setup.input_files_paths[0]
        for src, domain_work in setup.work_domains.items():
            stored = (domain_work/DEFAULT_SUPP/ORIGINAL_INPUTS_DIR_NAME
                      /'PARAMETERS').read_text(encoding='utf-8')
            assert stored == (source/src/'PARAMETERS').read_text('utf-8')
            assert 'inherited' not in stored

    def test_notes_in_domain_parameters(self, inherited_domains):
        """Check that PARAMETERS of domains notes inherited values."""
        setup, *_ = inherited_domains
        for domain_work in setup.work_domains.values():
            text = (domain_work/'PARAMETERS').read_text(encoding='utf-8')
            for param in ('V0_REAL', 'PHASESHIFT_EPS', 'BULKDOUBLING_EPS'):
                assert f'! {param} = ' in text
