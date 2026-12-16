"""Tests for continuing a multi-domain calculation from earlier results.

Domains are given as folders that already hold Tensors (and, after a
first run, Deltas). The calculations are executed via the command-line
interface, as the files that end up in the domain folders (inputs, the
'_ori' copies, the Deltas) are handled when it copies results back.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-11-25'
__license__ = 'GPLv3+'

import re
import shutil
from zipfile import ZipFile

import numpy as np
import pytest
from pytest_cases import fixture
from pytest_cases import parametrize

from viperleed.calc.cli import ViPErLEEDCalcCLI
from viperleed.calc.constants import LOG_PREFIX
from viperleed.calc.files import tenserleed
from viperleed.calc.files.beams import readOUTBEAMS
from viperleed.calc.files.iorefcalc import readFdOut
from viperleed.calc.lib.context import execute_in_dir

from ...helpers import TEST_DATA
from ...helpers import fail_if_tl_version_missing

_DOMAINS_DATA = TEST_DATA / 'domains' / 'telluride_stacking' / 'deltas'
_DOMAIN_NAMES = ('STA', 'FAU')
_DISPLACED_DOMAIN = 'STA'

# The first atom (Te_top) of the displaced domain is moved in z by a
# small fraction of the cell, only in the POSCAR next to the Tensors,
# not in the one inside them.
_POSCAR_Z_ORIGINAL = '0.8317490832337385'
_DISPLACEMENT_FRACTION = 0.002
_POSCAR_Z_DISPLACED = (
    f'{float(_POSCAR_Z_ORIGINAL) + _DISPLACEMENT_FRACTION:.16f}'
    )
_POSCAR_SCALE = 3.834130
_POSCAR_C = 6.1237500000000002
_DISPLACEMENT_ANGSTROM = _DISPLACEMENT_FRACTION * _POSCAR_SCALE * _POSCAR_C

# A DISPLACEMENTS block that is commented out in the test data and
# activated for the second run, adding a new delta for Te_bot.
_COMMENTED_BLOCK = '!              Te_bot     z = -0.1 0.1 0.01'
_NEW_DELTA = 'DEL_2_Te_1'
_ORI_FILES = {'PARAMETERS_ori', 'POSCAR_ori', 'VIBROCC_ori'}


class _ContinuationRuns:
    """Run viperleed.calc repeatedly in the same folder with domains."""

    def __init__(self, home, tensorleed_path):
        """Prepare inputs in `home` and TensErLEED source paths."""
        self.home = home
        self.tensorleed_path = tensorleed_path
        self.exit_codes = []
        self.deltas = []  # Content of the Deltas zip of the displaced domain
        self.delta_dates = []  # Same: {member: date_time}
        self.logs = []
        self.delta_inputs = []  # Same, delta-input of the displaced domain

        shutil.copytree(_DOMAINS_DATA, home, dirs_exist_ok=True)
        poscar = home / _DISPLACED_DOMAIN / 'POSCAR'
        text = poscar.read_text()
        assert _POSCAR_Z_ORIGINAL in text
        poscar.write_text(text.replace(_POSCAR_Z_ORIGINAL,
                                       _POSCAR_Z_DISPLACED))
        self.displaced_poscar = poscar.read_text()
        with (home / 'PARAMETERS').open('a', encoding='utf-8') as params:
            params.write(f'\nTL_VERSION = {tenserleed.CURRENT_TL_VERSION}\n')

    def run(self):
        """Execute viperleed.calc in the home folder."""
        cli = ViPErLEEDCalcCLI()
        with execute_in_dir(self.home):
            self.exit_codes.append(
                cli(['--tensorleed', str(self.tensorleed_path), '-y'])
                )
        (log,) = self.home.glob(f'{LOG_PREFIX}-*.log')
        self.logs.append(log.read_text())
        self._collect_displaced_domain_results()

    def _collect_displaced_domain_results(self):
        """Store delta names and delta-input of the displaced domain."""
        root = self.home / _DISPLACED_DOMAIN
        with ZipFile(root / 'Deltas' / 'Deltas_001.zip', 'r') as archive:
            self.deltas.append(set(archive.namelist()))
            self.delta_dates.append(
                {i.filename: i.date_time for i in archive.infolist()}
                )
        self.delta_inputs.append((root / 'SUPP' / 'delta-input').read_text())

    def add_new_displacement(self):
        """Activate a further delta in the main DISPLACEMENTS file."""
        displacements = self.home / 'DISPLACEMENTS'
        text = displacements.read_text()
        assert _COMMENTED_BLOCK in text
        displacements.write_text(
            text.replace(_COMMENTED_BLOCK, _COMMENTED_BLOCK.lstrip('!'), 1)
            )


@fixture(scope='session', name='continuation')
def fixture_continuation(make_section_tempdir, tensorleed_path):
    """Return the runs: a RUN = 2, then one with a new delta."""
    fail_if_tl_version_missing(tensorleed_path, tenserleed.CURRENT_TL_VERSION)
    runs = _ContinuationRuns(
        make_section_tempdir('telluride_stacking', 'continue'),
        tensorleed_path,
        )
    runs.run()
    runs.add_new_displacement()
    runs.run()
    return runs


def _first_displacement_in_delta_input(text, delta_file):
    """Return the first z displacement of `delta_file`."""
    block = text.split(f'INPUT for new DELTA file {delta_file}:')[1]
    first = re.search(r'^\s*(-?\d+\.\d+)\s+\S+\s+\S+\s+CDISP', block, re.M)
    return float(first.group(1))


class TestContinuationInputs:
    """Inputs next to a domain's Tensors take precedence."""

    def test_runs_succeed(self, continuation):
        """Check that both calculations finished without errors."""
        assert continuation.exit_codes == [0, 0]

    def test_delta_input_uses_root_poscar(self, continuation):
        """Check that delta inputs use the root-POSCAR geometry."""
        # DISPLACEMENTS give -0.1 ... 0.1 around the root-POSCAR
        # geometry. The deltas are relative to the one in the Tensors,
        # so they are shifted by the displacement of the root POSCAR.
        first = _first_displacement_in_delta_input(
            continuation.delta_inputs[0],
            'DEL_1_Te_1',
            )
        assert first == pytest.approx(0.1 - _DISPLACEMENT_ANGSTROM, abs=1e-3)

    def test_displaced_poscar_kept_in_root(self, continuation):
        """Check the run POSCAR is the root input, plus '_ori'."""
        root = continuation.home / _DISPLACED_DOMAIN
        assert (root / 'POSCAR').read_text() == continuation.displaced_poscar
        assert (root / 'POSCAR_ori').read_text() == (
            continuation.displaced_poscar
            )

    @parametrize(domain=_DOMAIN_NAMES)
    def test_domain_root_files(self, domain, continuation):
        """Check that the domain root has single-domain-run files."""
        root = continuation.home / domain
        ori_files = {f.name for f in root.glob('*_ori')}
        assert ori_files == _ORI_FILES
        for ori in ori_files:
            assert (root / ori.replace('_ori', '')).is_file()
        assert (root / 'Tensors' / 'Tensors_001.zip').is_file()
        assert (root / 'Deltas' / 'Deltas_001.zip').is_file()


class TestContinuationDeltas:
    """A second RUN = 2 reuses the domains' Deltas, adding more."""

    def test_first_run_computed_all(self, continuation):
        """Check that the first run did not find any Deltas."""
        assert 'Unpacking Deltas' not in continuation.logs[0]

    def test_second_run_reuses_deltas(self, continuation):
        """Check that existing Deltas are found; only new computed."""
        old = len(continuation.deltas[0])
        log = continuation.logs[1]
        assert f'{old} of {old + 1} required Delta-files are already present' \
            in log
        # The other domain has no new delta
        assert 'All Delta files specified in DISPLACEMENTS are already' in log

    def test_deltas_zip_merged(self, continuation):
        """Check that the source Deltas archive has old and new."""
        first, second = continuation.deltas
        assert first < second
        assert second - first == {_NEW_DELTA}

    def test_deltas_of_first_run_not_rewritten(self, continuation):
        """Check that members of the first run keep their timestamps."""
        first, second = continuation.delta_dates
        assert first
        assert {n: second[n] for n in first} == first


# Domain sources whose results go to a Domain_<name> folder
_ZIP_DOMAIN_SOURCE = f'./{_DISPLACED_DOMAIN}/Tensors/Tensors_001.zip'
_NESTED_DOMAIN_SOURCE = f'./sub/{_DISPLACED_DOMAIN}'


@fixture(scope='session', name='zip_chain')
@parametrize(source=(_ZIP_DOMAIN_SOURCE, _NESTED_DOMAIN_SOURCE),
             ids=('zip', 'nested_folder'))
def fixture_zip_chain(source, make_section_tempdir, tensorleed_path):
    """Return the home folder after RUN = 2, then RUN = 1, then RUN = 2.

    The displaced domain is given as a Tensors archive, or as a folder
    that is not a direct subfolder of home, in the first run. Either
    way, its results go to a Domain_<name> folder. The structure of
    the domain is then changed in its results folder, which is where
    later runs continue from.
    """
    fail_if_tl_version_missing(tensorleed_path, tenserleed.CURRENT_TL_VERSION)
    is_zip = source == _ZIP_DOMAIN_SOURCE
    home = make_section_tempdir('telluride_stacking',
                                'zip_chain' if is_zip else 'nested_chain')
    shutil.copytree(_DOMAINS_DATA, home, dirs_exist_ok=True)
    if not is_zip:
        (home / 'sub').mkdir()
        (home / _DISPLACED_DOMAIN).rename(home / source)
    params = home / 'PARAMETERS'
    text = params.read_text().replace(f'DOMAIN {_DISPLACED_DOMAIN} = ./'
                                      f'{_DISPLACED_DOMAIN}\n',
                                      f'DOMAIN {_DISPLACED_DOMAIN} = '
                                      f'{source}\n')
    assert source in text
    version = tenserleed.CURRENT_TL_VERSION
    params.write_text(f'{text}\nTL_VERSION = {version}\n')

    def _run(run):
        params.write_text(re.sub(r'RUN = \S+', f'RUN = {run}',
                                 params.read_text()))
        with execute_in_dir(home):
            code = ViPErLEEDCalcCLI()(
                ['--tensorleed', str(tensorleed_path), '-y']
                )
        assert code == 0

    _run(2)
    results = home / f'Domain_{_DISPLACED_DOMAIN}'
    first_tensors = (results / 'Tensors' / 'Tensors_001.zip').is_file()
    poscar = results / 'POSCAR'
    poscar.write_text(poscar.read_text().replace(_POSCAR_Z_ORIGINAL,
                                                 _POSCAR_Z_DISPLACED))
    _run(1)
    _run(2)
    return home, first_tensors


class TestZipPathDomain:
    """Tensors go with the Deltas of a domain whose results move.

    The domain is given as a zip, or as a folder that is not a direct
    subfolder of home.
    """

    def test_tensors_in_results_after_first_run(self, zip_chain):
        """Check that the Tensors zip was copied to the results."""
        _, first_tensors = zip_chain
        assert first_tensors

    def test_new_deltas_after_structural_change(self, zip_chain):
        """Check that a new refcalc gets its own Deltas."""
        home, _ = zip_chain
        results = home / f'Domain_{_DISPLACED_DOMAIN}'
        for folder, name in (('Tensors', 'Tensors'), ('Deltas', 'Deltas')):
            found = {f.name for f in (results / folder).glob('*.zip')}
            assert found == {f'{name}_001.zip', f'{name}_002.zip'}


_MARKER = 'marker'


@fixture(scope='session', name='other_tensors_chain')
def fixture_other_tensors_chain(make_section_tempdir, tensorleed_path):
    """Return home after switching a domain to other Tensors and back.

    The displaced domain is given as a folder that is not a direct
    subfolder of home (RUN = 2), so its Tensors_001 and Deltas_001 go
    to its Domain_<name> folder. Then it is given as another Tensors
    archive (RUN = 0), with the same index as the one there, and
    finally as its Domain_<name> folder again (RUN = 2). The other
    archive is a copy of the first one with an extra member, so the
    two can be told apart.
    """
    fail_if_tl_version_missing(tensorleed_path, tenserleed.CURRENT_TL_VERSION)
    home = make_section_tempdir('telluride_stacking', 'other_tensors')
    shutil.copytree(_DOMAINS_DATA, home, dirs_exist_ok=True)
    (home / 'sub').mkdir()
    (home / _DISPLACED_DOMAIN).rename(home / _NESTED_DOMAIN_SOURCE)
    params = home / 'PARAMETERS'
    version = tenserleed.CURRENT_TL_VERSION
    params.write_text(f'{params.read_text()}\nTL_VERSION = {version}\n')

    def _run(run, source):
        text = re.sub(r'RUN = \S+', f'RUN = {run}', params.read_text())
        text = re.sub(rf'DOMAIN {_DISPLACED_DOMAIN} = \S+',
                      f'DOMAIN {_DISPLACED_DOMAIN} = {source}', text)
        params.write_text(text)
        with execute_in_dir(home):
            code = ViPErLEEDCalcCLI()(
                ['--tensorleed', str(tensorleed_path), '-y']
                )
        assert code == 0

    _run(2, _NESTED_DOMAIN_SOURCE)
    results = home / f'Domain_{_DISPLACED_DOMAIN}'
    other = home / 'other' / 'Tensors' / 'Tensors_001.zip'
    other.parent.mkdir(parents=True)
    shutil.copy2(results / 'Tensors' / 'Tensors_001.zip', other)
    with ZipFile(other, 'a') as archive:
        archive.writestr(_MARKER, _MARKER)
    _run(0, './other/Tensors/Tensors_001.zip')
    _run(2, f'./{results.name}')
    return results


def _members(archive):
    """Return the names of the members of a zip `archive`."""
    with ZipFile(archive, 'r') as zip_file:
        return set(zip_file.namelist())


class TestOtherTensorsKept:
    """Tensors handed back never replace those in Domain_<name>."""

    def test_first_tensors_unchanged(self, other_tensors_chain):
        """Check that Tensors_001 is still the one of the first run."""
        results = other_tensors_chain
        assert _MARKER not in _members(results / 'Tensors/Tensors_001.zip')

    def test_other_tensors_next_index(self, other_tensors_chain):
        """Check that the other Tensors are kept as Tensors_002."""
        results = other_tensors_chain
        assert _MARKER in _members(results / 'Tensors/Tensors_002.zip')

    def test_new_deltas_computed(self, other_tensors_chain):
        """Check that the last run computes Deltas for Tensors_002."""
        results = other_tensors_chain
        found = {f.name for f in (results / 'Deltas').glob('*.zip')}
        assert found == {'Deltas_001.zip', 'Deltas_002.zip'}


# The main energy range is narrower than that of the domain Tensors
_MAIN_THEO_ENERGIES = '49 79 3'
_FULL_RUN_DATA = _DOMAINS_DATA.parent / 'full_run'
_R_FACTOR = re.compile(r'With inner potential shift of .* R = (\d+\.\d+)')


def _prepare_full_run(home, run):
    """Copy the domain inputs to `home` for `run` on main energies."""
    shutil.copytree(_DOMAINS_DATA, home, dirs_exist_ok=True)
    for name in ('DISPLACEMENTS', 'EXPBEAMS.csv'):
        shutil.copy2(_FULL_RUN_DATA / name, home / name)
    params = home / 'PARAMETERS'
    text = re.sub(r'RUN = \S+', f'RUN = {run}', params.read_text())
    text = re.sub(r'THEO_ENERGIES = .*',
                  f'THEO_ENERGIES = {_MAIN_THEO_ENERGIES}',
                  text)
    version = tenserleed.CURRENT_TL_VERSION
    params.write_text(f'{text}\nTL_VERSION = {version}\n')


def _run_calc(home, tensorleed_path):
    """Return exit code and log of a viperleed.calc run in `home`."""
    with execute_in_dir(home):
        code = ViPErLEEDCalcCLI()(
            ['--tensorleed', str(tensorleed_path), '-y']
            )
    (log,) = home.glob(f'{LOG_PREFIX}-*.log')
    return code, log.read_text()


@fixture(scope='session', name='narrower_main_energies')
@parametrize(run=('4', '4 4'))
def fixture_narrower_main_energies(run, make_section_tempdir,
                                   tensorleed_path):
    """Return exit code and log of a domain search on a narrower range.

    The main THEO_ENERGIES are within those of the domain Tensors, so
    the domains need no new reference calculation at the first 4. The
    second 4 runs one for all domains, after the search.
    """
    fail_if_tl_version_missing(tensorleed_path, tenserleed.CURRENT_TL_VERSION)
    home = make_section_tempdir('telluride_stacking',
                                f'narrower_{run.replace(" ", "_")}')
    _prepare_full_run(home, run)
    return _run_calc(home, tensorleed_path)


class TestNarrowerMainEnergies:
    """Domains with Tensors on a wider energy range use the main one."""

    def test_success(self, narrower_main_energies):
        """Check that the calculation finished without errors."""
        code, _ = narrower_main_energies
        assert code == 0

    def test_r_factors_not_zero(self, narrower_main_energies):
        """Check that all R factors are computed on matching beams."""
        _, log = narrower_main_energies
        r_factors = [float(r) for r in _R_FACTOR.findall(log)]
        assert r_factors
        # Zero if the domain beams do not match the main BEAMLIST
        assert all(r_factors)


# Occupations below 1 of the (bulk) Au_def atoms are not handled when
# a search finds the Deltas by name; they are not needed here.
_OCCUPATION = re.compile(r'^= Occupations\n(?:.*\S.*\n)*', re.M)


@fixture(scope='session', name='search_after_delta_run')
def fixture_search_after_delta_run(make_section_tempdir, tensorleed_path):
    """Return exit codes and logs of RUN = 1-3, then 3 in one folder.

    Both are domain calculations. The first computes the Deltas in the
    work folders of the domains and hands them back to the domain
    folders. The second one starts with the Deltas only in there.
    """
    fail_if_tl_version_missing(tensorleed_path, tenserleed.CURRENT_TL_VERSION)
    home = make_section_tempdir('telluride_stacking', 'search_after_delta')
    _prepare_full_run(home, '1-3')
    for domain in _DOMAIN_NAMES:
        vibrocc = home / domain / 'VIBROCC'
        vibrocc.write_text(_OCCUPATION.sub('', vibrocc.read_text()))
    params = home / 'PARAMETERS'
    with params.open('a', encoding='utf-8') as params_file:
        params_file.write('SEARCH_MAX_GEN = 20\nSEARCH_POPULATION = 10\n')
    first_code, first_log = _run_calc(home, tensorleed_path)
    params.write_text(re.sub(r'RUN = \S+', 'RUN = 3', params.read_text()))
    second_code, second_log = _run_calc(home, tensorleed_path)
    return [first_code, second_code], [first_log, second_log]


class TestSearchAfterDeltaRun:
    """A RUN = 3 can follow a RUN = 1-3 in the same folder."""

    def test_runs_succeed(self, search_after_delta_run):
        """Check that both calculations finished without errors."""
        codes, _ = search_after_delta_run
        assert codes == [0, 0]

    def test_deltas_found(self, search_after_delta_run):
        """Check that the second run finds Deltas for the search."""
        _, logs = search_after_delta_run
        assert 'No Deltas folder/zip file' not in logs[1]
        assert 'Unpacking Deltas' in logs[1]


_TWO_BLOCKS = """\
== SEARCH z

== DOMAIN STA

       = GEO_DELTA
               Te_top     z = -0.1 0.1 0.05
               Co_def     z = -0.1 0.1 0.05

== DOMAIN FAU

       = GEO_DELTA
               Te_top     z = -0.001 0.001 0.001

== SEARCH z again

== DOMAIN STA

       = GEO_DELTA
               Te_top     z = -0.1 0.1 0.05
               Co_def     z = -0.1 0.1 0.05

== DOMAIN FAU

       = GEO_DELTA
               Te_top     z = -0.001 0.001 0.001
"""


@fixture(scope='session', name='stop_after_first_block')
def fixture_stop_after_first_block(make_section_tempdir, tensorleed_path):
    """Return exit code and log of a two-block search that must stop.

    The limit for the displacements from the reference calculation is
    so small that the result of the first DISPLACEMENTS block exceeds
    it, and the action is to stop.
    """
    fail_if_tl_version_missing(tensorleed_path, tenserleed.CURRENT_TL_VERSION)
    home = make_section_tempdir('telluride_stacking', 'stop_after_block')
    _prepare_full_run(home, '1-3')
    (home / 'DISPLACEMENTS').write_text(_TWO_BLOCKS)
    for domain in _DOMAIN_NAMES:
        vibrocc = home / domain / 'VIBROCC'
        vibrocc.write_text(_OCCUPATION.sub('', vibrocc.read_text()))
    with (home / 'PARAMETERS').open('a', encoding='utf-8') as params_file:
        params_file.write('SEARCH_MAX_GEN = 20\nSEARCH_POPULATION = 10\n'
                          'MAX_TL_DISPLACEMENT = 0.001\n'
                          'MAX_TL_DISPLACEMENT action = stop\n')
    return _run_calc(home, tensorleed_path)


class TestStopAfterFirstBlock:
    """MAX_TL_DISPLACEMENT with action stop halts a domain search."""

    def test_run_succeeds(self, stop_after_first_block):
        """Check that the calculation finished without errors."""
        code, _ = stop_after_first_block
        assert code == 0

    def test_limit_exceeded_in_domain(self, stop_after_first_block):
        """Check that the domain(s) over the limit are named."""
        _, log = stop_after_first_block
        assert re.search(
            r'Displacements exceed MAX_TL_DISPLACEMENT in domains \w+', log
            )

    def test_search_stops(self, stop_after_first_block):
        """Check that the search stops and runs only the first block."""
        _, log = stop_after_first_block
        assert (
            'Displacements exceed MAX_TL_DISPLACEMENT. Search will stop.'
            in log
            )
        assert log.count('Starting search.') == 1


# The beams of the first shell. Their order in BEAMLIST depends on the
# plane group of the first domain.
_FIRST_SHELL = (1, 0), (0, 1), (-1, 0), (1, -1), (-1, 1), (0, -1)
_NO_DISPLACEMENT = """\
== SEARCH z

== DOMAIN STA

       = GEO_DELTA
               Te_top     z = -0.001 0.001 0.001

== DOMAIN FAU

       = GEO_DELTA
               Te_top     z = -0.001 0.001 0.001
"""


def _prepare_different_plane_groups(home):
    """Copy to `home` inputs for domains with different plane groups.

    The Te_top atom of STA is moved in plane, so that its plane group
    is p1 rather than the p3m1 of FAU. FAU is the first domain.
    """
    _prepare_full_run(home, '1')
    (home / 'DISPLACEMENTS').write_text(_NO_DISPLACEMENT)
    (home / 'IVBEAMS').write_text(
        'h k\n' + ''.join(f'{h:10.6f}{k:10.6f}\n' for h, k in _FIRST_SHELL)
        )
    for domain in _DOMAIN_NAMES:
        shutil.rmtree(home / domain / 'Tensors')
        vibrocc = home / domain / 'VIBROCC'
        vibrocc.write_text(_OCCUPATION.sub('', vibrocc.read_text()))
        params = home / domain / 'PARAMETERS'
        params.write_text(params.read_text().replace('LMAX = 7-12',
                                                     'LMAX = 7'))
    poscar = home / 'STA' / 'POSCAR'
    te_top = '0.0000000000000000  0.0000000000000000  ' + _POSCAR_Z_ORIGINAL
    text = poscar.read_text()
    assert te_top in text
    poscar.write_text(text.replace(te_top, f'0.03 0.00 {_POSCAR_Z_ORIGINAL}'))
    with (home / 'PARAMETERS').open('a', encoding='utf-8') as params_file:
        params_file.write('AVERAGE_BEAMS = False\n'
                          'SEARCH_MAX_GEN = 20\nSEARCH_POPULATION = 10\n')
    _swap_domains(home)  # STA is first in the test data


def _swap_domains(home):
    """Exchange the two DOMAIN lines in the main PARAMETERS."""
    params = home / 'PARAMETERS'
    text, n_swapped = re.subn(r'(DOMAIN \w+ = .*\n)(DOMAIN \w+ = .*\n)',
                              r'\2\1',
                              params.read_text())
    assert n_swapped == 1
    params.write_text(text)


def _read_tensors_beams(root, index):
    """Return the beams stored with the Tensors of a domain."""
    archive = root / 'Tensors' / f'Tensors_{index:03d}.zip'
    with ZipFile(archive, 'r') as zip_file:
        extracted = zip_file.extract('refcalc-fd.out',
                                     root / f'fd_out_{index}')
    beams, _ = readFdOut(extracted, ampfile=None)
    return beams


@fixture(scope='session', name='swapped_domains')
def fixture_swapped_domains(make_section_tempdir, tensorleed_path):
    """Return home and log of RUN = 1, then 4 with domains swapped.

    The main order of the beams is the one of the first domain, so
    the Tensors of the first run have another order than the main one
    in the second run. The search has practically no displacements.
    """
    fail_if_tl_version_missing(tensorleed_path, tenserleed.CURRENT_TL_VERSION)
    home = make_section_tempdir('telluride_stacking', 'swapped_domains')
    _prepare_different_plane_groups(home)
    code, _ = _run_calc(home, tensorleed_path)
    assert code == 0
    _swap_domains(home)
    params = home / 'PARAMETERS'
    params.write_text(re.sub(r'RUN = \S+', 'RUN = 4', params.read_text()))
    code, log = _run_calc(home, tensorleed_path)
    assert code == 0
    return home, log


@parametrize(domain=_DOMAIN_NAMES)
class TestBeamOrderOfTensors:
    """Tensors with another beam order than main are not reused."""

    def test_new_refcalc(self, domain, swapped_domains):
        """Check that the domain got Tensors in the new order."""
        home, log = swapped_domains
        assert re.search(rf'Reference calculation required for .*{domain}.*: '
                         'Beams in Tensors are mismatched', log)
        old, new = ([b.hk for b in _read_tensors_beams(home / domain, i)]
                    for i in (1, 2))
        assert set(old) == set(new)
        assert old != new

    def test_beams_paired(self, domain, swapped_domains):
        """Check that beams of the search are those of the refcalc."""
        home, _ = swapped_domains
        refcalc = _read_tensors_beams(home / domain, 1)
        fitted = readOUTBEAMS(home / domain / 'OUT' / 'FITBEAMS.csv')
        assert len(fitted) == len(_FIRST_SHELL)
        for beam in fitted:
            (expect,) = (b for b in refcalc if b.isEqual(beam))
            energies = sorted(beam.intens)
            assert energies
            fitted_iv = np.array([beam.intens[e] for e in energies])
            expect_iv = np.array([expect.intens[e] for e in energies])
            # The right beam deviates by about 0.4%, inequivalent ones
            # by at least 7%
            assert abs(fitted_iv - expect_iv).sum() < 0.02 * expect_iv.sum()
