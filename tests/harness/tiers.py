"""Which tests belong to the slow and TensErLEED tiers.

Data only; the hooks that use it are in tier_marks.py.

Attributes
----------
TENSORLEED_FIXTURES : frozenset
    Names of fixtures that run, or need the sources of, TensErLEED.
MOCKED_CASES : dict
    Maps fixture names of TENSORLEED_FIXTURES to the case-id parts
    for which the fixture replaces TensErLEED by stored outputs. The
    tests that use the fixture are not marked 'tensorleed' for these
    cases. Stale entries are reported as for RELEASE_CASES.
SLOW_THRESHOLD : float
    Duration (seconds, call phase) from which a test counts as slow.
SLOW_BAND : float
    Relative margin around SLOW_THRESHOLD in which a test keeps its
    marking. A test that is not marked 'slow' is listed from
    (1 + SLOW_BAND) * SLOW_THRESHOLD, a marked one is dropped below
    (1 - SLOW_BAND) * SLOW_THRESHOLD.
SLOW_CASES : dict
    Maps tests (node-id prefix) to the cases that are marked 'slow'.
RELEASE_CASES : dict
    Maps fixture names to the case-id parts for which the tests that
    use the fixture are marked 'release'. These are TensErLEED cases
    that take long and add little over others, and only run with the
    --release option. An entry is reported as stale if tests use its
    fixture, but none has the case part. A fixture that no collected
    test uses is not checked, as this cannot be judged when running
    a subset of the suite.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-10-23'
__license__ = 'GPLv3+'

SLOW_THRESHOLD = 0.5
SLOW_BAND = 0.2

TENSORLEED_FIXTURES = frozenset((
    'run_from_ase_refcalc',
    'run_phaseshift',  # Gets tensorleed_path only for real runs
    'tensorleed_path',
    ))

# Cases of TENSORLEED_FIXTURES that need no TensErLEED, in the same
# format as RELEASE_CASES: run_phaseshift runs psgen with stored
# eeasisss outputs for the slabs that take long with the real eeasisss
# (tests/calc/stored_inputs/stored_eeasisss.py). Their real runs are
# RELEASE_CASES.
MOCKED_CASES = {
    'run_phaseshift': (
        'poscar_al2o3_nial111_mocked',
        'poscar_fe3o4_001_cod_mocked',
        'poscar_sb_si_111_mocked',
        'poscar_sto110_4x1_mocked',
        'poscar_tio2_supercell_mocked',
        ),
    }

# Cases that take about SLOW_THRESHOLD or more (call phase, serial
# run). Each test (node-id prefix) is mapped to the case-id parts,
# i.e., the '-'-separated fixture and slab names, that mark its slow
# cases. A case is listed if its call took about SLOW_THRESHOLD or
# more. A whole (test, slab) group is listed if at least 40 % of its
# cases did, or if one took 1.4 times SLOW_THRESHOLD or more, as the
# cost of a first use of a slab moves between the cases of a group.
# Cases and groups are counted if they have a call phase, also if they
# skip or xfail in the test body. The rule has a band of SLOW_BAND
# (20 %) around SLOW_THRESHOLD, because chunks of 0.5-0.8 s move
# between unrelated cases whenever the code changes: a case that is
# not marked is listed from 1.2 times SLOW_THRESHOLD, a listed one is
# dropped below 0.8 times; in between it keeps its marking.
# Only these cases are marked 'slow'. Keep one case per line, and the
# tests and their cases sorted alphabetically (tests as written, i.e.,
# by prefix constant first), so that adding or removing a case
# changes one line. Use a prefix constant only for prefixes that more
# than one test shares, or that would not fit on one line otherwise.
_DELETE = 'tests/calc/utilities/poscar/test_delete.py::'
_ENFORCE_SYMMETRY = (
    'tests/calc/utilities/poscar/test_enforce_symmetry.py::'
    'TestEnforceSymmetryCLI::'
    )
_FIND_SYMMETRY = (
    'tests/calc/utilities/poscar/test_find_symmetry.py::TestFindSymmetry::'
    )
_MODIFY_VACUUM = (
    'tests/calc/utilities/poscar/test_modify_vacuum.py::TestModifyVacuum::'
    )
_SLAB_TESTS = 'tests/calc/classes/test_slab.py::'
_SYMMETRY_TESTS = 'tests/calc/symmetry/test_symmetry.py::'
_WOODS_TESTS = 'tests/gui/leedsim/classes/woods/test_woods.py::'
_CONSTRAINTS = _SYMMETRY_TESTS + 'TestSymmetryConstraints::'
_PLANE_GROUP = _SYMMETRY_TESTS + 'TestPlaneGroupFinding::'
_REDUCTION = _SYMMETRY_TESTS + 'TestSymmetryReduction::'
_SUPERCELL_TESTS = _SLAB_TESTS + 'TestSuperAndSubCell::'
SLOW_CASES = {
    _CONSTRAINTS + 'test_correct_atom_linking': (
        'infoless_poscar-36C_cm',
        'infoless_poscar-36C_p6m',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-Fe3O4_(001)_cod1010369',
        'infoless_poscar-In2O3_(111)',
        'infoless_poscar-Ir(111)_2rt3',
        'infoless_poscar-STO(110)-4x1',
        'infoless_poscar-Sb_Si(111)_rect',
        'infoless_poscar-TiO2_supercell',
        'infoless_poscar-diamond',
        'infoless_poscar-graphene',
        'poscar_al2o3_nial111',
        'poscar-Fe3O4_SCV',
        'poscar_36carbon_atoms_cm',
        'poscar_36carbon_atoms_p6m',
        'poscar_diamond',
        'poscar_fe3o4_001_cod',
        'poscar_ir111_2rt3',
        'poscar_mgo',
        'poscar_sb_si_111',
        'poscar_tio2_supercell',
        'rcmm',
        ),
    _CONSTRAINTS + 'test_correct_free_directions': (
        'infoless_poscar-36C_cm',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-TiO2_supercell',
        'poscar_al2o3_nial111',
        'poscar_36carbon_atoms_cm',
        'poscar_fe3o4_001_cod',
        'poscar_tio2_supercell',
        ),
    _CONSTRAINTS + 'test_correct_group_after_constraint': (
        'double_bulk-fe3o4',
        'hex_cm_11',
        'infoless_poscar-36C_cm',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-Fe3O4_(001)_cod1010369',
        'infoless_poscar-TiO2_supercell',
        'poscar_al2o3_nial111',
        'poscar-Cu2O(111)_1x1_surplus_oxygen',
        'poscar-Fe3O4_SCV',
        'poscar_36carbon_atoms_cm',
        'poscar_36carbon_atoms_p6m',
        'poscar_diamond',
        'poscar_fe3o4_001_cod',
        'poscar_ir111_2rt3',
        'poscar_sb_si_111',
        'poscar_sto110_4x1',
        'poscar_tio2_supercell',
        ),
    _CONSTRAINTS + 'test_preserve_displaced_symmetry': (
        'displacement=([0.2, 0, 0],)-poscar_lsmo_001_rt2',
        'hex_cm_01',
        'infoless_poscar-36C_cm',
        'infoless_poscar-36C_p6m',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-Cu2O_111',
        'infoless_poscar-LSMO_001_A_site',
        'infoless_poscar-TiO2_supercell',
        'infoless_poscar-graphene',
        'poscar_al2o3_nial111',
        'poscar_36carbon_atoms_cm',
        'poscar_36carbon_atoms_p6m',
        'poscar_tio2_supercell',
        ),
    _DELETE + 'TestDeleteBetween::test_delete_between_cli': (
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        ),
    _ENFORCE_SYMMETRY + 'test_invalid_reduction': (
        'POSCAR_36C_cm',
        ),
    _ENFORCE_SYMMETRY + 'test_matches_calc': (
        'POSCAR_36C_cm',
        'POSCAR_36C_p6m',
        ),
    _FIND_SYMMETRY + 'test_pipe_poscar': (
        'poscar_al2o3_nial111',
        'poscar_tio2_supercell',
        ),
    _FIND_SYMMETRY + 'test_plane_group_to_outfile': (
        'poscar_al2o3_nial111',
        'poscar_tio2_supercell',
        ),
    _FIND_SYMMETRY + 'test_plane_group_to_stdout': (
        'poscar_al2o3_nial111',
        'poscar_tio2_supercell',
        ),
    _MODIFY_VACUUM + 'test_gap_relative': (
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-TiO2_supercell-vacuum_gap_size=-1.0',
        ),
    _MODIFY_VACUUM + 'test_not_enough_vacuum_error': (
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        ),
    _MODIFY_VACUUM + 'test_shifted_slab_down': (
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-In2O3_(111)-vacuum_gap_size=15.0',
        ),
    _PLANE_GROUP + 'test_any_plane_group_found': (
        'infoless_poscar-36C_cm',
        'infoless_poscar-36C_p6m',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-Cu2O_111',
        'infoless_poscar-In2O3_(111)',
        'infoless_poscar-TiO2_supercell',
        'infoless_poscar-graphene',
        'poscar_al2o3_nial111',
        'poscar_36carbon_atoms_cm',
        'poscar_36carbon_atoms_p6m',
        'poscar_sb_si_111',
        'poscar_tio2_supercell',
        ),
    _PLANE_GROUP + 'test_correct_plane_group': (
        'infoless_poscar-36C_cm',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'poscar_al2o3_nial111',
        'poscar_36carbon_atoms_cm',
        'poscar_36carbon_atoms_p6m',
        'poscar_ir111_2rt3',
        'poscar_sb_si_111',
        'poscar_tio2_supercell',
        ),
    _REDUCTION + 'test_invalid_group': (
        'infoless_poscar-36C_cm',
        'infoless_poscar-graphene',
        'poscar_36carbon_atoms_cm',
        ),
    _REDUCTION + 'test_invalid_subgroup': (
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'poscar_36carbon_atoms_cm',
        ),
    _REDUCTION + 'test_missing_direction': (
        'infoless_poscar-36C_cm',
        'infoless_poscar-36C_p6m',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-Cu2O(111)_1x1_surplus_oxygen',
        'infoless_poscar-In2O3_(111)',
        'infoless_poscar-TiO2_supercell',
        'infoless_poscar-graphene',
        'p3m1',
        'poscar_al2o3_nial111',
        'poscar_36carbon_atoms_cm',
        'poscar_36carbon_atoms_p6m',
        'poscar_lsmo_001_rt2',
        'poscar_tio2_supercell',
        ),
    _SLAB_TESTS + 'TestEquivalence::test_slab_translated_not_equivalent': (
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        ),
    _SUPERCELL_TESTS + 'test_subcell_reverses_supercell': (
        '2x1-infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        '2x2-infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        '2x2-infoless_poscar-TiO2_supercell',
        'off-diagonal-infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        ),
    _SUPERCELL_TESTS + 'test_supercell_does_not_change_original_slab': (
        '2x2-infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        ),
    _SUPERCELL_TESTS + 'test_supercell_valid': (
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-TiO2_supercell',
        ),
    _SYMMETRY_TESTS + 'TestSlabSymmetrization::test_rattled_group': (
        'infoless_poscar-36C_cm',
        'infoless_poscar-36C_p6m',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-STO(110)-4x1',
        'infoless_poscar-Sb_Si(111)_rect',
        'infoless_poscar-TiO2_supercell',
        'infoless_poscar-graphene',
        'poscar_al2o3_nial111',
        'poscar_36carbon_atoms_cm',
        'poscar_36carbon_atoms_p6m',
        'poscar_fe2o3_012_1x1',
        'poscar_sb_si_111',
        'poscar_tio2_supercell',
        ),
    _WOODS_TESTS + 'TestRaises::test_invalid_init_args': (
        'gamma too complex',
        ),
    'tests/calc/files/test_poscar.py::TestPOSCARWrite::test_group_conserved': (
        'infoless_poscar-36C_cm',
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        'infoless_poscar-TiO2_supercell',
        'poscar_36carbon_atoms_cm',
        'poscar_tio2_supercell',
        ),
    'tests/calc/utilities/poscar/test_sort_by_z.py::test_overwrite_file': (
        'infoless_poscar-Al2O3_NiAl(111)_cHole_20061025',
        ),
    }

# Cases that only run with --release (and are also 'tensorleed'): each
# fixture is mapped to case-id parts, in the same format as for
# SLOW_CASES. A test is a 'release' case if it uses the fixture and its
# case id has one of the parts. This makes any consumer of the
# run_phaseshift fixture with the real eeasisss for the slabs of
# MOCKED_CASES a release case: their PHASESHIFTS calculations are the
# longest ones of the tier (more than 30 s each, serial). The mocked
# cases run in the default tier. That the stored outputs still agree
# with eeasisss is checked by tests/calc/stored_inputs/
# test_stored_eeasisss.py, which is marked 'release' directly.
RELEASE_CASES = {
    'run_phaseshift': (
        'poscar_al2o3_nial111',
        'poscar_fe3o4_001_cod',
        'poscar_sb_si_111',
        'poscar_sto110_4x1',
        'poscar_tio2_supercell',
        ),
    }
