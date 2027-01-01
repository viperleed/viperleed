"""Tests for the viperleed poscar delete above/below/between utilities."""

__authors__ = ('Alexandra Mia Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-04-03'
__license__ = 'GPLv3+'

import numpy as np
import pytest
from pytest_cases import parametrize

from viperleed.utilities.poscar.delete_above import DeleteAboveCLI
from viperleed.utilities.poscar.delete_below import DeleteBelowCLI
from viperleed.utilities.poscar.delete_between import DeleteBetweenCLI

from .helpers import infoless

VALID_CUT_FRACTIONS = [0.1234, 0.5, 0.75]
INVALID_CUT_FRACTIONS = [-0.1, 1.1, 0.0, 'abc']


def check_removal(cli_class, test_slab, cuts, is_kept):
    """Check that only atoms with is_kept(c fraction) are left."""
    slab, *_ = test_slab
    original_ucell = slab.ucell.copy()
    n_kept = sum(is_kept(atom.pos[2]) for atom in slab)
    cli = cli_class()
    processed = cli.process_slab(slab, cli.parse_cli_args(map(str, cuts)))
    assert processed.n_atoms == n_kept
    assert np.allclose(slab.ucell, original_ucell)
    assert np.allclose(processed.ucell, original_ucell)


class TestDeleteAbove:
    """Tests for the delete_above utility."""

    @parametrize(c_max=VALID_CUT_FRACTIONS)
    @infoless
    def test_delete_above_cli(self, test_slab, c_max):
        """Test the DeleteAboveCLI class."""
        check_removal(
            DeleteAboveCLI, test_slab, [c_max], lambda c: c <= c_max
        )

    @parametrize(invalid_c=INVALID_CUT_FRACTIONS)
    def test_invalid_c(self, invalid_c):
        """Test the DeleteAboveCLI class."""
        cli = DeleteAboveCLI()
        with pytest.raises(SystemExit):
            cli.parse_cli_args([str(invalid_c)])


class TestDeleteBelow:
    """Tests for the delete_below utility."""

    @parametrize(c_min=VALID_CUT_FRACTIONS)
    @infoless
    def test_delete_below_cli(self, test_slab, c_min):
        """Test the DeleteBelowCLI class."""
        check_removal(
            DeleteBelowCLI, test_slab, [c_min], lambda c: c >= c_min
        )

    @parametrize(invalid_c=INVALID_CUT_FRACTIONS)
    def test_invalid_c(self, invalid_c):
        """Test the DeleteBelowCLI class."""
        cli = DeleteBelowCLI()
        with pytest.raises(SystemExit):
            cli.parse_cli_args([str(invalid_c)])


class TestDeleteBetween:
    """Tests for the delete_between utility."""

    @parametrize('c_min, c_max', [(0.2, 0.8), (0.4, 0.6)])
    @infoless
    def test_delete_between_cli(self, test_slab, c_min, c_max):
        """Test the DeleteBetweenCLI class."""
        check_removal(
            DeleteBetweenCLI,
            test_slab,
            [c_min, c_max],
            lambda c: not c_min <= c <= c_max,
        )

    @parametrize(
        c_range=(
            *((invalid_c, 0.5) for invalid_c in INVALID_CUT_FRACTIONS),
            *((0.5, invalid_c) for invalid_c in INVALID_CUT_FRACTIONS),
            (0.8, 0.2),
            (0.5,),
        ),
        ids=str,
    )
    def test_invalid_c(self, c_range):
        """Test complaints when c_min/c_max are out of range."""
        with pytest.raises(SystemExit):
            DeleteBetweenCLI().parse_cli_args([str(c) for c in c_range])
