"""Tests for the viperleed poscar sort by z utility."""

__authors__ = ('Alexandra Mia Imre (@alexmiame)',)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-04-05'
__license__ = 'GPLv3+'

import random

from pytest_cases import parametrize

from viperleed.utilities.poscar.sort_by_z import SortByZCLI
from viperleed.calc.files import poscar

from .helpers import infoless

@infoless
@parametrize(args=([], ['-r']), ids=str)
def test_sort_by_z(test_slab, args):
    """Sort the atoms of a shuffled slab."""
    slab, *_ = test_slab
    slab.atlist = random.sample(slab.atlist, len(slab.atlist))
    cli = SortByZCLI()
    sorted_slab = cli.process_slab(slab, cli.parse_cli_args(args))
    assert slab_is_sorted(sorted_slab, bottom_to_top=bool(args))

@infoless
def test_overwrite_file(test_slab, poscars_path, tmp_path):
    *_, info = test_slab
    poscar_path = poscars_path/info.poscar.name

    # copy to a temporary file because we will overwrite the file
    tmp_poscar_path = tmp_path / info.poscar.name
    tmp_poscar_path.write_text(poscar_path.read_text())

    sort_by_z_cli = SortByZCLI()
    # give the temporary file as input and output
    sort_by_z_cli([
        '-i', str(tmp_poscar_path),
        '-o', str(tmp_poscar_path),
        ])

    # read the modified POSCAR file
    modified_slab = poscar.read(tmp_poscar_path)

    # Check if the slab is sorted by z-coordinate
    assert slab_is_sorted(modified_slab)

def slab_is_sorted(slab, bottom_to_top=False):
    """Return whether the atoms of each element are sorted by z."""
    heights = ([atom.pos[2] for atom in slab if atom.el == element]
               for element in slab.elements)
    return all(z == sorted(z, reverse=not bottom_to_top) for z in heights)
