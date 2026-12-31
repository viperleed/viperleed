"""POSCAR utility get_bulk_repeat.

Reads a POSCAR file, asks at what c value the bulk starts, then
automatically reduces the size of the POSCAR to non-redundant bulk
layers only, and outputs the appropriate N_BULK_LAYERS and BULK_REPEAT
values.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Michele Riva (@michele-riva)',
    'Alexandra Mia Imre (@alexmiame)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2019-12-16'
__license__ = 'GPLv3+'

from argparse import ArgumentTypeError
import copy

import numpy as np

from viperleed.calc.classes.atom_containers import AtomList
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.layer_cuts import LayerCuts
from viperleed.calc.classes.slab import NoBulkRepeatError
from viperleed.calc.files import poscar
from viperleed.calc.files.parameters.write import ModifiedParameterValue
from viperleed.calc.lib.woods_notation import writeWoodsNotation
from viperleed.cli_base import ViPErLEEDCLI
from viperleed.cli_base import float_in_zero_one
from viperleed.cli_base import positive_float


_BULK_DIST_ENOUGH = 1.2
_BULK_DIST_SMALL = 0.7


def ask_user_bulk_cut():
    """Return a valid fractional cut position after asking the user."""
    cut = -1.0
    while cut < 0:
        cutstr = input('Enter c value at which bulk starts: ')
        if not cutstr:
            continue
        try:
            cut = float_in_zero_one(cutstr)
        except ArgumentTypeError as exc:
            print(f'Invalid c value: {exc}')
    return cut



def ask_user_confirmation_to_cut(bulk_interlayer, bulk_cuts):
    """Ask confirmation if cutting at a somewhat narrow layer spacing."""
    if not _BULK_DIST_SMALL < bulk_interlayer < _BULK_DIST_ENOUGH:
        return

    dec = None
    while dec is None:
        reply = input('Cutting the bulk into two layers is possible '
                      f'with a spacing of {round(bulk_interlayer, 2)} A. '
                      'Proceed? (y/[n]): ')
        reply = reply.lower()
        if not reply or reply.startswith('n'):
            dec = False
        elif reply.startswith('y'):
            dec = True
    if not dec:
        bulk_cuts.pop()  # Keep only the top one


def ask_user_symmetry_eps():
    """Return tolerance for symmetry search after asking the user."""
    eps = -1.0
    while eps < 0:
        reply = input('Enter tolerances for symmetry search '
                      '(Default: [0.1 A]): ')
        if not reply:
            eps = 0.1
            break
        try:
            eps = positive_float(reply)
        except ArgumentTypeError as exc:
            print(f'Invalid tolerance: {exc}')
    return eps


def print_utility_description():
    """Print some introductory information about this utility."""
    print('This utility reads a POSCAR file with arbitrary thickness and '
          'orientation of the bulk, requiring only an input where the bulk '
          'starts. The bulk repeat unit is then automatically determined. '
          'Output is a new POSCAR with a minimum amount of bulk, and values '
          'for the BULK_REPEAT, N_BULK_LAYERS and LAYER_CUTS parameters.\n')


def read_user_poscar():
    """Return a Slab read from a POSCAR file after asking the user."""
    # read the POSCAR file
    filename = ''
    while not filename:
        filename = input('Enter POSCAR file name (Default: [POSCAR]): ')
        if not filename:
            filename = 'POSCAR'
        try:
            slab = poscar.read(filename=filename)
        except FileNotFoundError:
            print(f'File {filename} not found.')
            filename = ''
    print('Slab POSCAR was read successfully.')
    return slab


def _minimal_bulk_cuts(slab, rpars, cut):
    """Return the origin and layer cuts for POSCAR_min.

    Parameters
    ----------
    slab : Slab
        The slab read from the original POSCAR.
    rpars : Rparams
        Attributes used: BULK_REPEAT, SYMMETRY_EPS.
    cut : float
        Fractional position below which `slab` is bulk-like.

    Returns
    -------
    new_zero : float
        Fractional position in `slab` that is the origin of POSCAR_min.
        Only one bulk repeat unit is between `new_zero` and `cut`.
    new_cuts : list of float
        The layer cuts, as fractions of the unit cell of POSCAR_min.
        The second one, if any, is inside the bulk repeat unit.
    spacing : float
        Largest z distance (in angstrom) between atoms in the bulk
        repeat unit. The second cut is there, if this is wide enough.
    """
    c_height = abs(slab.c_vector[2])
    eps = float(rpars.SYMMETRY_EPS)
    frac_eps = eps / c_height
    one_repeat_up = slab.get_bulk_repeat(rpars)
    repeat = one_repeat_up[2] / c_height
    one_repeat_up[2] *= -1                                                      # TODO: .cartpos[2] -- Issue #174

    # Keep the atoms up to one repeat below the topmost bulk atom. Of
    # those that are one repeat below (within eps), remove only the
    # ones with an equivalent atom one repeat higher in the bulk. The
    # others are needed: their equivalent atom is above the cut.
    bulk_atoms = [at for at in slab if at.pos[2] <= cut]
    bulk = sorted(at.pos[2] for at in bulk_atoms)
    bottom_surface = min(at.pos[2] for at in slab if at.pos[2] > cut)
    one_repeat_below = bulk[-1] - repeat
    top_atoms = [at for at in bulk_atoms if at.pos[2] > bulk[-1] - 2*frac_eps]
    kept = sorted(
        at.pos[2] for at in bulk_atoms
        if at.pos[2] > one_repeat_below - frac_eps
        and not any(top.distance(at.cartpos + one_repeat_up) <= eps
                    for top in top_atoms)
        )
    gap_bottom = max(f for f in (one_repeat_below, *bulk) if f < kept[0])

    # The top cut is in the middle of the gap between bulk and surface,
    # with the origin exactly one repeat below. If this gap is wide,
    # the origin may end up above some of the atoms to keep. Then, use
    # the middle of the gap below them, and move the top cut down too
    top_cut = (bulk[-1] + bottom_surface) / 2
    new_zero = top_cut - repeat
    if not gap_bottom < new_zero < kept[0]:
        new_zero = (gap_bottom + kept[0]) / 2
        top_cut = min(top_cut, new_zero + repeat)
    new_cuts = [top_cut]

    # Cut the repeat that we keep where its atoms are farthest apart.
    # The inner cut of detect_bulk is for the lowest repeat unit. It
    # may be in the same gap as our top cut.
    frac_spacing, below = max(zip(np.diff(kept), kept), default=(0, 0))
    spacing = frac_spacing * c_height
    if spacing >= _BULK_DIST_SMALL:
        new_cuts.append(below + frac_spacing / 2)

    # So far, all positions are fractions of the original unit cell.
    # In POSCAR_min, atoms are shifted down by new_zero, and the unit
    # cell is shorter by the same amount.
    new_cuts = [(c - new_zero) / (1 - new_zero) for c in new_cuts]
    return new_zero, new_cuts, spacing


def write_poscar_min(slab, rpars, new_zero, bulk_cuts):
    """Write to file a POSCAR with one bulk cell only at the bottom."""
    slab = copy.deepcopy(slab)
    slab.atlist = AtomList(at for at in slab if at.pos[2] > new_zero)
    slab.update_element_count()   # update the number of atoms per element

    # Shift atoms down, then scale the unit-cell height
    for atom in slab:
        atom.pos[2] -= new_zero
    slab.update_cartesian_from_fractional()
    slab.c_vector[:] *= 1 - new_zero
    slab.update_fractional_from_cartesian()

    # write POSCAR_min
    slab.sort_original()
    try:
        poscar.write(slab, filename='POSCAR_min', comments='none')
    except OSError:
        print('Exception occurred while writing POSCAR_min')
    else:
        print('Wrote POSCAR_min, to be used with parameters below.')

    # print info
    print('\nParameters found:')
    repeat = ModifiedParameterValue('BULK_REPEAT', rpars, original=None)
    print(f'BULK_REPEAT = xyz{repeat.fmt_value}')
    print(f'N_BULK_LAYERS = {len(bulk_cuts)}')
    print(f'LAYER_CUTS = {LayerCuts.from_value(bulk_cuts)}   ! etc.')
    input('Program finished, exit with return')


class DetectBulkCLI(ViPErLEEDCLI,
                    cli_name='get_bulk_repeat',
                    help_='automatically detect the bulk portion of a POSCAR'):
    """Detect bulk of a user-given POSCAR from a BULK_LIKE_BELOW."""

    def __call__(self, _=None):
        """Execute the core functionality of the utility.

        Returns
        -------
        exit_code : int
            0: successful completion, 1: errors
        """
        print_utility_description()
        try:
            slab = read_user_poscar()
        except OSError:
            print('Exception while reading POSCAR file')
            return 1

        rpars = Rparams()
        rpars.BULK_LIKE_BELOW = cut = ask_user_bulk_cut()
        rpars.SYMMETRY_EPS = rpars.SYMMETRY_EPS.from_value(
            ask_user_symmetry_eps()
            )

        print('Checking bulk unit cell...')
        try:
            slab.detect_bulk(rpars, _BULK_DIST_SMALL)
        except NoBulkRepeatError:
            _no_repeat = True
        else:
            _no_repeat = False

        superlattice = rpars.SUPERLATTICE
        ws = writeWoodsNotation(superlattice)                                   # TODO: replace writeWoodsNotation with gui functions
        info = (
            f'= {ws}' if ws
            else 'M = {} {}, {} {}'.format(*superlattice.astype(int).ravel())
            )
        print(f'Found SUPERLATTICE {info}')

        if _no_repeat:
            print('No repeat vector was found inside the bulk. The bulk may '
                  'already be minimal.')
            return 0

        # The cuts from detect_bulk are for the lowest repeat unit. Ask
        # about the one that we keep: its widest gap may be different.
        new_zero, bulk_cuts, bulk_interlayer = _minimal_bulk_cuts(slab, rpars,
                                                                  cut)
        ask_user_confirmation_to_cut(bulk_interlayer, bulk_cuts)

        # write POSCAR_bulk
        try:
            poscar.write(slab.bulkslab,
                         filename='POSCAR_bulk',
                         comments='none')
        except OSError:
            print('Exception occurred while writing POSCAR_bulk')
        else:
            print('Wrote POSCAR_bulk. Check file to see if periodicity is '
                  'correct.')

        write_poscar_min(slab, rpars, new_zero, bulk_cuts)
        return 0


if __name__ == '__main__':
    DetectBulkCLI.run_as_script()
