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
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2019-12-16'
__license__ = 'GPLv3+'

import copy
import math

import numpy as np

from viperleed.calc.classes.atom_containers import AtomList
from viperleed.calc.classes.rparams.rparams import Rparams
from viperleed.calc.classes.rparams.special.layer_cuts import LayerCuts
from viperleed.calc.classes.slab import NoBulkRepeatError
from viperleed.calc.files import poscar
from viperleed.calc.files.parameters.write import ModifiedParameterValue
from viperleed.calc.lib.woods_notation import writeWoodsNotation
from viperleed.cli_base import ViPErLEEDCLI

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
            cut = float(cutstr)
        except ValueError:
            print('Failed to convert input to float.')
            continue
        if not 0 < cut < 1:
            print('Error: c value has to be strictly between 0 and 1.')
            cut = -1.0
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
            eps = float(reply)
        except ValueError:
            print('Could not convert value to float.')
            continue
        if not math.isfinite(eps) or eps <= 0:
            print('Value must be positive and finite.')
            eps = -1.0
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


def _minimal_bulk_cuts(slab, rpars, cut, bulk_cuts):
    """Return the origin and cuts for one retained bulk repeat."""
    frac_atoms_z = [at.pos[2] for at in slab]
    bulk_positions = [f for f in frac_atoms_z if f <= cut]
    frac_topmost_bulk = max(bulk_positions)
    frac_bottom_slab = min(f for f in frac_atoms_z if f > cut)
    frac_bulk_c = abs(np.linalg.solve(slab.ucell, rpars.BULK_REPEAT)[2])

    # detect_bulk returns cuts surrounding and within the lowest repeat.
    # Translate them to the highest repeat below the user-supplied cut.
    top_cut = bulk_cuts[0]
    n_repeats = math.floor((frac_topmost_bulk - top_cut) / frac_bulk_c) + 1
    repeat_shift = n_repeats * frac_bulk_c
    repeat_start = top_cut + repeat_shift - frac_bulk_c

    # The new origin and the cut one repeat above it must lie in the
    # respective gaps around the highest complete repeat. Usually the
    # midpoint of the surface gap works, but a wide gap could otherwise
    # cause us to crop off atoms belonging to that repeat.
    first_retained = min(f for f in bulk_positions if f > repeat_start)
    last_removed = max(
        (f for f in bulk_positions if f <= repeat_start), default=-math.inf
    )
    lower_bound = max(last_removed, frac_topmost_bulk - frac_bulk_c)
    upper_bound = min(first_retained, frac_bottom_slab - frac_bulk_c)
    if lower_bound >= upper_bound:
        raise ValueError('Cannot retain a complete bulk repeat below the cut.')

    new_zero = (frac_topmost_bulk + frac_bottom_slab) / 2 - frac_bulk_c
    if not lower_bound < new_zero < upper_bound:
        new_zero = (lower_bound + upper_bound) / 2

    new_c_scale = 1 - new_zero
    # The top cut is exactly one repeat above the origin. Internal cuts
    # keep their phase with the retained bulk layers, independently of
    # the surface-bulk spacing.
    new_cuts = [frac_bulk_c / new_c_scale]
    new_cuts.extend(
        (c + repeat_shift - new_zero) / new_c_scale for c in bulk_cuts[1:]
    )
    return new_zero, LayerCuts.from_value(new_cuts)


def write_poscar_min(slab, rpars, cut, bulk_cuts):
    """Write to file a POSCAR with one bulk cell only at the bottom."""
    slab = copy.deepcopy(slab)
    new_zero, bulk_cuts = _minimal_bulk_cuts(slab, rpars, cut, bulk_cuts)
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
    print(f'LAYER_CUTS = {bulk_cuts}   ! etc.')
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
            bulk_cuts, bulk_interlayer = slab.detect_bulk(rpars,
                                                          _BULK_DIST_SMALL)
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

        write_poscar_min(slab, rpars, cut, bulk_cuts)
        return 0


if __name__ == '__main__':
    DetectBulkCLI.run_as_script()
