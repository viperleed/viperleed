"""ViPErLEED utility: Attach Bulk.

Takes a slab POSCAR and adds a bulk POSCAR on the bottom, extending the
unit cell while preserving the geometry of both structures.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Alexandra Mia Imre (@alexmiame)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2019-06-14'
__license__ = 'GPLv3+'

from itertools import chain
import logging

import numpy as np

from viperleed.calc.classes.atom import Atom
from viperleed.calc.files import poscar
from viperleed.calc.lib.log_utils import close_all_handlers
from viperleed.calc.lib.time_utils import DateTimeFormat
from viperleed.calc.lib.time_utils import ExecutionTimer
from viperleed.cli_base import ViPErLEEDCLI


_LOG_FORMAT = '%(levelname)s - %(message)s'
_LOG_HEAD = '''\
Starting new log: {logname}
Time of execution (UTC): {now}
'''
_LOG_TAIL = '''\
Finishing {logname} at {now}.
Elapsed time: {delta_t}
'''
_CONSOLE_HANDLER = logging.StreamHandler()
_CONSOLE_HANDLER.setFormatter(logging.Formatter(_LOG_FORMAT))


class AttachBulkCLI(ViPErLEEDCLI, cli_name='attach_bulk'):
    """Main command-line interface of this utility."""

    def __call__(self, _=None):
        """Call this utility."""
        try:
            return self._call_impl()
        except KeyboardInterrupt:
            return 1
        finally:
            close_all_handlers(logging.getLogger())

    @staticmethod
    def _call_impl():
        """The actual implementation of the __call__ method."""
        logname = 'Combine-POSCAR.log'
        _set_up_logger(logname)
        timer = ExecutionTimer()

        # pylint: disable-next=logging-format-interpolation
        logging.info(_LOG_HEAD.format(logname=logname, now=_now()))
        try:
            slab, bulk = _read_both_poscars_from_user_input()
        except poscar.POSCARError:
            # Error reading. Already reported
            return 2

        try:
            combined = _attach_bulk(slab, bulk)
        except ValueError as exc:
            logging.error(f'{exc} Stopping operation...')
            return 2

        try:
            poscar.write(combined)
        except OSError:
            logging.error('Exception while writing combined POSCAR:',
                          exc_info=True)
            return 2
        # pylint: disable-next=logging-format-interpolation
        logging.info(_LOG_TAIL.format(logname=logname,
                                      now=_now(),
                                      delta_t=timer.how_long(as_string=True)))
        return 0


def _attach_bulk(slab, bulk):
    """Return a new slab with bulk attached below slab.

    Parameters
    ----------
    slab : Slab
        The surface slab. It is not modified.
    bulk : Slab
        The bulk repeat to attach below `slab`. It is not modified.

    Returns
    -------
    combined : Slab
        A new slab of the same type as `slab`. Its c vector is the sum
        of the c vectors of `slab` and `bulk`. The bulk atoms keep their
        Cartesian positions; the slab atoms are translated by the full
        bulk c vector. Atoms are new objects numbered from 1. Layer,
        site and symmetry information is not carried over.

    Raises
    ------
    ValueError
        If the a and b vectors of `slab` and `bulk` differ, or if their
        c vectors do not point to the same side of the a-b plane.
    """
    _check_ab_consistent(slab, bulk)
    _check_c_same_side(slab, bulk)

    # The bulk stays at the original origin. The slab is translated by
    # the complete bulk c vector, including any in-plane component.
    new_ucell = slab.ucell.copy()
    new_ucell[:, 2] += bulk.c_vector
    slab_cart = np.array([atom.pos for atom in slab]) @ slab.ucell.T
    slab_cart += bulk.c_vector
    bulk_cart = np.array([atom.pos for atom in bulk]) @ bulk.ucell.T
    cartesian = np.concatenate((slab_cart, bulk_cart))
    fractional = np.linalg.solve(new_ucell, cartesian.T).T

    # A fresh slab carries no layers, sites or other derived state.
    combined = type(slab)()
    combined.ucell = new_ucell
    combined.ucell_ori = new_ucell.copy()
    combined.poscar_scaling = slab.poscar_scaling
    # Keep the declared element order even for z-sorted input atoms.
    combined.n_per_elem = dict.fromkeys((*slab.elements, *bulk.elements), 0)
    atoms = zip(chain(slab, bulk), fractional)
    combined.atlist.extend(
        Atom(atom.el, pos.copy(), num, combined)
        for num, (atom, pos) in enumerate(atoms, start=1)
    )
    combined.update_element_count()
    combined.update_atom_numbers()
    combined.update_cartesian_from_fractional(update_origin=True)
    return combined


def _check_ab_consistent(slab, bulk):
    """Raise if a&b are not identical within 1e-4."""
    eps = 1e-4
    ab_diff = slab.ucell[:, :2].T - bulk.ucell[:, :2].T
    if any(np.linalg.norm(ab_diff, axis=1) > eps):
        raise ValueError('Slab and bulk unit cell vectors are not '
                         f'equal in a and b (error > {eps:g}).')
    logging.debug('Slab and bulk unit cell vectors are '
                  f'equal in a and b (error < {eps:g}).')


def _check_c_same_side(slab, bulk):
    """Raise unless the c vectors lie on the same side of the a-b plane.

    The components of the c vectors along the a-b normal then add
    without cancelling. The combined cell is then nonsingular and has
    the same handedness as `slab`.
    """
    normal = np.cross(slab.ucell[:, 0], slab.ucell[:, 1])
    if np.dot(normal, slab.c_vector) * np.dot(normal, bulk.c_vector) <= 0:
        raise ValueError('Slab and bulk c vectors must point to the '
                         'same side of the a-b plane.')


def _now():
    """Return the current time as a string."""
    return DateTimeFormat.LOG_CONTENTS.now(use_gmt=True)


def _read_both_poscars_from_user_input():
    """Return slab and bulk POSCARs to be merged."""
    slab = _read_poscar_from_user_input('slab')
    bulk = _read_poscar_from_user_input('bulk')
    return slab, bulk


def _read_poscar_from_user_input(name):
    """Return a slab read from a file specified by the user."""
    while True:
        filename = input(f'Enter {name} POSCAR name (Ctrl+C to abort): ')
        if not filename:
            print('Input failed. Please try again.')
            continue
        try:
            slab = poscar.read(filename)
        except FileNotFoundError:
            logging.error(f'{filename} not found.')
        except poscar.POSCARError:
            logging.error('Exception while reading POSCAR', exc_info=True)
            raise
        else:
            logging.info(f'{name.capitalize()} POSCAR was read successfully.')
            return slab


def _set_up_logger(logname):
    """Prepare the logging module to log to logname and the console."""
    logging.basicConfig(level=logging.DEBUG, filename=logname,
                        filemode='w', format=_LOG_FORMAT)
    logging.getLogger().addHandler(_CONSOLE_HANDLER)


if __name__ == '__main__':
    AttachBulkCLI.run_as_script()
