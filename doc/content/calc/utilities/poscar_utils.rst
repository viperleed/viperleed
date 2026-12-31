.. include:: /substitutions.rst

.. _poscar_utils:

POSCAR utilities
################

ViPErLEED comes with a set of utilities for easy manipulation of POSCAR files.
These utilities can be helpful for creating and modifying input structures for
ViPErLEED calculations.

All POSCAR utilities support the following options:

- ``-h, --help``: show a help message with the available options
- ``-v, --verbose``: increase output verbosity

.. hint::

    Most ViPErLEED POSCAR utilities read from ``stdin`` and write to
    ``stdout``. This means that you can easily use them in a pipeline,
    e.g.,

    .. code-block:: console

        $ cat POSCAR | viperleed poscar delete_above C | viperleed poscar enforce_symmetry >POSCAR_OUT


.. tip::

    If you find these utilities useful, consider adding an alias to your
    ``.bashrc`` so you don't have to type ``viperleed poscar`` every time.

.. _poscar_utils_attach_bulk:

attach_bulk
===========

Interactive script that takes a slab POSCAR and adds a bulk POSCAR on the
bottom. The two cells must have matching |a| and |b| vectors, and their |c|
vectors must point to the same side of the |a|-|b| plane. The output |c|
vector is the sum of their |c| vectors. The original slab is translated by
the bulk |c| vector, preserving Cartesian atomic geometry in both
structures.

.. versionchanged:: 0.15.1
   Fixed a bug that made the utility always fail since version 0.12.0,
   with an error about duplicate atoms. The |c| vector of the output
   is the sum of those of the slab and the bulk, including any
   in-plane component.

**Usage**

.. code-block:: console

    $ viperleed poscar attach_bulk

**Additional Options**

None.


.. _poscar_utils_delete_above:

delete_above
============

Deletes all atoms in the POSCAR file above the specified fraction of the
|c| vector.

With the ``--verbose`` option, the utility prints the number of atoms deleted.
This can also be useful to quickly check the number of atoms above a certain
height.

**Usage**

.. code-block:: console

    $ viperleed poscar delete_above C <POSCAR_IN >POSCAR_OUT

**Additional Options**

- ``c`` (required): the fraction (floating point number) of |c|
  above which to delete atoms.


.. _poscar_utils_delete_below:

delete_below
============

Same as :ref:`poscar_utils_delete_above`, but deletes all atoms below the
specified fraction of the |c| vector.

**Usage**

.. code-block:: console

    $ viperleed poscar delete_below C <POSCAR_IN >POSCAR_OUT

**Options**

- ``c`` (required): the fraction (floating point number) of |c|
  below which to delete atoms.

.. _poscar_utils_delete_between:

delete_between
==============

Same as :ref:`poscar_utils_delete_above` and :ref:`poscar_utils_delete_below`,
but deletes all atoms between the specified fractions of the |c| vector.

**Usage**

.. code-block:: console

    $ viperleed poscar delete_between C1 C2 <POSCAR_IN >POSCAR_OUT

**Additional Options**

- ``c1`` (required): delete atoms with :math:`c_1 < c < c_2`
- ``c2`` (required): see above


.. _poscar_utils_enforce_symmetry:

enforce_symmetry
================

Finds the planegroup of the POSCAR file and enforces it by moving atoms to
symmetric positions.

Symmetry detection works the same as the
:ref:`find_symmetry<poscar_utils_find_symmetry>`
utility but here a symmetrized POSCAR file is returned.

As in ViPErLEED calculations, the slab is translated in plane such that
the origin lies on a symmetry element (see :ref:`symmetry_find_ori`), and
the unit cell may be redefined (e.g., rotated) to a higher-symmetry form.
A warning is printed in the latter case. The Cartesian positions of the
atoms are not changed by redefining the unit cell.

.. versionchanged:: 0.15.1
   ``--plane-group`` accepts groups with a direction, and gives an
   error if the group is not a valid reduction of the detected one.
   In earlier versions, the former crashed, and the latter was not
   checked.

**Usage**

.. code-block:: console

    $ viperleed poscar enforce_symmetry <POSCAR_IN >POSCAR_OUT

**Additional Options**

- ``-e, --symmetry-eps``: Epsilon for in-plane symmetry detection in Å. Behaves
  like :ref:`sym_eps` in the :ref:`PARAMETERS` file. Default: 0.1Å
- ``--symmetry-eps-z``: Epsilon for out-of-plane symmetry detection in Å.
  Behaves like the second argument of :ref:`sym_eps` in the
  :ref:`PARAMETERS` file. If not provided, the value of
  ``--symmetry-eps`` is used.
- ``-g, --plane-group``: Plane group to enforce instead of the detected
  one. Default: the plane group detected for the slab. As for
  :ref:`SYMMETRY_FIX<isym>` in the :ref:`PARAMETERS` file, this can only
  lower the symmetry: the group must be a subgroup of the detected one
  (see :ref:`plane groups<planegroups>`). Where the orientation of
  mirrors or glides is ambiguous, give it as a direction in square
  brackets, e.g., ``-g "pm[1 0]"`` (use quotes in the shell when using
  bracket notation). The direction refers to the unit cell of the input
  file. The utility exits with an error if the supplied group is not a
  valid reduction.

**Example**

.. code-block:: console

    $ viperleed poscar enforce_symmetry <POSCAR_IN >POSCAR_OUT --symmetry-eps 0.01
    $ viperleed poscar enforce_symmetry -g "pm[1 0]" <POSCAR_IN >POSCAR_OUT

.. _poscar_utils_find_symmetry:

find_symmetry
=============

Finds the planegroup of the POSCAR file and prints it to ``stdout``.
This utility uses the same algorithm for symmetry detection as is used
in ViPErLEED calculations.

**Usage**

.. code-block:: console

    $ viperleed poscar find_symmetry <POSCAR_IN

**Additional Options**

- ``-e, --symmetry-eps``: Epsilon for in-plane symmetry detection in Å.
  Behaves like :ref:`sym_eps` in the :ref:`PARAMETERS` file.
  Default: 0.1Å
- ``--symmetry-eps-z``: Epsilon for out-of-plane symmetry detection in Å. .
  Behaves like the second argument of :ref:`sym_eps` in the
  :ref:`PARAMETERS` file. If not provided, the value of
  ``--symmetry-eps`` is used.


.. _poscar_utils_get_bulk_repeat:

get_bulk_repeat
===============

Interactive script that reads a POSCAR file, asks at what c value the bulk
starts, then automatically reduces the size of the POSCAR to non-redundant
bulk layers only, and outputs the appropriate :ref:`N_BULK_LAYERS`,
:ref:`BULK_REPEAT`, and :ref:`LAYER_CUTS<layer_cuts>` values.
Additionally, the files ``POSCAR_bulk`` containing the bulk unit-cell and
a file ``POSCAR_min`` containing the minimal surface slab will be written.

The values are to be used with ``POSCAR_min``, not with the original file.
To use the original file in a calculation, set
:ref:`BULK_LIKE_BELOW<bulk_like_below>` in the :ref:`PARAMETERS` file instead.

.. versionchanged:: 0.15.1
   ``POSCAR_min`` always contains one complete bulk repeat unit, and
   ``LAYER_CUTS`` is correct for its unit cell. In earlier versions,
   bulk atoms could be missing, and the utility crashed before printing
   ``LAYER_CUTS``. The *c* value at which the bulk starts and the
   tolerance for the symmetry search must be larger than zero.

**Usage**

.. code-block:: console

    $ viperleed poscar get_bulk_repeat

**Additional Options**

None.

.. _poscar_utils_merge:

merge
=====

Merges two or more POSCAR files into one.
All files must have the same unit cell vectors (within a tolerance defined
by the ``--eps-cell`` option). The output uses the unit cell of the first file
and preserves the input fractional coordinates.

The resultant POSCAR file will contain all atoms from all input files. This
can be used to stitch together superstructures and a bulk cell, for example.

The utility exits with an error, without writing a POSCAR, if any two atoms
in the merged slab are closer than ``--eps-collision``, including periodic
images along the |a| and |b| vectors. The atoms may come from the same input
file or from different ones. The |c| direction is treated as nonperiodic.

.. versionchanged:: 0.15.1
   Collisions are also detected across the edges of the unit cell
   along |a| and |b|, and are correct for slabs with topmost atoms at
   different heights. ``--eps-cell`` is a purely absolute tolerance.
   Atoms that are too close within one of the input files are also
   reported. In earlier versions, only those from different files were.

**Usage**

.. code-block:: console

    $ viperleed poscar merge POSCAR1 POSCAR2 ... >POSCAR_OUT

**Additional Options**

- ``--eps-cell``: maximum element-wise difference in the unit cell vectors
  (in Å) of the input files (default: 1e-3)
- ``--eps-collision``: minimum distance between any two atoms, in Å
  (default: 0.1)

.. _poscar_utils_modify_vacuum:

modify_vacuum
=============

Modifies the vacuum spacing of a POSCAR file.

While most :term:`DFT` codes use periodic boundary conditions along the z
direction, in LEED calculations the symmetry has to be broken in order to
simulate a surface. This utility allows to modify the vacuum spacing of a
POSCAR file by adding or removing vacuum around the slab.

**Usage**

.. code-block:: console

    $ viperleed poscar modify_vacuum 10 <POSCAR_IN >POSCAR_OUT # add 10 Å of vacuum

**Additional Options**

- ``vacuum`` (required): Add or remove this amount of vacuum in Å.
  If the flag ``--absolute`` is set, the total vacuum spacing (measured
  from topmost to bottommost atom) will be set to this value.
- ``--absolute``: see above.

.. _poscar_utils_project_c_to_z:

project_c_to_z
==============

Projects the |c| vector of the POSCAR file onto the |z| axis. Note this
does not alter atomic coordinates, only the orientation of the lattice vectors.
The bulk-stacking direction is assumed to be along the :math:`\mathbf{z}`
vector. See also the :ref:`page on used conventions<conventions>`.

**Usage**

.. code-block:: console

    $ viperleed poscar project_c_to_z <POSCAR_IN >POSCAR_OUT

**Additional Options**

None.

.. _poscar_utils_reorder_elements:

reorder_elements
================

Reorders the element blocks in the POSCAR file.

By default, the element blocks are reordered by ascending atomic number.
Use options listed below to change the order.
The order of the atoms within each element block is not changed.

.. versionchanged:: 0.15.1
   In earlier versions, the atoms of each element were also sorted
   by their |c| coordinate, from bottom to top. Custom orders with
   repeated elements are rejected.

**Usage**

.. code-block:: console

    $ viperleed poscar reorder_elements <POSCAR_IN >POSCAR_OUT               # ascending atomic number
    $ viperleed poscar reorder_elements --custom=O,Fe <POSCAR_IN >POSCAR_OUT # custom order

**Additional Options**

- ``--alphabetical``: sort elements by alphabetical order of the element
  symbols
- ``--descending``: sort elements by descending atomic number
- ``--custom``: sort elements by a custom order (comma-separated list of
  element symbols)

.. _poscar_utils_rescale_cell:

rescale_cell
============

Rescales the unit cell dimensions of the POSCAR file by the specified factor.
The utility alters the unit cell basis vectors while retaining the POSCAR's
scaling factor (line 2).

.. versionchanged:: 0.15.1
   Scaling factors that are zero or not finite are rejected, and so is
   a single negative one. Three factors can still be negative.

**Usage**

.. code-block:: console

    $ viperleed poscar rescale_cell 1.01 <POSCAR_IN >POSCAR_OUT           # stretch isotropically by 1%
    $ viperleed poscar rescale_cell 1.01 1.02 0.99 <POSCAR_IN >POSCAR_OUT # stretch anisotropically

**Additional Options**

- ``scaling``: (required) One or three scaling factors for the unit cell. If
  three values are given, the scaling factors are applied to the |a|, |b|, and
  |c| vectors, respectively. Negative values flip the vector, together with
  the atoms. This gives a mirror image of the slab only if the vector is
  perpendicular to the other two. If only one value is given, an isotropic
  scaling is applied. It must be positive.

.. _poscar_utils_sort_by_z:

sort_by_z
=========

Sorts the atoms in the file by their z-coordinate within each
element block. To reorder the element blocks themselves, use
:ref:`poscar_utils_reorder_elements`.

**Usage**

.. code-block:: console

    $ viperleed poscar sort_by_z <POSCAR_IN >POSCAR_OUT

**Additional Options**

- ``--reversed``: sort elements bottom to top (default: top to bottom)


.. _poscar_utils_strip_comments:

strip_comments
==============

Strips all comments from the POSCAR file (e.g. :ref:`sitedef` information added
by ViPErLEED). This can also be used to strip ion velocities from a VASP POSCAR
file.

**Usage**

.. code-block:: console

    $ viperleed poscar strip_comments <POSCAR_IN >POSCAR_OUT

**Additional Options**

None

.. _poscar_utils_vasp_relax:

vasp_relax
==========

Formats the POSCAR file for use with :term:`VASP`.

It can often be useful to "pre-relax" a surface structure with :term:`DFT`
calculations before performing a |LEED-IV| analysis. This utilities facilitates
this by formatting the POSCAR file for relaxation with :term:`VASP`.
The vasp_relax utility adds the following information to the POSCAR file:

- the tag ``Selective dynamics``, which indicates to VASP that selected ion
  positions are allowed to move
- three boolean flags (`T`, `F`) for each atom indicating whether the atom is
  allowed to move along the |a|, |b|, and |c| unit-cell vectors, respectively

In general, it can be useful to optimize the positions of the topmost layers
of atoms, while keeping the positions of the atoms in the bulk fixed.
The ``above_c`` value should be chosen such that bulk atoms are not allowed
to move to prevent the bulk lattice parameters from changing.

Atoms whose fractional |c| coordinate is at or below ``above_c`` are fixed
(``F F F``). By default, the other atoms may move only along |c|
(``F F T``). VASP interprets these flags along the unit-cell vectors, not
along the Cartesian axes. If |c| is not perpendicular to the surface,
movement along |c| therefore also has an in-plane component.

The utility does not modify the unit cell or the atomic positions. It warns
if the vacuum gap between the top and bottom of the slab is smaller than
10 Å.

**Usage**

.. code-block:: console

    $ viperleed poscar vasp_relax 0.20 <POSCAR_IN >POSCAR_OUT
    $ viperleed poscar vasp_relax 0.35 --all_directions <POSCAR_IN >POSCAR_OUT

**Additional Options**

- ``above_c``: (required) the fraction of the |c| vector above
  which to allow atoms to move. Must be strictly between zero and one.
- ``--all_directions``: allow the atoms above ``above_c`` to move along all
  three unit-cell vectors (``T T T``). Atoms at or below ``above_c`` remain
  fixed. Default: only allow movement along |c|.
