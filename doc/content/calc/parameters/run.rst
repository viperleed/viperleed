.. include:: /substitutions.rst

.. _run:

===
RUN
===

RUN defines what parts of the TensErLEED package should be run.

**Default:** 0-3

**Allowed values:** space-separated list of sections and/or ranges of
sections. A section is given by its number or by its name in the table
below, or one of its aliases. Aliases are not case sensitive, and the
underscores in them are optional (e.g., ``fd_opt`` and ``fdopt`` are
equivalent). Longer and shorter forms of the same words are also accepted
(e.g., ``calc`` or ``calculation``, ``optimize`` or ``optimise``). Names
that start with an alias are also accepted (e.g., ``superposition``), and
are interpreted as the section with the longest such alias, provided they
consist only of letters, digits and underscores. Spaces cannot be used
inside a name, as they separate items in RUN. Names never contain hyphens:
use ``ref_calc`` and ``fd_opt``, not ``ref-calc`` and ``fd-opt``.

A range is written as ``start-stop`` or ``start:stop`` (see
:ref:`conventions_ranges`), where each end is a number or a name (e.g.,
``1-3``, ``ref-search``, ``1:search`` are all the same). Ranges contain
only the sections of the main chain, initialization, reference
calculation, delta amplitudes, search and superpos (i.e., 0, 1, 2, 3 and
31), in this order: both ends must be on this chain, and the range
contains the sections from ``start`` to ``stop`` (e.g., ``0-3`` is
``0 1 2 3``, ``search-superpos`` is ``3 31``). A range may also end with
an |R-factor| calculation: ``11`` if it starts at 0 or 1, as the
|R-factor| of the reference calculation (e.g., ``0-11`` is ``0 1 11``,
``ref-rfac`` is ``1 11``), and ``12`` from any start, as the |R-factor|
of the superpos calculation, which the range then includes (e.g.,
``3-12`` is ``3 31 12``, ``0-12`` is ``0 1 2 3 31 12``). A range never
adds 11 or 12 by itself (``0-2`` is ``0 1 2``), and 11 and 12 never
start a range. The other sections (domain calculation, error calculation
and full-dynamic optimization, i.e., 4, 5 and 6) are listed separated by
spaces (e.g., ``1-3 5``, not ``1-5``). Ranges with any other end (e.g.,
``1-5``, ``ref-opt``), ranges ending with 11 after a start past the
reference calculation (e.g., ``2-11``), and reversed ranges (e.g.,
``3-1``) are not valid.

+-----+----------------------------------+-----------------------------------+
| RUN | Action                           | Aliases (examples)                |
+=====+==================================+===================================+
| 0   | Initialization                   | ``init``, ``ini``,                |
|     |                                  | ``initialize``,                   |
|     |                                  | ``initialization``                |
+-----+----------------------------------+-----------------------------------+
| 1   | Reference calculation            | ``ref``, ``fd``, ``refcalc``,     |
|     |                                  | ``reference_calculation``,        |
|     |                                  | ``full_dynamic``, ``fd_calc``     |
+-----+----------------------------------+-----------------------------------+
| 11  | |R-Factor| calculation           | ``rfac``, ``rfactor``,            |
|     | (automatically inserted after    | ``r_factor``                      |
|     | reference calculation, if        |                                   |
|     | experimental beam file is found) |                                   |
+-----+----------------------------------+-----------------------------------+
| 12  | |R-Factor| calculation based on  | ``rfacsuper``, ``rfac_super``,    |
|     | :ref:`Superpos <super_pos>`      | ``rfactor_superpos``,             |
|     | results (automatically inserted  | ``rfac_sup``                      |
|     | after superpos calculation, if   |                                   |
|     | experimental beam file is found; |                                   |
|     | see also :ref:`BACKEND`)         |                                   |
+-----+----------------------------------+-----------------------------------+
| 2   | DeltaAmplitudes                  | ``del``, ``delta``, ``deltas``,   |
|     |                                  | ``delta_calculation``,            |
|     |                                  | ``deltaamplitudes``               |
+-----+----------------------------------+-----------------------------------+
| 3   | Search                           | ``search``, ``structure_search``, |
|     |                                  | ``struct_search``                 |
+-----+----------------------------------+-----------------------------------+
| 31  | :ref:`Superpos <super_pos>`      | ``sup``, ``super``, ``superpos``  |
|     | calculation (automatically       |                                   |
|     | inserted after search; performed |                                   |
|     | by the search backend, see       |                                   |
|     | :ref:`BACKEND`)                  |                                   |
+-----+----------------------------------+-----------------------------------+
| 4   | :ref:`Domain calculation         | ``dom``, ``domain``, ``domains``, |
|     | <domain_calculation>`            | ``domain_calculation``            |
+-----+----------------------------------+-----------------------------------+
| 5   | :ref:`Error calculation          | ``err``, ``error``, ``errors``,   |
|     | <error_calculation>`             | ``error_calculation``             |
+-----+----------------------------------+-----------------------------------+
| 6   | :ref:`Full-dynamic optimization  | ``opt``, ``optimize``, ``fdopt``, |
|     | <Fdoptimization>`                | ``fd_opt``,                       |
|     |                                  | ``full_dynamic_optimization``     |
+-----+----------------------------------+-----------------------------------+

.. versionchanged:: 0.15.0
   More aliases are accepted (e.g., ``fd_opt`` or ``structure_search``).
   A name that starts with an alias is interpreted as the section with
   the longest matching alias. In earlier versions, it was interpreted
   as the first section with a matching alias, so that, e.g., ``fd_opt``
   was a reference calculation. Names do not contain hyphens, so
   ``ref-calc`` and ``fd-opt`` are not valid (use ``ref_calc`` and
   ``fd_opt``). Numbers and names are now interchangeable as the ends of
   a range (e.g., ``ref-search`` is ``1-3``). Ranges contain only the
   sections of the main chain (0, 1, 2, 3 and 31), possibly followed by
   an |R-factor| calculation (11 or 12). In earlier versions, a range
   starting with a name ran only its first section (e.g., ``ref-search``
   was ``1``), while a range of numbers included every number between
   its ends that is a section: ranges that reach any other section
   (e.g., ``1-5``, which was ``1 2 3 4 5``) now raise an error. List
   those sections separated by spaces instead (e.g., ``1-3 4 5``).
   Ranges with more than two ends now raise an error (see
   :ref:`conventions_ranges`).

Syntax
------

::

   RUN = 0-3 1
   RUN = 0
   RUN = ini     ! same as RUN = 0
   RUN = 1       ! will automatically be changed to '0 1'
   RUN = 0 3 1   ! runs initialization, search, and a final reference calculation. Requires pre-existing deltas.
   RUN = ref:search ref   ! same as 1-3 1
   RUN = ref-search 5     ! same as 1-3 5
   RUN = 1-11             ! same as 1 11

Initialization will always be run, even if the leading 0 is not there. Indices
1–3 are meant to be performed in that order, and any other (without data from
a previous run) will fail.

Index 4 is a helper index for :ref:`domain calculations<domain_calculation>`,
and requires the :ref:`DOMAIN` parameter: without it, RUN is rejected. When a
domain calculation is started, the input files for the different domains are
checked for compatibility. Index 4 is resolved when it is reached: it runs
reference calculations only for the domains that need one at that moment
(e.g., because their Tensor files are missing or incompatible), then the
search, preceded by DeltaAmplitudes if the search backend needs them (see
below). If no domain needs a reference calculation, it proceeds straight to
DeltaAmplitudes (if needed) and Search. Since a search changes the
structures of all domains, an index 4 after a search runs reference
calculations for all domains. An explicit index 1 always runs reference
calculations for all domains, wherever it stands in RUN. With several search
blocks in :ref:`DISPLACEMENTS`, a search runs all blocks before the next index
is reached: ``RUN = 4 4`` runs all blocks, then reference calculations for all
domains. It should then run all blocks again, but this does not work at
present: the second pass has no displacements, and its search usually fails.
The same holds for ``RUN = 1-3 1-3``, also without domains (see
`Issue #107 <https://github.com/viperleed/viperleed/issues/107>`__).
To repeat the search, start a new calculation instead.
In ``RUN = 2-3 2-3``, the second ``2-3`` continues with the next block.

It is recommended to specify the segments of a domain calculation explicitly
(e.g., ``RUN = 2-3 1`` if compatible Tensor files exist for all domains, or
``RUN = 1-3`` to rerun reference calculations for all of them). In that case,
the program will try to execute the specified segments, and stop if that's not
possible (e.g., if no reference calculation was specified, but the Tensors are
missing or incompatible). Use index 4 where it adds something, i.e., to run
reference calculations only for the domains without usable Tensor files.

.. versionchanged:: 0.16.0
    Index 4 is resolved when it is reached, rather than replaced by
    ``2 3`` or ``1 2 3`` at initialization. With ``RUN = 1 4 1``, the
    domains that need a reference calculation at the start no longer
    get a second one at the index 4. An index 1 runs reference
    calculations for all domains also after other segments. Index 4
    without :ref:`DOMAIN` is an error.

The sections that run also depend on the backends selected with
:ref:`BACKEND`. Some search backends do not need the delta amplitudes
(section 2). When such a backend is selected, section 2 does not run before
a search: ranges skip it (e.g., ``RUN = 1-3`` runs ``0 1 3``), as do the
default RUN (if RUN is not given) and a domain calculation (index 4), and
section 2 is not inserted before the search of the next block of
:ref:`DISPLACEMENTS`. If section 2 is listed explicitly before a search
(e.g., ``RUN = 1 2 3``), it is skipped, with a warning. Section 2 runs if no
search follows it (e.g., ``RUN = 1-2``), for example to calculate the delta
amplitudes for a later run with another search backend.

Superpos (31) is part of the *search unit*, and is performed by the search
backend selected with :ref:`BACKEND`. Some search backends calculate superpos
and the |R-factor| (12) as part of the search. When such a backend is
selected, 31 and 12 are not inserted after a search, and those that directly
follow a search in RUN are skipped (with a warning, if listed explicitly). If
such a backend cannot run superpos on its own, giving 31 or 12 without a
search right before them (e.g., ``RUN = 31``) is an error.
