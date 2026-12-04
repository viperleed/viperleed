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
only the sections of the main chain,
initialization, reference calculation, delta amplitudes, search and
superpos (i.e., 0, 1, 2, 3 and 31), in this order: both ends must be on
this chain, and the range contains the sections from ``start`` to
``stop`` (e.g., ``0-3`` is ``0 1 2 3``, ``search-superpos`` is
``3 31``). A range may also end with an |R-factor| calculation:
``11`` if it starts at 0 or 1, as the |R-factor| of the reference
calculation (e.g., ``0-11`` is ``0 1 11``, ``ref-rfac`` is ``1 11``),
and ``12`` from any start, as the |R-factor| of the superpos
calculation, which the range then includes (e.g., ``3-12`` is
``3 31 12``, ``0-12`` is ``0 1 2 3 31 12``). A range never adds 11 or
12 by itself (``0-2`` is ``0 1 2``), and 11 and 12 never start a range.
The other sections (domain calculation, error calculation and
full-dynamic optimization, i.e., 4, 5 and 6) are listed separated by
spaces (e.g., ``1-3 5``, not ``1-5``). Ranges with any other end (e.g.,
``1-5``, ``ref-opt``), ranges ending with 11 after a start past the
reference calculation (e.g., ``2-11``), and reversed ranges (e.g.,
``3-1``) are not valid.

+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| RUN | Action                                                                                   | Aliases (examples)                                 |
+=====+==========================================================================================+====================================================+
| 0   | Initialization                                                                           | ``init``, ``ini``, ``initialize``,                 |
|     |                                                                                          | ``initialization``                                 |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 1   | Reference calculation                                                                    | ``ref``, ``fd``, ``refcalc``,                      |
|     |                                                                                          | ``reference_calculation``, ``full_dynamic``,       |
|     |                                                                                          | ``fd_calc``                                        |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 11  | |R-Factor| calculation (automatically inserted after reference calculation,              | ``rfac``, ``rfactor``, ``r_factor``                |
|     | if experimental beam file is found)                                                      |                                                    |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 12  | |R-Factor| calculation based on :ref:`Superpos<super_pos>` results                       | ``rfacsuper``, ``rfac_super``,                     |
|     | (automatically inserted after superpos calculation,                                      | ``rfactor_superpos``, ``rfac_sup``                 |
|     | if experimental beam file is found)                                                      |                                                    |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 2   | DeltaAmplitudes                                                                          | ``del``, ``delta``, ``deltas``,                    |
|     |                                                                                          | ``delta_calculation``, ``deltaamplitudes``         |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 3   | Search                                                                                   | ``search``, ``structure_search``,                  |
|     |                                                                                          | ``struct_search``                                  |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 31  | :ref:`Superpos<super_pos>`  calculation (automatically inserted after search)            | ``sup``, ``super``, ``superpos``                   |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 4   | :ref:`Domain calculation<domain_calculation>`                                            | ``dom``, ``domain``, ``domains``,                  |
|     |                                                                                          | ``domain_calculation``                             |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 5   | :ref:`Error calculation<error_calculation>`                                              | ``err``, ``error``, ``errors``,                    |
|     |                                                                                          | ``error_calculation``                              |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+
| 6   | :ref:`Full-dynamic optimization<Fdoptimization>`                                         | ``opt``, ``optimize``, ``fdopt``, ``fd_opt``,      |
|     |                                                                                          | ``full_dynamic_optimization``                      |
+-----+------------------------------------------------------------------------------------------+----------------------------------------------------+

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
and should only be used together with the :ref:`DOMAIN`  parameter.
If index 4 is specified in RUN, the input files for the different domains
will be checked for compatibility; if Tensor files exist for all domains
and are compatible, the calculation will proceed straight to DeltaAmplitudes
and Search. Otherwise, reference calculations will be run as needed for the
domains. Note that you can also specify domains by the :ref:`DOMAIN` parameter
and use RUN as normal, without setting it to 4. In that case, the program will
try to execute the specified segments, and stop if that's not possible (e.g.,
if no reference calculation was specified, but the Tensors are missing or
incompatible).
