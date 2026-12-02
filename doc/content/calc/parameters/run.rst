.. include:: /substitutions.rst

.. _run:

===
RUN
===

RUN defines what parts of the TensErLEED package should be run.

**Default:** 0-3

**Allowed values:** list of integers and/or integer ranges, with integers
0-3, or single integers up to 6. Instead of the integers, also the section
names in the table, or their aliases, can be used. Aliases are not case
sensitive, and the underscores in them are optional (e.g., ``fd_opt`` and
``fdopt`` are equivalent). Longer and shorter forms of the same words are
also accepted (e.g., ``calc`` or ``calculation``, ``optimize`` or
``optimise``). Names that start with an alias are also accepted (e.g.,
``superposition``), and are interpreted as the section with the longest
such alias, provided they consist only of letters, digits and
underscores. Spaces cannot be used inside a name, as they separate items
in RUN. Names never contain hyphens. A colon joins two names, or a
number and a name, into a range (e.g., ``ref:search``, ``1:search``).
A hyphen separates a range only between two numbers (e.g., ``1-3``).
A range with at least one name walks the main chain of sections
(initialization, reference calculation, delta amplitudes, search and
superpos, i.e., 0, 1, 2, 3 and 31) between its ends, plus the two ends
themselves (e.g., ``ref:search`` is ``1 2 3``, ``search:superpos`` is
``3 31``, ``ref:opt`` is ``1 2 3 6``, and ``2:err`` is ``2 3 5``). A
range of two numbers instead includes every number between its ends
that is a section (e.g., ``2-5`` is ``2 3 4 5``, and ``1-6`` is
``1 2 3 4 5 6``).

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
|     | (automatically inserted after superpos calculation,                                      | ``rfactor_superpos``                               |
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
   was a reference calculation. Hyphens are accepted only to separate
   ranges of numbers (e.g., ``1-3``): names do not contain hyphens (so
   ``ref-calc`` and ``fd-opt`` are not valid, use ``ref_calc`` and
   ``fd_opt``) and ranges of names use a colon (``ref:search``, not
   ``ref-search``). A range with a name walks only the main chain
   (0, 1, 2, 3 and 31) plus its two ends, while a range of numbers
   still includes every number that is a section. In earlier versions,
   a range starting with a name ran only its first section (e.g.,
   ``ref-search`` was ``1``), while a range starting with a number also
   included every number between its ends that is a section (e.g.,
   ``2-err`` was ``2 3 4 5``): the error message for such a range
   suggests the range of numbers that gives the same sections (``2-5``)
   where the one with a colon would give fewer.

Syntax
------

::

   RUN = 0-3 1
   RUN = 0
   RUN = ini     ! same as RUN = 0
   RUN = 1       ! will automatically be changed to '0 1'
   RUN = 0 3 1   ! runs initialization, search, and a final reference calculation. Requires pre-existing deltas.
   RUN = ref:search ref   ! same as 1-3 1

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
