.. include:: /substitutions.rst

.. _run:

===
RUN
===

RUN defines what parts of the TensErLEED package should be run.

**Default:** 0-3

**Allowed values:** list of integers and/or integer ranges, with integers
0-3, or single integers up to 6. Instead of the integers, also the aliases
in the table can be used:

+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| RUN | Action                                                                                   | Aliases                                       |
+=====+==========================================================================================+===============================================+
| 0   | Initialization                                                                           | ``initialization, initialisation, init, ini`` |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 1   | Reference calculation                                                                    | ``refcalc, ref, fd``                          |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 11  | |R-Factor| calculation (automatically inserted after reference calculation,              | ``rfactor, rfac``                             |
|     | if experimental beam file is found)                                                      |                                               |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 12  | |R-Factor| calculation based on :ref:`Superpos<super_pos>` results                       | ``rfacsuper``                                 |
|     | (automatically inserted after superpos calculation,                                      |                                               |
|     | if experimental beam file is found)                                                      |                                               |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 2   | DeltaAmplitudes                                                                          | ``deltaamplitudes, deltas, delta, del``       |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 3   | Search                                                                                   | ``search``                                    |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 31  | :ref:`Superpos<super_pos>`  calculation (automatically inserted after search)            | ``superpos, super, sup``                      |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 4   | :ref:`Domain calculation<domain_calculation>`                                            | ``domains, domain, dom``                      |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 5   | :ref:`Error calculation<error_calculation>`                                              | ``error, err``                                |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+
| 6   | :ref:`Full-dynamic optimization<Fdoptimization>`                                         | ``opt, optimize, fdopt``                      |
+-----+------------------------------------------------------------------------------------------+-----------------------------------------------+

Syntax
------

::

   RUN = 0-3 1
   RUN = 0
   RUN = ini     ! same as RUN = 0
   RUN = 1       ! will automatically be changed to '0 1'
   RUN = 0 3 1   ! runs initialization, search, and a final reference calculation. Requires pre-existing deltas.
   RUN = ref-search ref   ! same as 1-3 1

Initialization will always be run, even if the leading 0 is not there. Indices
1–3 are meant to be performed in that order, and any other (without data from
a previous run) will fail.

Index 4 is a helper index for :ref:`domain calculations<domain_calculation>`,
and requires the :ref:`DOMAIN` parameter: without it, RUN is rejected. When a
domain calculation is started, the input files for the different domains are
checked for compatibility. Index 4 is resolved when it is reached: it runs
reference calculations only for the domains that need one at that moment
(e.g., because their Tensor files are missing or incompatible), then
DeltaAmplitudes and Search. If no domain needs a reference calculation, it
proceeds straight to DeltaAmplitudes and Search. Since a search changes the
structures of all domains, an index 4 after a search runs reference
calculations for all domains. An explicit index 1 always runs reference
calculations for all domains, wherever it stands in RUN. With several search
blocks in :ref:`DISPLACEMENTS`, a search runs all blocks before the next index
is reached: ``RUN = 4 4`` runs all blocks, reference calculations for all
domains, then all blocks again. In ``RUN = 2 3 2 3``, instead, the second
``2 3`` continues with the next block.

It is recommended to specify the segments of a domain calculation explicitly
(e.g., ``RUN = 2-3 1`` if compatible Tensor files exist for all domains, or
``RUN = 1-3`` to rerun reference calculations for all of them). In that case,
the program will try to execute the specified segments, and stop if that's not
possible (e.g., if no reference calculation was specified, but the Tensors are
missing or incompatible). Use index 4 where it adds something, i.e., to run
reference calculations only for the domains without usable Tensor files.

.. versionchanged:: 0.15.0
    Index 4 is resolved when it is reached, rather than replaced by
    ``2 3`` or ``1 2 3`` at initialization. With ``RUN = 1 4 1``, the
    domains that need a reference calculation at the start no longer
    get a second one at the index 4. An index 1 runs reference
    calculations for all domains also after other segments. Index 4
    without :ref:`DOMAIN` is an error.
