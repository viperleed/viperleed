.. include:: /substitutions.rst

.. _domain_calculation:

===================
Domain calculations
===================

If multiple structures coexist on the sample, then the experimental beams are
an incoherent superposition of the beam sets diffracted from each of the
different structural domains. This means that the different structures must be
optimized at the same time to optimize the |R factor| between calculated and
experimental |IV| curves. This page covers how the structure of the input files
for ViPErLEED changes when domains are present.

.. tip::
    While domain calculations can be run from scratch (i.e., including the
    :ref:`reference calculations<ref-calc>`) from multiple sets of input files,
    a way to get more user control is to first execute reference calculations
    separately for the different structures, then start the domain calculation
    from the :file:`Tensors_<index>.zip` :ref:`files<tensorszip>` produced
    by those reference calculations. This way, one can verify the correct
    execution of the :ref:`initialization` for each domain, that the detected
    symmetries are sensible, that the theoretical beam sets for the different
    domains are as expected, etc., before launching into the simultaneous
    optimization of the structures.

.. note::
    :term:`TensErLEED` requires the different structures to be calculated
    on the same surface supercell, i.e. with the same unit cell in the
    :ref:`POSCAR` file, and the same :ref:`SUPERLATTICE` parameter for
    each domain. Since changing the unit-cell size may change the detected
    symmetry, the :ref:`SYMMETRY_CELL_TRANSFORM` parameter allows defining
    a base unit cell and linking redundant atoms by translational symmetry.

In addition to the surface unit cell and the :ref:`SUPERLATTICE` parameter, the
following settings must also be the same in each of the reference calculations
(it is recommended to fix the :ref:`PARAMETERS` explicitly):

-  :ref:`THEO_ENERGIES`
-  :ref:`LMAX`
-  :ref:`BEAMINCIDENCE`
-  :ref:`IVBEAMS`

.. _run_domains:

Running the domain calculations
-------------------------------

To execute a domain calculation, set up a base folder (\ :file:`my_domain_calc`
in :numref:`list_domains_inputs`) containing all the normal input files,
except for the ones specifically concerned with the structures,
i.e., **without** :ref:`POSCAR` and :ref:`VIBROCC`. Likewise, the
:ref:`PARAMETERS` file should contain **no** parameters concerned with
interpretation of |POSCAR| or |VIBROCC|, such as, e.g., :ref:`BULK_REPEAT`,
:ref:`ELEMENT_MIX`, :ref:`SITEDEF`, etc.; if any such parameter is present,
|calc| will raise an error.
Finally, in the |PARAMETERS| file, **do define** the :ref:`DOMAIN`
parameter once for each of the domains that should be included. The
:ref:`DOMAIN` parameter can point to an absolute or relative path from
which the input data for a given domain should be fetched. The path may
point to a complete :file:`Tensors_<index>.zip` :ref:`file<tensorszip>`
(e.g., :file:`my_domain_2/Tensors/Tensors_005.zip` in
:numref:`list_domains_inputs`) or to a folder containing the
:ref:`usual input files<list_input_files>` for a reference calculation
(:ref:`EXPBEAMS` and :ref:`DISPLACEMENTS` files in the subfolder are ignored),
as those in :file:`my_domain_1` of :numref:`list_domains_inputs`. If
the target path is a directory in which previous ViPErLEED calculations
have been executed, |calc| will check whether there is a :file:`Tensors`
folder, and fetch the highest-number :file:`Tensors_<index>.zip` file.
For more information, see the :ref:`DOMAIN` page. Use the :ref:`DOMAIN_STEP`
parameter to define the step width for domain-area variations, as a
fraction of the surface area (e.g., ``DOMAIN_STEP = 0.05`` for steps of 5 %).

.. _list_domains_inputs:
.. code-block:: console
    :caption: Example directory tree with inputs for a domain calculation.

    my_domain_calc/
    ├── my_domain_1/       <-- Use input files, requires reference calculation
    │   ├── PARAMETERS
    │   ├── POSCAR
    │   ├── VIBROCC
    │   ├── IVBEAMS        <-- Not used
    │   └── DISPLACEMENTS  <-- Not used
    ├── my_domain_2/       <-- Use most recent Tensors
    │   ├── Tensors/
    │   │   ├── ...
    │   │   └── Tensors_005.zip
    │   ├── PARAMETERS     <-- Use Tensors_005 instead of this
    │   ├── POSCAR         <-- Use Tensors_005 instead of this
    │   └── VIBROCC        <-- Use Tensors_005 instead of this
    ├── EXPBEAMS.csv
    ├── DISPLACEMENTS
    └── PARAMETERS


You can then run |calc| :ref:`as usual<cli_calc>`.
:numref:`list_domains_outputs` shows the tree structure at the end of the
domain calculation. All structure-specific output files (e.g., :ref:`poscar`,
:ref:`vibrocc`) are collected in the respective domain subfolders (i.e.,
:file:`my_domain_1` and :file:`my_domain_2`). Instead, output concerning all
domains taken together will go to the main :file:`my_domain_calc` folder (e.g.,
the :ref:`searchprogresspdf` file and the |R-factor| :ref:`plots<Rfactorplots>`
after the :ref:`super_pos`).

.. _list_domains_outputs:
.. code-block:: console
    :caption:
        Same directory tree as in :numref:`list_domains_inputs` after execution
        of a domain calculation.

    my_domain_calc/
    ├── history/           <-- Created by bookkeeper, for the main directory
    │   └── t000.r001_<timestamp>/
    │       └── ...
    ├── my_domain_1/       <-- Use input files, requires reference calculation
    │   ├── history/       <-- Created by bookkeeper, for my_domain_1
    │   │   ├── ...
    │   │   └── t001.r001_<timestamp>/
    │   │       └── ...
    │   ├── OUT/           <-- Created by calc at end
    │   │   ├── POSCAR
    │   │   ├── VIBROCC
    │   │   └── ...
    │   ├── SUPP/          <-- Created by calc at end
    │   │   ├── POSCAR_bulk
    │   │   └── ...
    │   ├── Tensors/       <-- Created by calc at end
    │   │   └── Tensors_001.zip
    │   ├── history.info   <-- Created by bookkeeper, for my_domain_1
    │   ├── IVBEAMS        <-- Copied from my_domain_calc/
    │   ├── PARAMETERS
    │   ├── PARAMETERS_ori
    │   ├── POSCAR
    │   ├── POSCAR_ori
    │   ├── VIBROCC
    │   ├── VIBROCC_ori
    │   └── DISPLACEMENTS  <-- Not used
    │
    ├── my_domain_2/       <-- Use most recent Tensors
    │   ├── history/       <-- Created by bookkeeper, for my_domain_2
    │   │   ├── ...
    │   │   └── t005.r001_<timestamp>/
    │   │       └── ...
    │   ├── OUT/           <-- Created by calc at end
    │   │   ├── POSCAR
    │   │   ├── VIBROCC
    │   │   └── ...
    │   ├── SUPP/          <-- Created by calc at end
    │   │   ├── POSCAR_bulk
    │   │   └── ...
    │   ├── Tensors/
    │   │   ├── ...
    │   │   └── Tensors_005.zip
    │   ├── history.info   <-- Created by bookkeeper, for my_domain_2
    │   ├── IVBEAMS        <-- Extracted from Tensors_005.zip
    │   ├── PARAMETERS
    │   ├── PARAMETERS_ori <-- The unused one
    │   ├── POSCAR
    │   ├── POSCAR_ori     <-- The unused one
    │   ├── VIBROCC
    │   └── VIBROCC_ori    <-- The unused one
    │
    ├── OUT/
    │   ├── Rfactor_analysis_superpos.pdf
    │   ├── Search_progress.pdf
    │   └── ...
    ├── DISPLACEMENTS
    ├── EXPBEAMS.csv
    ├── history.info       <-- Created by bookkeeper, for the main directory
    ├── IVBEAMS            <-- Created by calc from EXPBEAMS.csv
    ├── PARAMETERS
    ├── PARAMETERS_ori
    └── viperleed-calc-<timestamp>.log

To specify which segments should be run, use the :ref:`RUN` parameter as
usual, e.g., ``RUN = 2-3 1`` to optimize the domains starting from compatible
:file:`Tensors.zip` files, followed by a final reference calculation for the
result of the optimization. An explicit reference calculation (``1`` in
:ref:`RUN`) is always executed for all domains. Alternatively, ``RUN = 4 1``
can be used as a shorthand: ``4`` runs reference calculations only for the
domains that need one (e.g., those without compatible :file:`Tensors.zip`
files), then the delta-amplitudes calculation and the search. A ``4`` that
follows a search runs reference calculations for all domains, as the search
changes all their structures. However, as discussed above, it is recommended
to run the reference calculations separately beforehand for better control.

.. versionchanged:: 0.16.0
    ``RUN = 4`` is resolved when it is reached during execution, rather
    than replaced at initialization by ``2-3`` or ``1-3``.

.. warning::
    It is important to execute an explicit reference calculation at the end
    of a multi-domain optimization, especially if additional multi-domain
    optimizations are planned. In fact, subsequent steps will always start
    from the most recent :file:`Tensors` of each domain, i.e., the structure
    at the most recent reference calculation.
    See also `Issue #337 <https://github.com/viperleed/viperleed/issues/337>`__.

|bookkeeper| will automatically run both in the root directory (i.e.,
:file:`my_domain_calc`) as well as in all the domain subfolders (i.e.,
:file:`my_domain_1` and :file:`my_domain_2`), producing for each the usual
:file:`history` folder and :file:`history.info` file.\ [#fn_history_domains]_
As for a single-domain calculation, it will also copy the appropriate
:file:`OUT` files and rename the corresponding inputs with an ``_ori``
suffix, as displayed in :numref:`list_domains_outputs`. This ensures that each
following execution of |calc| will use the results from the previous one as
inputs (as long as each run ends with a reference calculation, see
`Issue #337 <https://github.com/viperleed/viperleed/issues/337>`__\ ).
See the :ref:`bookkeeper` page for more details.

.. warning::
    Notice that, for folder :file:`my_domain_2`, the files that are given an
    ``_ori`` suffix are those that were already present in the root folder
    before |calc| started. These are not the exact files that were taken as
    inputs: the latter were fetched from :file:`Tensors/Tensors_005.zip`.
    These files are normally the same, as long as a reference calculation
    was executed in :file:`my_domain_2` as the last step before starting
    the multi-domain calculation.
    See also `Issue #337 <https://github.com/viperleed/viperleed/issues/337>`__.


.. versionchanged:: 0.13.0
    In earlier versions of |calc|, the results of the calculations from each
    domain in a domain calculation would **not be copied back from the work**
    **folder**. They were thus also not processed by |bookkeeper|.

.. [#fn_history_domains]
    Since no :file:`Tensors` are created in the root directory of a
    multi-domain calculation, all :file:`history` subfolders there
    have names starting with ``t000``. For the same reason, all
    entries in the main :file:`history.info` file will have a
    ``# TENSORS    None`` field.


.. _domain_calc_parameters:

Parameters in the main and domain PARAMETERS files
--------------------------------------------------

Some parameters can be given in the main :ref:`PARAMETERS` file as well
as in the |PARAMETERS| file of a domain. A domain that does not give
one of those listed below takes the value of the main file, if it is
given there. The inherited value is noted in the |PARAMETERS| file of
the domain as a comment, marked ``[inherited]``. Parameters that
define the structure of a domain (e.g., :ref:`LAYER_CUTS<layer_cuts>`)
are an error in the main file: give them in the |PARAMETERS| file of
each domain.

-  Experiment-wide, the same for all domains: a value in a domain
   that differs from the one in the main file is an error.

   -  :ref:`FILAMENT_WF<filwf>`
   -  :ref:`V0_REAL<muftin>`
   -  :ref:`V0_Z_ONSET<v0_z_onset>`

-  Per domain: the value in the domain overrides the one in the main
   file for that domain only.

   -  :ref:`LAYER_STACK_VERTICAL<layer_stack_vertical>`
   -  :ref:`BULKDOUBLING_EPS<bulkdoubleeps>`
   -  :ref:`BULKDOUBLING_MAX<bulkdoubleiter>`
   -  :ref:`PHASESHIFT_EPS<phaseshiftmin>`

:ref:`ATTENUATION_EPS<attenuation_eps>` is not inherited. The value in
the main file selects the beams of the whole calculation, the one in a
domain is used for its reference calculation. If it is given in both
files, the two values must agree.

:ref:`MAX_TL_DISPLACEMENT<max_tl_displacement>` is given in the main
file only and applies to all domains; a value in the |PARAMETERS| file
of a domain is ignored with a warning.

.. versionchanged:: 0.16.0
    The parameters listed above can be given in the main PARAMETERS
    file, and are inherited by the domains. Earlier, they were ignored
    there, and each domain used its own value or the default.

Each domain uses the :ref:`BACKEND<backend>` selections of the main
file (this is not noted in the |PARAMETERS| file of the domain). Phase
shifts are calculated separately for each domain: the |PARAMETERS|
file of a domain can select a different ``phaseshifts`` backend, which
is used for that domain only. The backends of all other roles perform
the calculations for all domains at once: a different one in the
|PARAMETERS| file of a domain is ignored with a warning, and the one
of the main file is used.


The DISPLACEMENTS file for domains
----------------------------------

Instead of specifying :ref:`DISPLACEMENTS` in each of the input subfolders,
DISPLACEMENTS are defined in the main folder for all domains.
The syntax is similar to the way consecutive searches are specified, with an
extra header line specifying which domain is being addressed, e.g., for a
calculation with two domains called ``1x1`` and ``2x1``:

::

   == SEARCH z

     == DOMAIN 1x1

       = GEO_DELTA
       * L(1) z = -0.1 0.1 0.02
       * L(2) z = -0.05 0.05 0.025

     == DOMAIN 2x1

       = GEO_DELTA
       * L(1-2) z = -0.1 0.1 0.02
       * L(3) z = -0.05 0.05 0.025

.. note:: Indentation is allowed, but does not affect the functionality.


.. _domain_inputs_outside:

Fetching domain inputs from other filesystem locations
------------------------------------------------------

The :ref:`DOMAIN` parameter also supports the specification of other locations
from which inputs for each domain should be collected.
:numref:`list_domains_inputs_abs` shows an example of such a filesystem: inputs
for the domains defined in :file:`my_domain_calc/PARAMETERS` are to be fetched
from the :file:`domain_1_somewhere_else` and :file:`domain_2_somewhere_else`
folders. This section describes the differences that such a layout entails, as
compared to the simpler one in :numref:`list_domains_inputs`.

.. _list_domains_inputs_abs:
.. code-block:: console
    :caption:
        Example directory tree for a domain calculation with inputs
        for each domain stored at arbitrary locations on the filesystem.
        A better structure for the input tree is displayed in
        :numref:`list_domains_inputs`.

    my_domain_calc/
    ├── EXPBEAMS.csv
    ├── DISPLACEMENTS
    └── PARAMETERS

    domain_1_somewhere_else/
    ├── PARAMETERS
    ├── POSCAR
    ├── VIBROCC
    └── DISPLACEMENTS  <-- Not used

    domain_2_somewhere_else/
    └── Tensors/
        ├── ...
        └── Tensors_005.zip

In this case, |calc| will create new subfolders of :file:`my_domain_calc`,
uniquely named from either the user-given name or a progressive index, as
:file:`Domain_<name-or-index>`. Only the necessary input files for each domain
are copied there from the source directories.
:numref:`list_domains_outputs_abs` shows the structure of the
:file:`my_domain_calc` folder after execution. Notice that file
:file:`DISPLACEMENTS` was not copied from :file:`domain_1_somewhere_else`,
and only the most recent tensor file (\ :file:`Tensors_005.zip`) was
collected from :file:`domain_2_somewhere_else`.

.. _list_domains_outputs_abs:
.. code-block:: console
    :caption:
        Example directory tree at the end of a domain calculation with inputs
        fetched from arbitrary locations on the filesystem.

    my_domain_calc/
    ├── Domain_1/          <-- Created by calc at initialization
    │   ├── history/       <-- Created by bookkeeper, for Domain_1
    │   │   └── t001.r001_<timestamp>/
    │   │       └── ...
    │   ├── OUT/           <-- Created by calc at end
    │   │   ├── POSCAR
    │   │   ├── VIBROCC
    │   │   └── ...
    │   ├── SUPP/          <-- Created by calc at end
    │   │   ├── POSCAR_bulk
    │   │   └── ...
    │   ├── Tensors/       <-- Created by calc at end
    │   │   └── Tensors_001.zip
    │   ├── history.info   <-- Created by bookkeeper, for Domain_1
    │   ├── PARAMETERS
    │   ├── PARAMETERS_ori <-- Copied by calc from /domain_1_somewhere_else/
    │   ├── POSCAR
    │   ├── POSCAR_ori     <-- Copied by calc from /domain_1_somewhere_else/
    │   ├── VIBROCC
    │   └── VIBROCC_ori    <-- Copied by calc from /domain_1_somewhere_else/
    │
    ├── Domain_another/    <-- Created by calc at initialization
    │   ├── history/       <-- Created by bookkeeper, for Domain_another
    │   │   └── t005.r001_<timestamp>/
    │   │       └── ...
    │   ├── OUT/           <-- Created by calc at end
    │   │   ├── POSCAR
    │   │   ├── VIBROCC
    │   │   └── ...
    │   ├── SUPP/          <-- Created by calc at end
    │   │   ├── POSCAR_bulk
    │   │   └── ...
    │   ├── Tensors/       <-- Copied by calc from /domain_2_somewhere_else/
    │   │   └── Tensors_005.zip
    │   ├── history.info   <-- Created by bookkeeper, for Domain_another
    │   ├── PARAMETERS
    │   ├── POSCAR
    │   └── VIBROCC
    │
    ├── history/           <-- Created by bookkeeper, for the main directory
    │   └── t000.r001_<timestamp>/
    │       └── ...
    ├── OUT/
    │   ├── Rfactor_analysis_superpos.pdf
    │   ├── Search_progress.pdf
    │   └── ...
    ├── viperleed-calc-<timestamp>.log
    ├── EXPBEAMS.csv
    ├── DISPLACEMENTS
    ├── history.info       <-- Created by bookkeeper, for the main directory
    └── PARAMETERS


Execution then proceeds as described in :ref:`run_domains`, treating
:file:`my_domain_calc` as an independent folder. No further reference
is made to the original paths where the inputs were collected from.
In particular, all structure-specific output files will go to the
newly created subfolders, *not* to the original paths.

Additionally, the ``DOMAIN`` parameters in the |PARAMETERS| file of
the main directory (i.e., :file:`my_domain_calc/PARAMETERS`, as well
as :file:`my_domain_calc/OUT/PARAMETERS`) are automatically modified
to point to the newly created subfolders of :file:`my_domain_calc`
(i.e., :file:`Domain_1` and :file:`Domain_another` in
:numref:`list_domains_outputs_abs`).

.. versionchanged:: 0.13.0
    The main |PARAMETERS| file is updated such that each ``DOMAIN`` points
    to the subfolders of the directory in which |calc| was executed.
