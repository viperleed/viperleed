.. include:: /substitutions.rst

.. _domain:

DOMAIN
======

The DOMAIN parameter defines a file source for optimization using
domains, i.e. when multiple structures are optimized at the same time.
See also the page about :ref:`Domain calculations<domain_calculation>`.

**Default:** None

Syntax
------

::

   DOMAIN 1x1 = ~/LEED/Fe2O3_1x1_supercell2x1       ! absolute path to files for domain 1, named 1x1
   DOMAIN 2x1 = ~/LEED/Fe2O3_2x1                    ! absolute path to files for domain 2, named 2x1
   ! alternative:
   DOMAIN 1x1 = Tensors/Tensors_003.zip    ! relative path with Tensors_003.zip as a file
   ! or:
   DOMAIN 1x1 = Tensors/Tensors_003        ! relative path; will first check if the directory exists, but otherwise also accept Tensors_003.zip as a file

A unique name should be defined for each domain on the left-hand side. If no
names are defined, the domains will be numbered instead. The right-hand side
accepts paths to either directories or to Tensors.zip files.
Paths can be absolute or relative. When given as a relative path, the directory
in which |calc| was started is considered first. Then, the temporary
directory in which calculations are executed (see also :ref:`how_to_run` and
the ``--work`` :ref:`command-line argument<cli_calc>`) is searched.
Input files from the different domains will then be compared to determine if a
new reference calculation is needed. If the source is a Tensors.zip file, the
input files saved in the .zip archive will be compared.
If they are compatible (i.e. same number and order of beams, same unit cell,
same energy range etc.), then no further reference calculation is executed,
and the Tensor files are used as-is. Their energy range may be wider than
the main one: all domains run with the :ref:`THEO_ENERGIES` and
:ref:`BEAMINCIDENCE` of the main PARAMETERS file, which are also written
to the PARAMETERS file of each domain, and with the main :ref:`IVBEAMS`
file, which is copied to each domain directory.
If the right-hand side is a directory
instead, the program will first check for existing Tensors files in that
directory, and check them as described above. If no Tensors files are found,
or if the Tensors files are incompatible, the target path will be searched
for the required input files, and a new reference calculation will be executed.
If the directory contains both Tensors and input files (e.g., a POSCAR) in
its root, the input files in the root take precedence over their copies in the
most recent Tensors. Files that are missing from the root are taken from the
Tensors. An IVBEAMS file in the domain directory is ignored; the one in the
Tensors is used only to check compatibility.
The Deltas file that belongs to the Tensors used (e.g., Deltas_003.zip for
Tensors_003.zip, from the Deltas folder next to the Tensors folder) is also
taken, so that existing delta files are reused rather than recalculated.
When the right-hand side is a Tensors.zip file, or a directory that is not a
direct subfolder of the one in which |calc| was started, the results of the
domain are stored in a ``Domain_<name>`` directory (as also happens when two
domains share the same path). The Tensors.zip file used is then copied to
its Tensors folder, next to the Deltas, with the next free number there
(e.g., as Tensors_003.zip if ``Domain_<name>`` already contains
Tensors_002.zip), so that no earlier Tensors and Deltas are overwritten.
Later calculations can then continue from that directory.

The order of the beams that counts is the one in which the Tensor files were
calculated, not the one in the IVBEAMS file. All domains use the order of the
:ref:`BEAMLIST` of the domain with the largest surface unit cell (the first one
listed, if several have the same size), which may depend on the plane group of
that domain. Thus, a domain may need a new reference calculation when its
Tensors come from a separate calculation with the same IVBEAMS, or when the
order of the domains changes. A new reference calculation is always needed
when the beams of the Tensors cannot be determined because their
:file:`refcalc-fd.out` file is missing or unreadable.

The target directories or Tensor archives
must contain the following input files:

-   :ref:`PARAMETERS` (most parameters from the subfolders will be ignored,
    but those relevant to interpreting the respective POSCAR files are
    required)
-   :ref:`POSCAR`
-   :ref:`VIBROCC`

In Tensor archives, an :ref:`IVBEAMS` file is also required in order to check
compatibility with other sources. If a :ref:`PHASESHIFTS` file is present and
compatible with the input, it will be used; otherwise, a new PHASESHIFTS file
will be generated automatically.

.. versionchanged:: 0.13.0
    Relative ``DOMAIN`` paths also consider the folder in which |calc| was
    started. In earlier versions, only the work directory was searched.

.. versionchanged:: 0.16.0
    Parameters that only apply to the individual domains (e.g.,
    :ref:`SITE_DEF<sitedef>` or :ref:`LAYER_CUTS<layer_cuts>`) are rejected
    in the main PARAMETERS file whenever ``DOMAIN`` is given. Earlier,
    they were rejected only if :ref:`RUN` contained a domain search,
    and silently ignored otherwise.
    Parameters that affect the whole calculation can be given in the main
    PARAMETERS file, and are inherited by the domains that do not set them
    (see :ref:`domain_calc_parameters`). The values of
    :ref:`FILAMENT_WF<filwf>`, :ref:`V0_REAL<muftin>`, and
    :ref:`V0_Z_ONSET<v0_z_onset>` must be the same in the main and in the
    domain PARAMETERS files.
    The values of :ref:`ATTENUATION_EPS<attenuation_eps>` must also be the
    same: the main PARAMETERS file uses it to select the beams of the whole
    calculation.

.. versionchanged:: 0.16.0
    Input files in the root of a domain directory take precedence over
    their copies in the most recent Tensors of that directory. Earlier,
    the input files in the Tensors were used. The Deltas file of the
    Tensors used is taken as well, and the Tensors used are copied to
    the Tensors folder of ``Domain_<name>``, with the next free number,
    when the results of the domain are stored there.

.. versionchanged:: 0.16.0
    All domains take :ref:`THEO_ENERGIES`, :ref:`BEAMINCIDENCE` and
    :ref:`IVBEAMS` from the main directory. Earlier, domains with
    compatible Tensor files kept their own values unless a reference
    calculation was requested, which gave wrong R factors when their
    energy range was wider than the main one.

.. versionchanged:: 0.16.0
    The beams of the Tensors of each domain, and their order, are compared
    with those of the whole calculation to decide whether the domain needs a
    new reference calculation. The order in the IVBEAMS file is irrelevant.
