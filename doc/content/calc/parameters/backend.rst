.. include:: /substitutions.rst

.. _backend:

=======
BACKEND
=======

BACKEND selects which implementation (*backend*) performs each of the steps
(*roles*) of a |calc| run that can be performed by different programs.
ViPErLEED comes with the backends listed below (the *core* backends). Other
backends can be provided by external :ref:`plugins<plugins>`, e.g., backend
``viperleed-jax`` for the ``search`` role (see :ref:`calc_plugins`). When
external plugins are disabled via ``--no-plugins``, only the core backends
are available: selecting another one is an error.

+-----------------+----------------------------------------------+----------------+
| Role            | Steps                                        | Core           |
|                 |                                              | backends       |
+=================+==============================================+================+
| ``phaseshifts`` | Calculation of phase shifts during the       | ``eeasisss``   |
|                 | :ref:`initialization`, if no suitable        | (default)      |
|                 | :ref:`PHASESHIFTS` file is available         |                |
+-----------------+----------------------------------------------+----------------+
| ``refcalc``     | :ref:`Reference calculations<ref-calc>`,     | ``tenserleed`` |
|                 | also during the :ref:`full-dynamic           | (default)      |
|                 | optimization<fdoptimization>`                |                |
+-----------------+----------------------------------------------+----------------+
| ``deltas``      | :ref:`Delta amplitudes<sec_deltas>`          | ``tenserleed`` |
|                 |                                              | (default)      |
+-----------------+----------------------------------------------+----------------+
| ``search``      | :ref:`Structure search<sec_search>`, and     | ``tenserleed`` |
|                 | the :ref:`superpos<super_pos>`               | (default)      |
|                 | calculation that follows it (also when       |                |
|                 | requested on its own)                        |                |
+-----------------+----------------------------------------------+----------------+
| ``errorcalc``   | :ref:`Error calculation<error_calculation>`  | ``tenserleed`` |
|                 |                                              | (default)      |
+-----------------+----------------------------------------------+----------------+

The ``tenserleed`` backends use TensErLEED. The ``tenserleed`` error
calculation always uses the delta amplitudes and the superpos of TensErLEED,
whatever backends are selected for the other roles. The ``eeasisss``
backend uses :ref:`EEASiSSS<eeasisss_compile>`
:cite:p:`rundgrenElasticElectronatomScattering2007`, which is distributed
together with TensErLEED in the viperleed-tensorleed repository (see
:ref:`install_tensorleed`).

Backends for different roles can be mixed freely, as long as each of them
supports the calculation (e.g., some backends may require the outputs of
another one). Before starting the first section, ViPErLEED checks that all
the backends that may be needed can be used, and stops if any of them cannot.
The log file lists the backends used for each role, and the package that
provides them (with its version).

The search backend owns the *search unit*: the
:ref:`structure search<sec_search>` (section 3) and the
:ref:`superpos<super_pos>` calculation (section 31) of the best structure
found, whose |R factor| is then
:ref:`calculated<r-factor_calculation>` (section 12). Some search backends also
calculate the superpos and the |R factor| as part of the search. When such
a backend is selected, sections 31 and 12 that directly follow a search in
:ref:`RUN` are executed by the search backend itself. If such a backend
cannot run superpos on its own, requesting sections 31 or 12 without a
search before them (e.g., ``RUN = 31``) is an error.

Plugins may also add parameters, e.g., to configure their backends. These
parameters are used whenever a backend of the same plugin is selected via
BACKEND, for any role, whatever :ref:`RUN` contains: they are read and
checked even if none of the sections that run uses that backend. Otherwise,
they are ignored with a warning. This counts as a minor warning for
:ref:`HALTING`: with ``HALTING = 1``, |calc| stops before running any
section. A parameter that neither ViPErLEED nor any of the installed plugins
knows is an error. So are the parameters of external plugins when these are
disabled via ``--no-plugins`` (see :ref:`Using plugins<no_plugins>`).

**Default:** ``BACKEND phaseshifts = eeasisss``, and ``tenserleed`` for all
other roles.

**Allowed values:** the name of a backend available for the role, or one of
its alternative names. Names are not case sensitive.

**Syntax:**

::

   BACKEND search = tenserleed
   BACKEND phaseshifts = eeasisss

BACKEND can be given multiple times, once for each role. If the same role is
given more than once, the last one is used. Giving an unknown role, or a
backend that is not available, is an error. The error message lists the
backends that are available.

In a :ref:`calculation with multiple structural domains<domain_calculation>`,
the :ref:`PARAMETERS` of each domain inherit the backends selected in the
main :ref:`PARAMETERS` file. Phase shifts are calculated separately for each
domain: the :ref:`PARAMETERS` of a domain can select a different
``phaseshifts`` backend. The backends of all other roles perform the
calculations for all domains at once: they are always those of the main
:ref:`PARAMETERS` file. If a domain selects a different one, it is ignored,
with a warning. All these backends must support multiple domains.

.. versionadded:: 0.16.0
