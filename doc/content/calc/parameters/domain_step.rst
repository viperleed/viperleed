.. include:: /substitutions.rst

.. _domain_step:

DOMAIN_STEP
===========

DOMAIN_STEP defines the step of the area fraction of the domains in the
domain search, i.e., the grid on which the relative weight of the domains
is varied. See also the page about
:ref:`Domain calculations<domain_calculation>`.

**Default:** 0.01 (i.e., 1 %)

**Allowed values:** a fraction larger than 0 and at most 1, written with
a decimal point or an exponent (recommended); alternatively, an integer
percent between 1 and 100 (not recommended, see below)

**Syntax:**

::

   DOMAIN_STEP = 0.05     ! steps of 5 %
   DOMAIN_STEP = 5e-2     ! the same
   DOMAIN_STEP = 5        ! the same, as an integer percent (not recommended)

When fitting multiple domains, one weight parameter per domain is added to the
search. These parameters are varied freely, but renormalized to sum to 100%,
resulting in an effective N-1 free parameters, with N the number of domains.
DOMAIN_STEP defines the step width for these parameters, so increasing the
value may speed up the search.

How the value is read depends on how it is written: a value with a decimal
point or an exponent (e.g., ``0.05``, ``.05``, ``5e-2``, ``1.0``) is a
fraction, an integer without them (e.g., ``5``) is a percentage. Mind the
difference between ``1`` and ``1.0``:

-  ``DOMAIN_STEP = 1`` is a step of 1 %, i.e., the finest grid,
-  ``DOMAIN_STEP = 1.0`` is a step of 100 %, i.e., each domain is either
   absent or covers the whole surface.

Since ``1`` is easily mistaken for ``1.0``, |calc| logs a warning when
``DOMAIN_STEP = 1`` is given. Write ``0.01`` instead to avoid it. A fraction
of exactly 1 (e.g., ``1.0``, ``1.``, or ``1e0``) also logs a warning, as it
is a step of 100 %; a step of 1 % is ``0.01``. Values like ``10.0`` or
``1e1`` are fractions larger than 1, and therefore invalid.

The step must divide 100 % evenly, because the variation is performed with
integer-valued parameters, with the lowest value (1) always corresponding to
0% and the highest value corresponding to 100%. The valid steps are thus
1, 2, 4, 5, 10, 20, 25, 50, and 100 % (i.e., 0.01, 0.02, 0.04, 0.05, 0.1,
0.2, 0.25, 0.5, and 1.0). Any other value is rounded to the nearest valid
step, with a warning. A value exactly halfway between two valid steps is
rounded to the smaller (finer) one; any value below 1 % (e.g., ``0.001``
or ``5e-5``) becomes 1 %. For example, ``0.03`` and ``3`` both give a step
of 2 %, and ``38`` gives a step of 50 %.

.. versionchanged:: 0.16.0
   DOMAIN_STEP accepts a fraction (e.g., ``0.05``). A value that does not
   divide 100 % evenly is rounded to the nearest valid step with a warning,
   rather than being rejected.
