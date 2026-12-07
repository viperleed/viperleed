.. _lmax:

LMAX
====

LMAX defines the maximum angular momentum number to be used in the spherical
harmonics expansion, used for calculating the scattering matrices within each
layer. In general, this is determined by the :ref:`PHASESHIFTMIN`  parameter,
based on the maximum phase-shift values at a given energy. The LMAX parameter
can be used to instead fix it to a constant value for all energies, or to
define upper and lower bounds.

**Default**: Determined by :ref:`PHASESHIFTMIN`, minimum 6

**Syntax**:

::

   LMAX = 9     ! Use a constant LMAX=9 at all energies
   LMAX = 6-11  ! Base LMAX on PHASESHIFT_EPS, but keep between bounds 6 and 11. Equivalent: '6:11' or '6 11'

**Acceptable values**: one or two integer values between 1 and 18

.. versionchanged:: 0.11.0
   A single LMAX value sets only one bound; the other one is determined
   by :ref:`PHASESHIFTMIN`. If LMAX is not given and the maximum LMAX
   determined by :ref:`PHASESHIFTMIN` is smaller than 6, the determined
   value becomes the lower bound and 6 the upper one. Before version
   0.11.0, the determined value was used in this case.

   .. warning::
      From version 0.11.0 to 0.14, a single LMAX value is not constant
      at all energies, and LMAX may be smaller than 6 even if LMAX is
      not given. Both are fixed in version 0.15.0.

.. versionchanged:: 0.15.0
   A single LMAX value is used at all energies again, as described
   above. If LMAX is not given and the maximum LMAX determined by
   :ref:`PHASESHIFTMIN` is smaller than 6, 6 is used.

Energy-dependent LMAX values are used in the reference calculation
(TensErLEED version 1.61 and higher). Delta calculations will use
the highest LMAX, filling missing matrix elements (from Tensors with
lower LMAX) with zeroes.

Because the :ref:`PHASESHIFTMIN` uses a relatively low cutoff ("fine") by
default, most calculations can be accelerated by setting an upper bound
for LMAX.
