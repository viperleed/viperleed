.. include:: /substitutions.rst

.. _bulkdoubleiter:

BULKDOUBLING_MAX
================

BULKDOUBLING_MAX (corresponds to Fortran LITER) defines the maximum number
of layer-doubling iterations used to compute the scattering amplitudes of
the bulk. See :ref:`BULKDOUBLEEPS`  for more information on layer doubling.

**Default**: BULKDOUBLING_MAX = 10

**Syntax**:

::

   BULKDOUBLING_MAX = 8

**Acceptable values**: Positive integers

.. note::
    If ``BULKDOUBLING_MAX = n``, the layer-doubling scheme will end up stacking
    a maximum of :math:`2^n` layers for the bulk while seeking convergence
    of the scattering matrices. If no convergence is achieved with the default
    value (\ :math:`2^{10} = 1024` layers), it's likely that something else is
    wrong (e.g., geometry input/:ref:`POSCAR` file). Large values for
    BULKDOUBLING_MAX will generally make the layer doubling converge to
    something, but this might be wrong (it might show up as very large noise
    on some |IV| curves, or some |IV| curves being a few orders of magnitude
    too much/too little intense)! In normal conditions, the convergence
    criterion on :ref:`BULKDOUBLEEPS`  should be satisfied much earlier
    than after BULKDOUBLING_MAX iterations.

.. versionchanged:: 0.15.0
    In a domain calculation (with :ref:`DOMAIN<domain>`), BULKDOUBLING_MAX can be
    given in the main PARAMETERS file, and applies to all domains. A
    domain that does not set it takes the value of the main file; the
    inherited value is noted as a comment in the PARAMETERS file of the
    domain. A value given in the PARAMETERS file of a domain overrides
    the main one for that domain only. Earlier, the parameter was
    ignored in the main file, and each domain used its own value or the
    default.
