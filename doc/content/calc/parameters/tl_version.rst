.. include:: /substitutions.rst

.. _tl_version:

TL_VERSION
==========

TL_VERSION specifies which version of the TensErLEED code should be used.
ViPErLEED will look for TensErLEED code in the directory specified by the
``--tensorleed`` argument or the ``VIPERLEED_TENSORLEED`` environment variable
(see the :ref:`How to run section<how_to_run>`). If ``TL_VERSION`` is not set,
ViPErLEED will use the latest version found in the specified directory.

**Default:** Pick the latest version number found in the ``tensorleed``
directory.

**Allowed values:** Valid version numbers (e.g., ``2.0.0``)

**Syntax:**

::

   TL_VERSION = 2.0.0
   TL_VERSION = v1.7.6

If the specified version is not found, execution will stop.

Version numbers use the canonical format ``v<major>.<minor>.<patch>`` to
denote major, minor and patch updates. The ``v`` prefix is optional.
Versions prior to ``v2.0.0`` will also be recognized when given in the
legacy format of ``v<major>.<minor><patch>``.

In a :ref:`domain calculation<domain_calculation>`, all domains use the
TensErLEED version of the main |PARAMETERS| file. A different TL_VERSION in
the |PARAMETERS| file of a domain is ignored, with a warning.

.. versionchanged:: 0.14.2
    Added support for TensErLEED v2.1.0. TensErLEED versions v1.7.2 to v1.7.6
    and v2.0.0 compute wrong tensors for the topmost layer, which affects
    delta amplitudes, structure searches and error curves (but not the I(V)
    curves of reference calculations). A warning is now logged when one of
    these versions is used.

.. versionchanged:: 0.15.0
    Added support for TensErLEED v2.1.1. All earlier TensErLEED versions
    compute wrong tensors for layers with only one atom per surface unit cell
    when the surface has a larger unit cell than the bulk (a superstructure).
    This affects delta amplitudes, structure searches and error curves that
    displace atoms of such layers, but not reference calculations. A warning
    is now logged when a reference calculation computes such tensors with an
    earlier version. We recommend upgrading to TensErLEED v2.1.1.

    In a domain calculation, a TL_VERSION in the |PARAMETERS| file of a
    domain is now ignored, with a warning. Earlier, it was used for the
    reference calculation and the delta amplitudes of that domain, while
    the search used the version of the main |PARAMETERS| file.

.. versionchanged:: 0.15.1
    TensErLEED versions v1.7.2 to v2.1.1 compute wrong tensors for every
    layer with tensor output below a layer without tensor output, unless
    the latter is the topmost layer (see :ref:`TENSOR_OUTPUT<tensor_output>`).
    This affects delta amplitudes, structure searches and error curves that
    displace atoms of these layers, but not reference calculations. A warning
    is now logged when a reference calculation computes such tensors with one
    of these versions. We recommend computing tensors for all layers or for
    none. The bug is fixed from TensErLEED v2.1.2 on.
