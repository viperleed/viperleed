.. include:: /substitutions.rst

.. _calc_plugins:

==================
Plugins for |calc|
==================

.. versionadded:: 0.16.0

Plugins add to |calc|, e.g., other backends (i.e., programs that perform
some of the steps of a calculation, such as the structure search) and their
own parameters. See :ref:`use_plugins` for how to install them, and
:ref:`BACKEND` for the backends that come with ViPErLEED.

.. _use_calc_plugins:

Backends and parameters of plugins
==================================

Plugins for |calc| may provide *backends*, i.e., other implementations of
some of the steps of a calculation (e.g., the structure search). Select them
with the :ref:`BACKEND` parameter. Plugins may also add their own parameters
to the :ref:`PARAMETERS` file, e.g., to configure their backends.

The parameters of a plugin are used whenever one of the backends of the same
plugin is selected via :ref:`BACKEND`, for any role, whatever :ref:`RUN`
contains: they are read and checked even if none of the sections that run
uses that backend. Otherwise, they are ignored with a warning. This counts as
a minor warning for :ref:`HALTING`: with ``HALTING = 1``, |calc| stops
before running any section. A parameter that neither ViPErLEED nor any of the
installed plugins knows is an error. So are the parameters of external
plugins when these are disabled via ``--no-plugins``.

Known external plugins
======================

The following external plugins for |calc| are known. Each of them has its
own documentation: see there for how to install and use it. Anyone can
develop further plugins (see :ref:`develop_plugins`), and have them listed
here (see :ref:`plugin_listing`).

.. _calc_plugin_viperleed_jax:

viperleed-jax
-------------

A structure search that calculates the changes of the amplitudes on the fly
from the tensors of the :ref:`reference calculation<ref-calc>`, using
`JAX <https://docs.jax.dev>`__, rather than from
:ref:`delta amplitudes<sec_deltas>`. It provides:

- a backend for the ``search`` role, named ``viperleed-jax`` (also ``jax``,
  ``viperleed_jax``, or ``vlj``), selected with

  ::

     BACKEND search = viperleed-jax

- its own parameters, whose names start with ``VLJ_``. They are used only if
  its search backend is selected (see :ref:`use_calc_plugins`).

Developed by: the ViPErLEED developers

Documentation: https://www.viperleed.org/projects/viperleed-jax/

Source code: https://github.com/viperleed/viperleed-jax
