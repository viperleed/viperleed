.. include:: /substitutions.rst

.. _plugins:

=================
ViPErLEED Plugins
=================

.. versionadded:: 0.16.0

ViPErLEED can be extended by plugins. Each plugin contributes one or more
*extensions*: for example, an alternative implementation of a step of a |calc|
run (a *backend*), parameters for |calc|, or a new window of the graphical
user interface. There are two kinds of plugins:

- **Core plugins** come with ViPErLEED: they are the parts of ViPErLEED itself
  that are implemented as plugins. They are always available.
- **External plugins** are Python packages installed separately, next to
  ViPErLEED, whether they are developed by the ViPErLEED developers (e.g.,
  viperleed-jax) or by others. ViPErLEED finds them automatically.

Both kinds of plugins use the same mechanism: anyone can develop an external
plugin as described in :ref:`develop_plugins`.

These plugins are not related to the :ref:`imagej_plugins`, which are
plugins for :term:`ImageJ` for extracting |IV| curves from experimental data.

-  :ref:`use_plugins`
      For users of |calc| and of the graphical user interface: installing
      plugins, running ViPErLEED without them, and listing those installed.
-  :ref:`develop_plugins`
      For authors of plugins: how to register, document, and implement
      extensions.
-  :ref:`calc_plugins` of |calc|
      Selecting the backends of plugins, their parameters, and the known
      external plugins for |calc|.


.. toctree::
    :hidden:

    using
    developing
