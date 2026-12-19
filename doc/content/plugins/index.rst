.. include:: /substitutions.rst

.. _plugins:

=================
ViPErLEED Plugins
=================

ViPErLEED can be extended by plugins. Each plugin contributes one or more
*extensions*: for example, an alternative implementation of a step of a |calc|
run, or a new window of the graphical user interface. There are two kinds of
plugins:

- **Core plugins** come with ViPErLEED: they are the parts of ViPErLEED itself
  that are implemented as plugins. They are always available.
- **External plugins** are Python packages installed separately, next to
  ViPErLEED, whether they are developed by the ViPErLEED developers (e.g.,
  viperleed-jax) or by others. ViPErLEED finds them automatically.

Both kinds of plugins use the same mechanism: anyone can develop an external
plugin as described in :ref:`develop_plugins`.

Known external plugins for ViPErLEED and its components:

- |calc|

    * `viperleed-jax <https://github.com/viperleed/viperleed-jax>`__


.. toctree::
    :maxdepth: 1

    using
    developing
