.. include:: /substitutions.rst

.. _use_plugins:

=============
Using plugins
=============

.. versionadded:: 0.16.0

Install an external plugin in the same Python environment as ViPErLEED,
usually with

.. code-block:: bash

    python -m pip install <plugin-name>

There is nothing else to do: ViPErLEED discovers the plugin the next time it
runs. Plugins are only *loaded* (i.e., their code is imported) when one of
their extensions is actually used.

The documentation of each part of ViPErLEED describes how to use what
plugins add to it: see :ref:`calc_plugins`.

Windows that plugins add to the graphical user interface appear as buttons in
the window that opens when starting it (see :ref:`viperleed gui<cli_gui>`),
after those of ViPErLEED itself. If a window cannot be loaded, its button is
disabled, and its tooltip says why. The :guilabel:`About` menu of a window of
an external plugin says which plugin provides the window, where its
documentation is (if the plugin gives a URL for it), and where to report
problems.

ViPErLEED skips (with a warning in the log) extensions that cannot be loaded,
for example because of a missing dependency of the plugin, as well as
extensions that clash with others (see :ref:`plugin_clashes`).

.. _no_plugins:

To run ViPErLEED without any external plugin, for example to check whether
a problem comes from a plugin, pass ``--no-plugins`` to any ViPErLEED
command-line tool, before or after the name of the tool. For example

.. code-block:: bash

    viperleed calc --no-plugins
    viperleed --no-plugins gui

ViPErLEED then behaves as if no external plugin were installed: their
extensions are neither used nor imported, and they are listed as skipped by
:ref:`viperleed plugins<list_plugins>`. Core plugins are always available.


.. _list_plugins:

Listing the installed plugins
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To see which extensions ViPErLEED finds, which package provides them, which
ones are skipped (and why), and where the packages that provide them are
documented, run

.. code-block:: bash

    viperleed plugins

For example

.. code-block:: console

    $ viperleed plugins --load --prefix gui
    Extensions:
        gui.window.editor = some_plugin.gui:Editor
            from some-plugin 1.0 (external)
            loaded
        gui.window.pattern_simulator = viperleed.gui.leedsim.mainwindow_old:LEEDPatternSimulator
            from viperleed 0.16.0 (core)
            loaded
        gui.window.plotter = some_plugin.plotter:Plotter
            from some-plugin 1.0 (external)
            load failed: ModuleNotFoundError: No module named 'pyqtgraph'
    Skipped extensions:
        gui.window.Viewer = other_plugin.gui:Viewer
            from other-plugin 2.0 (external)
            skipped: keys differ only in case: 'gui.window.Viewer', 'gui.window.viewer'
        gui.window.viewer = some_plugin.gui:Viewer
            from some-plugin 1.0 (external)
            skipped: keys differ only in case: 'gui.window.Viewer', 'gui.window.viewer'
    Documentation:
        some-plugin: https://example.org/some-plugin/docs
        viperleed: https://www.viperleed.org

The last part lists, once, each package that gives the URL of its
documentation in its metadata, with the URL (here, ``other-plugin`` gives
none).
Pass ``--prefix`` to list only some of the extensions (e.g.,
``--prefix calc.backend``), ``--load`` to also import each extension and
report those that cannot be loaded, and ``--no-plugins`` to see what is
available without external plugins. The same is available as
``python -m viperleed.plugins``. See also :ref:`cli_plugins`.

.. note::
    External plugins are developed independently of ViPErLEED. Please report
    problems with an external plugin to its authors (e.g., via its issue
    tracker), not to the ViPErLEED developers.
