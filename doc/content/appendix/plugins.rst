.. include:: /substitutions.rst

.. _plugins:

=====================
Plugins for ViPErLEED
=====================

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


Using plugins
-------------

Install an external plugin in the same Python environment as ViPErLEED,
usually with

.. code-block:: bash

    python -m pip install <plugin-name>

There is nothing else to do: ViPErLEED discovers the plugin the next time it
runs. Plugins are only *loaded* (i.e., their code is imported) when one of
their extensions is actually used.

ViPErLEED skips (with a warning in the log) extensions that cannot be loaded,
for example because of a missing dependency of the plugin, as well as
extensions that clash with others (see :ref:`plugin_clashes`).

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

To see which extensions ViPErLEED finds, which package provides them, and
which ones are skipped (and why), run

.. code-block:: bash

    viperleed plugins

For example

.. code-block:: console

    $ viperleed plugins --load --prefix gui
    Extensions:
        gui.window.editor = some_plugin.gui:Editor
            from some-plugin 1.0 (external)
            loaded
        gui.window.plotter = some_plugin.gui:Plotter
            from some-plugin 1.0 (external)
            load failed: ModuleNotFoundError: No module named 'pyqtgraph'
    Skipped extensions:
        gui.window.Viewer = other_plugin.gui:Viewer
            from other-plugin 2.0 (external)
            skipped: keys differ only in case: 'gui.window.Viewer', 'gui.window.viewer'
        gui.window.viewer = some_plugin.gui:Viewer
            from some-plugin 1.0 (external)
            skipped: keys differ only in case: 'gui.window.Viewer', 'gui.window.viewer'

Pass ``--prefix`` to list only some of the extensions (e.g.,
``--prefix calc.backend``), ``--load`` to also import each extension and
report those that cannot be loaded, and ``--no-plugins`` to see what is
available without external plugins. The same is available as
``python -m viperleed.plugins``. See also :ref:`cli_plugins`.

.. note::
    External plugins are developed independently of ViPErLEED. Please report
    problems with an external plugin to its authors (e.g., via its issue
    tracker), not to the ViPErLEED developers.


.. _develop_plugins:

Developing ViPErLEED plugins
----------------------------

Registering extensions
^^^^^^^^^^^^^^^^^^^^^^

A plugin registers its extensions as
`entry points <https://packaging.python.org/en/latest/specifications/entry-points/>`__
in the ``viperleed.plugins`` group. The name of each entry point is a dotted
*key* of the form ``<component>.<extension point>.<name>``, and its value is
the object that implements the extension. For example, in the
:file:`pyproject.toml` of your plugin:

.. code-block:: toml

    [project.entry-points.'viperleed.plugins']
    'calc.backend.search.jax' = 'viperleed_jax.backend:JaxSearch'
    'calc.parameters.jax'     = 'viperleed_jax.parameters:JaxParameters'

The first parts of the key (e.g., ``calc.backend.search``) select which
extension point of ViPErLEED the extension is for. They define what the
object is expected to be (typically a subclass of a ViPErLEED base class).
The last part of the key (e.g., ``jax``) is the name of the extension. Keys
contain only letters, digits, underscores, and dashes, separated by dots.

The extension points currently known are:

- ``calc.backend.<role>.<name>``: implementations of a step of a |calc|
  run, e.g., the structure search;
- ``calc.parameters.<name>``: additional |calc| parameters;
- ``gui.window.<name>``: windows of the graphical user interface.

Extensions for extension points that this version of ViPErLEED does not know
are accepted. They may be used by a newer version of ViPErLEED. Make your
plugin require a suitable version of ``viperleed`` among its dependencies.


Keep imports cheap
^^^^^^^^^^^^^^^^^^

ViPErLEED discovers extensions by reading only the metadata of the installed
packages, without importing them. The module of an extension is imported only
when the extension is used. **Importing the modules that define your
extensions must be cheap:** perform heavy imports (e.g., of large numerical
libraries) inside the functions or methods that need them, rather than at the
top of the module. Importing your module must also not change the state of
ViPErLEED. If importing an extension hangs, it can be interrupted with
:kbd:`Ctrl+C`: the last message in the log (at debug level) names the
extension being loaded.


Information about your plugin
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

ViPErLEED reads information about a plugin (e.g., its name, version,
summary, authors, and URLs) from the standard metadata of the package that
provides it. It uses them, for example, in log messages, and in the
:guilabel:`About` dialog of :ref:`windows<plugin_gui_windows>`. Fill in the
``name``, ``version``, ``description``, ``authors``, and ``urls`` fields of
the ``[project]`` table of your :file:`pyproject.toml`. Provide a URL for
reporting problems (e.g., ``Issues``).


.. _plugin_gui_windows:

Windows of the graphical user interface
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Extensions with key ``gui.window.<name>`` appear as buttons in the window
that opens when starting the ViPErLEED graphical user interface. Windows
of core plugins come first, then those of external plugins, sorted by key.
With ``--no-plugins``, the windows of external plugins are not shown.
The target of the entry point must be a subclass of
``viperleed.gui.window.ViPErLEEDWindow`` (a ``QMainWindow``) that
can be created without arguments. For example:

.. code-block:: toml

    [project.entry-points.'viperleed.plugins']
    'gui.window.my_tool' = 'my_plugin.window:MyToolWindow'

Your class may define the following class attributes:

- ``selector_icon``: the path to the image shown on the button, relative to
  the top-level package of the module that defines the class. For example,
  ``selector_icon = 'icons/my_tool.png'`` for :file:`my_plugin/icons/my_tool.png`.
  Include the image in the package data of your plugin. Buttons have no text
  labels: make the image (about 200×122 pixels) self-explanatory. Without an
  image, the button shows the name of the extension. The image is loaded from
  a file on disk: it is not found if your plugin is imported directly from a
  zip file (a normal installation, e.g., with ``pip``, is never zipped).
- ``about_text``: optional rich text (a subset of HTML) about your window.

Every window has an :guilabel:`About` menu. For windows of external plugins,
it shows, separately from the information about ViPErLEED itself, which plugin
provides the window (name, version, and authors, from the metadata of your
package), that it is not part of ViPErLEED, and where to report problems: the
URL labelled ``Issues`` (or ``Bug Tracker``, ...), or ``Homepage``. Your
``about_text`` goes there too. The text of the dialog scrolls if it does not
fit into the screen.

After creating your window (i.e., after its ``__init__`` returns), the
selector sets its ``extension`` attribute to the ``Extension`` it was loaded
from. This also decides whether the window is part of ViPErLEED core
(``is_core``). Your ``__init__`` may access the dialog (attribute
``about_dialog``, created when first accessed), e.g., to change its title:
its text is updated when the extension is set. To change the text about your
window, set ``about_text`` rather than editing the text of the dialog, which
is rebuilt then.

If your window reimplements ``closeEvent`` (e.g., to ask whether to save
changes), it must call ``super().closeEvent(event)`` to accept the event,
rather than only ``event.accept()``. Otherwise, the :guilabel:`About` dialog
of the window is not closed together with it, and the selector notices that
the window was closed only when the window is deleted, rather than at once.

A window that cannot be loaded (e.g., because of a missing dependency) gets
a disabled button, with the reason in its tooltip. Errors raised while
creating the window are shown in a message box.


.. _plugin_clashes:

Clashes between extensions
^^^^^^^^^^^^^^^^^^^^^^^^^^

Each key identifies a single extension. Keys are compared ignoring case:
for example, ``calc.backend.search.Jax`` and ``calc.backend.search.jax``
clash.

- An extension of an external plugin that uses the same key as one of a core
  plugin is skipped, with a warning.
- When two or more external plugins use the same key, all of their extensions
  with that key are skipped, with a warning. Users have to uninstall all but
  one of them.
- When the keys of extensions of external plugins differ only in case (also
  within the same plugin), all of these extensions are skipped, with a warning.

Choose names for your extensions that are unlikely to be used by others
(e.g., the name of your plugin). Prefer lowercase keys.


The plugin API
^^^^^^^^^^^^^^

The public interface for discovering and loading extensions is module
``viperleed.plugins.api``. It is the only module of ``viperleed.plugins``
meant to be imported by plugins and other code (modules whose name
starts with an underscore are private):

.. code-block:: python

    from viperleed.plugins import api as plugins_api

    for extension in plugins_api.iter_extensions('calc.backend'):
        print(extension.key, extension.distribution)

Its main functions are:

- ``iter_extensions(prefix)``: yield handles to the extensions whose key
  starts with ``prefix`` (e.g., ``'calc.backend'``), matching whole parts of
  the key only;
- ``get_extension(key)``: return the handle of the extension with ``key``;
- ``load_extensions(prefix, base=None)``: load all the extensions selected by
  ``prefix``, skipping those that fail;
- ``iter_skipped_extensions(prefix)``: yield the extensions that were found
  but are skipped (e.g., because of a clash), each with the reason;
- ``set_external_plugins_enabled(enabled)`` and
  ``external_plugins_enabled()``: the programmatic equivalent of
  ``--no-plugins``. Pass ``NO_PLUGINS_ARG`` on the command line of ViPErLEED
  subprocesses when ``external_plugins_enabled()`` is ``False``.

A handle (``Extension``) gives the ``key``, ``name``, ``extension_point``,
and ``distribution`` (name, version, summary, authors, and URLs of the
package that provides the extension) without importing any plugin code. Its
``load(base=None)`` method imports and returns the object, optionally
checking that it is a subclass of ``base``, and raises ``PluginLoadError``
if this fails. See the docstrings in the module for details.

Other parts of ViPErLEED are not part of the plugin API, unless documented
otherwise: use them at your own risk, as they may change without notice.


.. note::
    **For ViPErLEED developers:** the extensions of core plugins are
    registered in the same way, in the :file:`pyproject.toml` of ViPErLEED.
    Entry points are only read when ViPErLEED is installed: after changing
    them, re-install your :ref:`editable copy<editable_install>` with
    ``python -m pip install -e .``.
