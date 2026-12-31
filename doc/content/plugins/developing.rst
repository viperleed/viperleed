.. include:: /substitutions.rst

.. _develop_plugins:

============================
Developing ViPErLEED plugins
============================

.. versionadded:: 0.16.0

.. _plugin_registration:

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
    'calc.backend.search.viperleed-jax' = 'viperleed_jax.backend:JaxSearch'
    'calc.parameters.viperleed-jax' = 'viperleed_jax.parameters:JaxParameters'

The first parts of the key (e.g., ``calc.backend.search``) select which
extension point of ViPErLEED the extension is for. They define what the
object is expected to be (typically a subclass of a ViPErLEED base class).
The last part of the key (e.g., ``viperleed-jax``) is the name of the
extension. Keys contain only letters, digits, underscores, and dashes,
separated by dots.

The extension points currently known are:

- ``calc.backend.<role>.<name>``: implementations of a step of a |calc|
  run, e.g., the structure search (see :ref:`plugin_calc_backends`);
- ``calc.parameters.<name>``: additional |calc| parameters (see
  :ref:`plugin_calc_parameters`);
- ``gui.window.<name>``: windows of the graphical user interface (see
  :ref:`plugin_gui_windows`).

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


.. _plugin_docs:

Documenting your plugin
^^^^^^^^^^^^^^^^^^^^^^^

Keep the documentation of your plugin in its own repository, versioned
together with its code (e.g., as a `Sphinx <https://www.sphinx-doc.org>`__
project). Users of your plugin need to know, for example, how to install it,
which backends and parameters it provides, and what it does not support.
Document your parameters like those of ViPErLEED, e.g., with a page for each
of them (see :ref:`paramname`). If your backend does not support some
features (e.g., some of those of the :ref:`DISPLACEMENTS` file), list them in
your documentation, and refuse them in its ``check`` method (see
:ref:`plugin_calc_backends`).

Give the URL of your documentation in the ``urls`` of the ``[project]``
table of your :file:`pyproject.toml`, with the label ``Documentation``. For
example:

.. code-block:: toml

    [project.urls]
    Documentation = 'https://example.org/my-plugin/docs'
    Issues = 'https://example.org/my-plugin/issues'

ViPErLEED reads it, like the other URLs, from the metadata of your package.
It shows the URL to users in the output of
:ref:`viperleed plugins<list_plugins>`, in the :guilabel:`About` dialog of
your :ref:`windows<plugin_gui_windows>`, and in the warning that your
:ref:`parameters<plugin_calc_parameters>` are ignored because none of your
backends is selected.

The documentation of the plugins developed by the ViPErLEED developers
(e.g., viperleed-jax) is published together with these pages, as a
Read the Docs subproject of the ViPErLEED documentation, at
``https://www.viperleed.org/projects/<plugin-name>/``. It has the same look
as these pages, and appears in their search. You can host the documentation
of your plugin wherever you like (e.g., on Read the Docs). To refer to these
pages from a Sphinx project, use
`intersphinx <https://www.sphinx-doc.org/en/master/usage/extensions/intersphinx.html>`__,
e.g., with this in its :file:`conf.py`:

.. code-block:: python

    extensions = ['sphinx.ext.intersphinx']
    intersphinx_mapping = {
        'viperleed': ('https://www.viperleed.org/stable/', None),
        }

Then, for example, ``:ref:`viperleed:backend``` links to the page of the
:ref:`BACKEND` parameter.


.. _plugin_listing:

Listing your plugin
^^^^^^^^^^^^^^^^^^^

The known external plugins are listed in the documentation of the part of
ViPErLEED that they extend (e.g., in :ref:`calc_plugins`). To have your
plugin listed there, open an
`issue <https://github.com/viperleed/viperleed/issues>`__ on the ViPErLEED
repository. Give the name of your plugin, what it provides (e.g., its
backends and parameters, or its windows), and the URLs of its documentation
and of its source code. Plugins by others are maintained by their authors,
not by the ViPErLEED developers: users report problems with them to their
authors.


.. _plugin_clashes:

Clashes between extensions
^^^^^^^^^^^^^^^^^^^^^^^^^^

Each key identifies a single extension. Keys are compared ignoring case:
for example, ``calc.backend.search.Viperleed-Jax`` and
``calc.backend.search.viperleed-jax`` clash.

- An extension of an external plugin that uses the same key as one of a core
  plugin is skipped, with a warning.
- When two or more external plugins use the same key, all of their extensions
  with that key are skipped, with a warning. Users have to uninstall all but
  one of them.
- When the keys of extensions of external plugins differ only in case (also
  within the same plugin), all of these extensions are skipped, with a warning.

Choose names for your extensions that are unlikely to be used by others
(e.g., the name of your plugin). Prefer lowercase keys.


.. _plugin_api:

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


.. _plugin_extension_points:

Extension points of your own plugin
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Your plugin can be extended by other plugins (*add-ons*), in the same way as
ViPErLEED. For example, a plugin with a choice of optimizers can let add-ons
provide more of them. Define the extension points of your plugin under a
prefix of its own, e.g., ``my_plugin.optimizer``, and load their extensions
with the :ref:`plugin API<plugin_api>`:

.. code-block:: python

    from viperleed.plugins import api as plugins_api

    from my_plugin.optimizers import Optimizer

    optimizers = plugins_api.load_extensions('my_plugin.optimizer',
                                             base=Optimizer)

Add-ons register their extensions in the same entry-point group,
``viperleed.plugins``, as described in :ref:`plugin_registration`:

.. code-block:: toml

    [project.entry-points.'viperleed.plugins']
    'my_plugin.optimizer.fast-optimizer' = 'my_addon.optimizer:FastOptimizer'

Everything on this page applies to add-ons as well, e.g., the rules for
:ref:`clashes<plugin_clashes>` and ``--no-plugins``, and
``viperleed plugins --prefix my_plugin`` lists the add-ons of your plugin.
Prefixes such as ``calc`` and ``gui`` belong to ViPErLEED: do not define
extension points under them. Document your extension points (their prefix,
and what their extensions are expected to be), and make add-ons require a
suitable version of your plugin among their dependencies.

Use the parts of your plugin that are always available (e.g., its own
optimizers) directly in its code, and the registry of extensions only for
add-ons. Do not register them as extensions of your plugin: an add-on with
the same key would clash with them, and ViPErLEED would skip both.


.. _plugin_calc_backends:

Backends for |calc|
^^^^^^^^^^^^^^^^^^^

The steps of a |calc| run that can be performed by different programs are
called *roles*: ``phaseshifts``, ``refcalc``, ``deltas``, ``search``, and
``errorcalc``. An implementation of a role is a *backend*. Users select the
backend for each role with the :ref:`BACKEND` parameter, by its name or by
one of its aliases. The core backends (e.g., ``tenserleed``) are
registered in the same way as those of external plugins.

Register a backend with key ``calc.backend.<role>.<name>``. Its target must
be a subclass of the base class for its role, all defined in module
``viperleed.calc.backends.base``: ``PhaseshiftsBackend``,
``RefcalcBackend``, ``DeltasBackend``, ``SearchBackend``, or
``ErrorcalcBackend``. The exceptions are in module
``viperleed.calc.backends.errors``. The name of
the backend (the last part of the key) must be the same as its ``name``
class attribute. For example:

.. code-block:: toml

    [project.entry-points.'viperleed.plugins']
    'calc.backend.search.viperleed-jax' = 'viperleed_jax.backend:JaxSearch'

.. code-block:: python

    from viperleed.calc.backends.base import SearchBackend
    from viperleed.calc.backends.errors import BackendCheckError

    class JaxSearch(SearchBackend):
        name = 'viperleed-jax'
        aliases = ('jax', 'viperleed_jax', 'vlj')
        supports_domains = False
        includes_superpos_and_rfactor = True
        requires_deltas = False
        supp_files = ('jax_*.log',)

        def check(self, rpars):
            ...  # raise BackendCheckError if it can't be used

        def run(self, slab, rpars):
            ...

ViPErLEED creates an instance of the backend class (without arguments)
every time it uses it. The class attributes of a backend are:

- ``name``: the unique name of the backend;
- ``aliases``: alternative names that users may give in :ref:`BACKEND`.
  Names and aliases are compared ignoring case. They must be unique among
  the backends for the same role: a backend of a plugin whose name or alias
  is also the name or an alias of another backend is skipped, with a
  warning (see also :ref:`plugin_clashes`). Backends that come with
  ViPErLEED are never skipped;
- ``supports_domains``: whether the backend can be used in a
  :ref:`calculation with multiple structural domains<domain_calculation>`
  (default: ``False``). In this case, ``run`` receives the parameters of
  the main calculation, whose ``domainParams`` hold those of each domain.
  Not used for phase shifts, which are calculated for each domain
  separately;
- ``supp_files`` and ``out_files``: glob patterns of the files (or
  directories) produced by the backend in the work directory that should be
  stored in the :ref:`SUPP<supp_files>` and :ref:`OUT<output_files>`
  folders at the end of the calculation;
- ``includes_superpos_and_rfactor`` (only for search backends): whether
  ``run`` also calculates the I(V) curves of the best structure and their
  |R factor|, i.e., the work of sections 31 and 12 (default: ``False``).
  Such a backend must store the |R factor| in ``rpars.last_R``. Sections 31
  and 12 that directly follow a search in :ref:`RUN` are then skipped.
- ``requires_deltas`` (only for search backends): whether the search needs
  the delta amplitudes of section 2 (default: ``True``). If ``False``,
  section 2 does not run before the searches: a section 2 that comes before
  a search in :ref:`RUN` is skipped (e.g., ``1-3`` runs ``0 1 3``), with a
  warning if users list it explicitly. Section 2 still runs if no search
  follows it (e.g., ``1-2``).

The methods of a backend are:

- ``check(rpars)``: called once, before the first section of the
  calculation, for each backend that may be used. It should raise
  ``BackendCheckError``, with a message for users, if the backend cannot be
  used (e.g., unsupported parameters or missing inputs). The default
  implementation does nothing;
- ``run(slab, rpars, ...)``: performs the work. Its signature and return
  value depend on the role: see the docstrings of the base classes;
- ``superpos(slab, rpars)`` (only for search backends): calculates the
  I(V) curves of the best structure found (section 31, superpos), which
  is part of the search unit. It runs after each search (unless
  ``includes_superpos_and_rfactor`` is ``True``), and when users request
  section 31 on their own in :ref:`RUN`. Implement it unless ``run`` already
  does this work: without it, sections 31 and 12 cannot run on their own;
- ``numerical_library()``: returns a context manager, entered around every
  call to ``run`` (and ``superpos``). Use it, for example, to set up the numerical library
  that your backend needs. The default does nothing.

ViPErLEED logs which backend is used for each role, together with the name
and version of the package that provides it.

For your own log messages, use the standard :mod:`logging` module, with a
logger for each of your modules (``logging.getLogger(__name__)``). During a
|calc| run, the messages of the loggers of your package (e.g.,
``viperleed_jax`` and all its children) appear in the log file and on the
console, with the same format and log level (see :ref:`LOG_LEVEL`) as those
of ViPErLEED, if one of your backends is selected. Do not add handlers
(e.g., a :class:`logging.StreamHandler`) to your loggers, as is good practice
for any library: their messages would appear twice on the console during a
|calc| run. Leave it to the applications that use your package (e.g., your
own command-line tools) to configure logging.


.. _plugin_calc_parameters:

Parameters for |calc|
^^^^^^^^^^^^^^^^^^^^^

A plugin can add its own parameters to the :ref:`PARAMETERS` file, e.g., to
configure its backends. Register a subclass of ``PluginParameters``, defined
in module ``viperleed.calc.files.parameters.plugin_parameters``, with key
``calc.parameters.<name>``. As for backends, the name (the last part of the
key) must be the same as the ``name`` class attribute. For example:

.. code-block:: toml

    [project.entry-points.'viperleed.plugins']
    'calc.backend.search.viperleed-jax' = 'viperleed_jax.backend:JaxSearch'
    'calc.parameters.viperleed-jax' = 'viperleed_jax.parameters:JaxParameters'

.. code-block:: python

    from viperleed.calc.files.parameters.errors import ParameterConflictError
    from viperleed.calc.files.parameters.plugin_parameters import PluginParameters
    from viperleed.calc.files.parameters.utils import NumericBounds

    class JaxParameters(PluginParameters):
        name = 'viperleed-jax'
        parameters = ('VLJ_BATCH_SIZE', 'VLJ_USE_GPU')
        aliases = {'VLJ_BATCH': 'VLJ_BATCH_SIZE'}
        defaults = {'VLJ_USE_GPU': False}

        def interpret_vlj_batch_size(self, assignment):
            bounds = NumericBounds(type_=int, range_=(1, None))
            self.interpret_numerical_parameter(assignment, bounds=bounds,
                                               no_flags=True)

        def interpret_vlj_use_gpu(self, assignment):
            self.interpret_bool_parameter(assignment, no_flags=True)

        def _check_batch_needs_gpu(self):
            settings = self.settings
            if 'VLJ_BATCH_SIZE' in settings and not settings['VLJ_USE_GPU']:
                raise ParameterConflictError('VLJ_BATCH_SIZE', 'VLJ_USE_GPU')

The class attributes of a ``PluginParameters`` subclass are:

- ``name``: the name of the plugin;
- ``parameters``: the names of the parameters, in uppercase. **Use a prefix
  that is unique to your plugin** (e.g., ``VLJ_`` for viperleed-jax), so that
  your parameters do not clash with those of ViPErLEED or of other plugins;
- ``aliases``: other names of the parameters (e.g., shorter ones), as a
  ``{alias: parameter}`` dictionary. Like all names of parameters, aliases
  are case insensitive, and underscores are ignored (e.g., users can also
  write ``vljbatchsize``): do not add aliases that differ from a name only in
  case or underscores;
- ``accepts_multiple_assignments``: the parameters that can meaningfully be
  given more than once (e.g., once per flag). This is used when ViPErLEED
  edits the :ref:`PARAMETERS` file;
- ``defaults``: the default values of the parameters, as a
  ``{parameter: value}`` dictionary. They are stored exactly as given (a copy
  of them), without being interpreted: give them in the same form as the
  values stored by your ``interpret_<parameter>`` methods. Parameters without
  a default are not in ``self.settings`` (not even as keys) unless they are
  given in the :ref:`PARAMETERS` file: check for them with, e.g.,
  ``'VLJ_BATCH_SIZE' in self.settings``.

For each parameter, implement a method ``interpret_<parameter>`` (in
lowercase), which receives one ``Assignment`` (the flags and values of one
line of the :ref:`PARAMETERS` file), and stores the interpreted value in
``self.settings``, a dictionary keyed by the names of the parameters. The
methods are called in the order of the :ref:`PARAMETERS` file, after all the
parameters of ViPErLEED have been interpreted. ``self.rpars`` holds the
parameters of the calculation, and ``self.slab`` its structure. The latter is
``None`` while the main :ref:`PARAMETERS` file of a
:ref:`calculation with multiple structural domains<domain_calculation>` is
interpreted: the :ref:`PARAMETERS` file of each domain is interpreted with
the structure of the domain. ``PluginParameters`` has the same helpers as
the interpreter of the parameters of ViPErLEED, e.g.,
``interpret_bool_parameter``, ``interpret_numerical_parameter`` (both store
their result in ``self.settings``), and ``_ensure_simple_assignment``. Raise
one of the exceptions in ``viperleed.calc.files.parameters.errors`` (e.g.,
``ParameterValueError``) for invalid values. After all parameters are
interpreted, ViPErLEED calls all the methods whose name starts with
``_check_``, without arguments. They should raise (e.g., a
``ParameterConflictError``) if the values of the parameters do not fit
together. As for backends, the log messages of your package emitted by
these methods are shown like those of ViPErLEED, if your plugin is used.

Your backends find the values of your parameters, including the defaults
of those that are not given, in ``rpars.backend_settings[<name>]``, e.g.,
``rpars.backend_settings['viperleed-jax']['VLJ_USE_GPU']``. The values are
copied (e.g., for each structural domain) and may be pickled, together with
``rpars``: use values that support :func:`copy.deepcopy` and :mod:`pickle`.

A package normally registers one ``PluginParameters`` subclass. If it
registers more, each needs its own name, and all of them are used as soon as
one of the backends of the package is selected.

The parameters of a plugin are used only if, for at least one role, the
backend selected via :ref:`BACKEND` comes from the same Python package as the
``PluginParameters`` subclass. Otherwise, they are ignored with a warning,
which gives the URL of the documentation of your package (labelled
``Documentation`` or ``Docs``), if any.
Parameters of plugins that clash with a parameter of ViPErLEED (also with
one that ViPErLEED no longer has, which stays reserved), or with a parameter
of another plugin (by name or by alias), are skipped with a warning,
following the same rules as for extensions (see :ref:`plugin_clashes`).

The module of your ``PluginParameters`` subclass is imported every time
|calc| reads or interprets a :ref:`PARAMETERS` file, even when your plugin is
not used: keep it cheap to import.

In a :ref:`calculation with multiple structural domains<domain_calculation>`,
the parameters of plugins in the :ref:`PARAMETERS` file of each domain start
from the values of the main :ref:`PARAMETERS` file, and those given in the
file of the domain replace them. Backends that run once for all domains
(i.e., all but phase shifts) receive the parameters of the main calculation:
they find those of each domain in the ``rpars`` of its ``domainParams``.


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
package), that it is not part of ViPErLEED, where its documentation is (the
URL labelled ``Documentation``, or ``Docs``, if any), and where to report
problems: the URL labelled ``Issues`` (or ``Bug Tracker``, ...), or
``Homepage``. Labels are compared ignoring case, spaces, and punctuation. Your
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


.. note::
    **For ViPErLEED developers:** the extensions of core plugins are
    registered in the same way, in the :file:`pyproject.toml` of ViPErLEED.
    Entry points are only read when ViPErLEED is installed: after changing
    them, re-install your :ref:`editable copy<editable_install>` with
    ``python -m pip install -e .``.
