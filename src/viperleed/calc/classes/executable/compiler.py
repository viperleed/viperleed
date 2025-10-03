"""Module compiler of viperleed.calc.classes.executable."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2025-06-24'
__license__ = 'GPLv3+'

from abc import abstractmethod
from fnmatch import fnmatch
import logging
import os
from pathlib import Path
import inspect
import shutil

from viperleed.calc.lib import leedbase
from viperleed.calc.lib import checksums

from .executable import ExecutableTask
from .executable import ExecutableTaskError
from .executable import ParallelizedTaskPool


COMPILE_LOG_NAME = 'fortran-compile.log'
LOGGER = logging.getLogger(__name__)
IS_WINDOWS = os.name == 'nt'  # pylint: disable=magic-value-comparison
STARTUP_LOG = 'Compiling fortran files...'
TEARDOWN_LOG = 'Compiled fortran files successfully'


class CompileTaskError(ExecutableTaskError):
    """Base exception for all compile tasks."""


class MissingCompilerError(CompileTaskError, FileNotFoundError):
    """No valid compiler was found."""


class MissingSourceFileError(CompileTaskError, FileNotFoundError):
    """A source file is missing."""


# TODO: refactor the tenserleed source class such that we can directly
# use zipped source directories
class CompileTask(ExecutableTask):
    """An abstract class for compiling code.

    Class attributes
    ----------------
    long_name : str
        A longer descriptive name for the task. Only used for
        reporting information to the user.
    short_name : str
        A generic identifier for the task to be compiled. Used to
        construct the name of the executable to be compiled.
    src_to_oname : dict
        Keys are names (or glob-like patterns) of the source files,
        values are names of the object files created when compiling
        the corresponding source file. Notice that keys may be
        different from those in `static_src_files` if there are
        runtime-generated files or if some of the static ones
        do not need to be compiled individually. If a key is set
        to None, the default object-file name is used (i.e., no
        -oObjName flag is set).
    static_src_files : Sequence of str
        Each item is a glob pattern used to collect source files
        from self.source_dir.
    """

    long_name = None
    short_name = None
    src_to_oname = {}                                                           # TODO: does it work correctly on windows to specify as .o?
    static_src_files = ()

    def __init_subclass__(cls, *_, **__):
        """Verify class attributes for concrete subclasses."""
        if inspect.isabstract(cls):
            return
        # NB: we're forced to check the __name__, as cls itself
        # is not yet in the module globals by the time this runs.
        if cls.__name__ in {'SingleThreadCompileTask',
                            'ParallelizedCompileTask',
                            'Fortran77CompileTask'}:
            # Still an abstract subclass of CompileTask, even if
            # CompileTask does already define all abstract methods
            # of ExecutableTask.
            return
        if not cls.short_name:
            raise ValueError(f'{cls.__name__} must have a non-empty '
                             '\'short_name\' class attribute.')
        if not cls.long_name:
            cls.long_name = cls.short_name
        cls._check_src_to_oname()

    def __init__(self, source_dir, executable_id, *args, **kwargs):
        """Initialize instance.

        Parameters
        ----------
        source_dir : str or Path
            Path to the folder containing static source files
            to be compiled.
        executable_id : object
            An identifier for the executable file that this
            task will compile.
        *args : object
            Other positional arguments, passed on unaltered
            to the parent class.
        **kwargs : object
            Optional arguments, passed on unaltered to the
            parent class.

        Returns
        -------
        None.
        """
        self.compiler = ['', '']
        self._source_dir = Path(source_dir).resolve()
        self._executable_name = f'{self.short_name}-{executable_id}'
        if IS_WINDOWS:
            self._executable_name += '.exe'
        args = source_dir, executable_id, *args
        super().__init__(*args, **kwargs)

    @abstractmethod
    def __str__(self):
        """Return a string representation of this CompileTask."""

    @property
    @abstractmethod
    def compile_log_name(self):
        """Name of the log file as it should appear in compile_logs."""

    @property
    def executable(self):
        """Return the path to the executable that this CompileTask creates."""
        return self.exec_dir / self._executable_name

    @property
    @abstractmethod
    def log_file(self):
        """Return the path to the compilation log file."""

    def copy_source_files_to_cwd(self):
        """Copy all the source files to the current directory.

        Returns
        -------
        copied : list of str
            Names of the source files that were copied to the
            current directory.

        Raises
        ------
        MissingSourceFileError
            If any of the expected source files is not found.
        """
        copied = []
        for filepath in self.get_source_files():
            try:
                shutil.copy2(filepath, filepath.name)
            except shutil.SameFileError:
                # Don't bother if the file is already here
                pass
            copied.append(filepath.name)
        return copied

    def ensure_compiler_available(self, rpars):
        """Ensure there is a valid Fortran compiler present."""
        _find_compiler = None
        if not rpars.FORTRAN_COMP[0]:                                           # TODO: this may mask problems of PARAMETERS settings when this CompileTask as the first segment if the specified compiler does not exist.
            _find_compiler = rpars.getFortranComp
        if _find_compiler:
            try:
                _find_compiler()
            except Exception as exc:                                            # TODO: better exception
                LOGGER.error('No fortran compiler found, cancelling...')
                raise MissingCompilerError('No Fortran compiler') from exc
        compiler = rpars.FORTRAN_COMP
        for domain in rpars.domainParams:
            domain.rpars.FORTRAN_COMP = compiler
        self.compiler = compiler

    def get_source_files(self):
        """Yield paths to the source files to be compiled and linked.

        Yields
        ------
        source_file : Path
            Absolute path to each of the source files needed to
            compile an executable.

        Raises
        ------
        MissingSourceFileError
            If any of the necessary source files is missing.
        """
        yield from self._get_static_source_files()
        yield from self._get_dynamic_source_files()

    def preserve_log_file(self, rpars):
        """Store the compilation log to a stable path."""
        leedbase.copy_compile_log(rpars, self.log_file, self.compile_log_name)

    def remove_folder(self, rpars):
        """Delete the folder in which this task ran."""
        self.preserve_log_file(rpars)
        try:
            shutil.rmtree(self.exec_dir)
        except OSError:
            LOGGER.warning(f'Error deleting {self.short_name} '
                           f'compile folder {self.exec_dir}')

    def validate_checksums(self, rpars):
        """Ensure static source files have the expected checksums.

        Parameters
        ----------
        rpars : Rparams
            The current PARAMETERS. No checking is done if
            rpars.TL_IGNORE_CHECKSUM is set.

        Raises
        ------
        InvalidChecksumError
            If the checksum of any of the static source files
            for this task is mismatched.

        Notes
        -----
        This method is never called internally by CompileTask. Users
        should call this method explicitly before calling .run() in
        order to verify the integrity of the source files.
        """
        if rpars.TL_IGNORE_CHECKSUM:
            return
        files_to_check = tuple(self._get_static_source_files())
        checksums.validate_multiple_files(files_to_check,
                                          LOGGER,
                                          self.long_name,
                                          rpars.TL_VERSION)

    def _at_startup(self):
        """Emit log messages right before starting compilation."""
        super()._at_startup()
        LOGGER.info(STARTUP_LOG)

    def _at_teardown(self):
        """Emit log messages after a successful compilation."""
        super()._at_teardown()
        LOGGER.debug(TEARDOWN_LOG)

    @classmethod
    def _check_src_to_oname(cls):
        """Raise if the src_to_oname class attribute is invalid."""
        attr_name = f'{cls.__name__}.src_to_oname'
        for src_name, oname in cls.src_to_oname.items():
            if not isinstance(src_name, str):
                raise TypeError(f'Invalid {src_name!r} in {attr_name}. '
                                'Must be \'str\'.')
            if oname is None:
                continue
            err = f'Invalid {oname!r} for {src_name!r} in {attr_name}. Must be'
            if not isinstance(oname, str):
                raise TypeError(err + ' \'str\' or None')
            if not oname:
                raise ValueError(err + ' a non-empty string or None.')

    def _get_compile_info(self, src_file_names):
        """Yield information for each of the source files to compile.

        Parameters
        ----------
        src_file_names : Sequence of str
            Each is the name of a source file that may be compiled
            to a corresponding object file. Only those src_file_names
            that match any of the patterns in self.src_to_oname are
            considered.

        Yields
        ------
        file_name : str
            Name of the source file to be compiled.
        object_name : str
            Name of the object file to which `file_name`
            should be compiled.
        """
        for src_file in src_file_names:
            try:
                yield next((src_file, oname)
                           for pattern, oname in self.src_to_oname.items()
                           if fnmatch(src_file, pattern))
            except StopIteration:
                pass

    def _get_dynamic_source_files(self):
        """Yield paths to runtime-generated source files."""
        yield from ()

    def _get_static_source_files(self):
        """Yield paths to the static source files to be compiled and linked."""
        for glob_pattern in self.static_src_files:
            try:
                yield next(self._source_dir.glob(glob_pattern))
            except StopIteration:
                err = (f'Could not find {self.long_name} source file '
                       f'matching {glob_pattern!r} in {self._source_dir}')
                raise MissingSourceFileError(err) from None

    def _prepare_compile_and_link_steps(self, src_file_names):
        """Return compiling and linking tasks for fortran_compile_batch.

        Parameters
        ----------
        src_file_names : Sequence of str
            Each is the name of a source file that may be compiled
            to a corresponding object file. Only those src_file_names
            that match any of the patterns in self.src_to_oname are
            considered.

        Returns
        -------
        compile_steps : list of tuples
            Compilation steps, ready to use in fortran_compile_batch.
        link_step : tuple
            Step for liking compiled object files into a single
            executable. Ready to use in fortran_compile_batch.
        """
        def _make_compile_step(fname, oname):
            pre = (f'{self.compiler[0]} -o {oname} -c' if oname
                   else f'{self.compiler[0]} -c')
            return pre, fname, self.compiler[1]
        compile_list = tuple(self._get_compile_info(src_file_names))
        compile_steps = [_make_compile_step(*args) for args in compile_list]
        # Add linking step
        _, object_files = zip(*compile_list)
        link_step = (
            f'{self.compiler[0]} -o {self.executable.name}',
            ' '.join(object_files),
            self.compiler[1],
            )
        return compile_steps, link_step

    def _run(self, *_, **__):
        """Compile an executable in the current directory."""
        if not self.compiler[0]:
            raise MissingCompilerError(
                'No Fortran compiler available yet. Call '
                '.ensure_compiler_available(rpars) and try again.'
                )
        try:
            src_file_names = self.copy_source_files_to_cwd()
        except OSError as exc:
            LOGGER.error(
                f'Error collecting TensErLEED files for {self.short_name}: ',
                exc_info=True,
                )
            exc_msg = (f'Error encountered by {self} while '
                       'trying to fetch Fortran source files.')
            raise CompileTaskError(exc_msg) from exc
        compile_, link = self._prepare_compile_and_link_steps(src_file_names)
        batch = (*compile_, link)
        try:
            leedbase.fortran_compile_batch(batch, logname=self.log_file.name)
        except Exception as exc:                                                # TODO: better exception
            LOGGER.error('Error compiling fortran files: ', exc_info=True)
            raise CompileTaskError('Fortran compile error '
                                   f'in {self}.') from exc


class SingleThreadCompileTask(CompileTask):
    """A CompileTask that is never parallelized."""

    def __str__(self):
        """Return a string representation of this CompileTask."""
        # Makes little sense to use the base-class implementation,
        # as this always runs in work.
        return f'{type(self).__name__} {self.executable.name}'

    @property
    def compile_log_name(self):
        """Name of the log file as it should appear in compile_logs."""
        return f'{self.short_name}-compile'

    @property
    def log_file(self):
        """Return the path to the compilation log file."""
        return self.exec_dir / f'compile-{self.short_name}.log'

    @classmethod
    def from_rpars(cls, rpars, **kwargs):
        """Create a SingleThreadCompileTask with info taken from `rpars`.

        Parameters
        ----------
        rpars : Rparams
            The PARAMETERS from which to take arguments not explicitly
            given. The following default values are taken from `rpars`
            unless they're given explicitly as keyword-only arguments:
                source_dir = rpars.get_tenserleed_directory().path
                executable_id = rpars.timestamp
        **kwargs : object
            Arguments as given during initialization (although only
            as keywords).
        """
        # pylint: disable-next=magic-value-comparison
        if 'source_dir' not in kwargs:
            # NB: we don't use setdefault here, as we don't want to
            # call get_tenserleed_directory if the argument was given
            kwargs['source_dir'] = rpars.get_tenserleed_directory().path
        kwargs.setdefault('executable_id', rpars.timestamp)
        return cls(**kwargs)

    # pylint: disable-next=arguments-differ  # *args catches the extra
    def run(self, rpars, *args, **kwargs):
        """Compile an executable."""
        self.ensure_compiler_available(rpars)                                   # TODO: this may mask problems of PARAMETERS settings when running a section as the first segment if the specified compiler does not exist.
        self.validate_checksums(rpars)
        try:
            super().run(*args, **kwargs)
        except CompileTaskError:
            self.preserve_log_file(rpars)
            raise


class ParallelizedCompileTask(CompileTask):
    """A CompileTask that is run together with others in parallel.

    Class attributes
    ----------------
    exec_dir_fmt : str, optional
        A string-format pattern to determine the path to the folder
        in which this compile task executes. If None (the default),
        the folder defaults to the current directory at the time
        this CompileTask is created. May contain the following special
        format fields:
        '{__cwd__}'
            Replaced with the absolute path to the directory in
            which this CompileTask is created. If {__cwd__} is
            specified, it should appear at most once, it should
            be followed by a single forward slash, and the rest
            of `exec_dir_fmt` should be expressed in POSIX style
            (i.e., using forward slashes as path separators).
        '{__name__}'
            Replaced with CompileTask.short_name.
        '{__id__}'
            Replaced with the `executable_id` given at initialization.
        Notice that, if not None, and '{__cwd__}' is not given,
        task.exec_dir will be stored as a **relative path**.
    long_name : str
        A longer descriptive name for the task. Only used for
        reporting information to the user.
    short_name : str
        A generic identifier for the task to be compiled. Used to
        construct the name of the executable to be compiled.
    src_to_oname : dict
        Keys are names (or glob-like patterns) of the source files,
        values are names of the object files created when compiling
        the corresponding source file. Notice that keys may be
        different from those in `static_src_files` if there are
        runtime-generated files or if some of the static ones
        do not need to be compiled individually. If a key is set
        to None, the default object-file name is used (i.e., no
        -oObjName flag is set).
    static_src_files : Sequence of str
        Each item is a glob pattern used to collect source files
        from self.source_dir.
    """

    exec_dir_fmt = None

    def __init_subclass__(cls, *_, **__):
        """Verify class attributes for concrete subclasses."""
        if inspect.isabstract(cls):
            return
        if cls.exec_dir_fmt is None:
            raise ValueError(f'{cls.__name__} requires an '
                             'exec_dir_fmt class attribute.')

    def __init__(self, source_dir, executable_id, *args, **kwargs):
        """Initialize instance."""
        args = source_dir, executable_id, *args
        super().__init__(*args, **kwargs)
        self._format_exec_dir_path(executable_id)

    def __str__(self):
        """Return a string representation of this CompileTask."""
        return f'{type(self).__name__} {self.exec_dir.name}'

    @property
    def compile_log_name(self):
        """Name of the log file as it should appear in compile_logs."""
        return self.exec_dir.name

    @property
    def log_file(self):
        """Return the path to the compilation log file."""
        return self.exec_dir / COMPILE_LOG_NAME

    def _format_exec_dir_path(self, executable_id):
        """Replace self.exec_dir with a path."""
        fmt_args = {
            '__cwd__' : Path.cwd().resolve(),
            '__name__': self.short_name,
            '__id__': executable_id,
            }
        self._exec_dir = Path(self.exec_dir_fmt.format(**fmt_args))

    def _at_startup(self):                                                      # TODO: do we really need to?
        """Do not log anything at startup."""
        # The pool takes care of logging

    def _at_teardown(self):                                                     # TODO: do we really need to?
        """Do not log anything after a successful compilation."""
        # The pool takes care of logging


class Fortran77CompileTask(CompileTask):
    """A compile task for Fortran 77 source files.

    The primary difference with the parent CompileTask class is in
    the fact that Fortran 77 programs use fixed-size arrays.
    Information about array sizes is provided in a PARAM file,
    whose contents are stored in this class.
    """

    def __init__(self, source_dir, executable_id, param, *args, **kwargs):
        """Initialize instance.

        Parameters
        ----------
        source_dir : str or Path
            Path to the folder containing static source files
            to be compiled.
        executable_id : object
            An identifier for the executable file that this
            task will compile.
        param : str
            Contents of the PARAM file, defining array dimensions
            for compilation.
        *args : object
            Other positional arguments, passed on unaltered
            to the parent class.
        **kwargs : object
            Optional arguments, passed on unaltered to the
            parent class.

        Returns
        -------
        None.
        """
        self.param = param
        args = source_dir, executable_id, param, *args
        super().__init__(*args, **kwargs)

    def _run(self, *args, **kwargs):
        """Compile an executable in the current directory."""
        # Write PARAM file with static array dimensions
        try:
            Path('PARAM').write_text(self.param, encoding='utf-8')
        except OSError:
            LOGGER.error('Error writing PARAM file: ', exc_info=True)
            return (f'Error encountered by {self} '
                    'while trying to write PARAM file.')
        return super()._run(*args, **kwargs)


class ParallelizedCompilePool(ParallelizedTaskPool):
    """A collection of multiple CompileTasks to be run in parallel."""

    task_type = ParallelizedCompileTask

    def ensure_compiler_available(self, rpars):
        """Ensure there is a valid Fortran compiler present."""
        self._tasks[0].ensure_compiler_available(rpars)
        for task in self._tasks:
            task.compiler = rpars.FORTRAN_COMP

    # pylint: disable-next=arguments-differ  # *args catches the extra
    def run(self, rpars, *args, **kwargs):
        """Compile executables in parallel."""
        self.ensure_compiler_available(rpars)                                   # TODO: this may mask problems of PARAMETERS settings when running a section as the first segment if the specified compiler does not exist.
        self.validate_checksums(rpars)
        super().run(rpars, *args, **kwargs)

    def validate_checksums(self, rpars):
        """Ensure static source files have the expected checksums."""
        # Assume that all tasks share the same source files
        self._tasks[0].validate_checksums(rpars)

    def _at_startup(self):
        """Emit log messages right before starting compilation."""
        super()._at_startup()
        LOGGER.info(STARTUP_LOG)

    def _on_run_error(self, rpars, *_, **__):
        """Save compile logs in case errors occur during execution."""
        for comp_task in self._tasks:
            comp_task.preserve_log_file(rpars)
