"""Module runner of viperleed.calc.classes.executable."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2025-06-24'
__license__ = 'GPLv3+'

from abc import abstractmethod
from contextlib import contextmanager
import logging
from pathlib import Path
import subprocess
import shutil

from .executable import ExecutableTask
from .executable import ExecutableTaskError
from .executable import ParallelizedTaskPool

LOGGER = logging.getLogger(__name__)
TEARDOWN_LOG = '{name} finished. Processing files...'


class RunTaskError(ExecutableTaskError):
    """Base exception for RunTask objects."""

    def __init__(self, msg, task=None):
        """Initialize instance."""
        self.task = task
        if task:
            msg = f'Error encountered by {task}: {msg}'
        super().__init__(msg)


class CantFindExecutableError(RunTaskError):
    """Failed to fetch the executable of a RunTask."""


class RunTask(ExecutableTask):
    """An abstract class for running a compiled executable."""

    def __init__(self,
                 compile_task,
                 piped_input,
                 *args,
                 log_name=None,
                 **kwargs):
        """Initialize instance from a `compile_task`."""
        self._compile_task = compile_task
        self._log_file_name = log_name
        self._start_path = Path.cwd()
        self._piped_input = piped_input
        args = compile_task, piped_input, *args
        kwargs = {'log_name': log_name, **kwargs}
        super().__init__(*args, **kwargs)

    def __str__(self):
        """Return a string representation of this RunTask."""
        return f'{type(self).__name__} {self.name}'

    @property
    def compiled(self):
        """Return the task that produced the executable to be run."""
        return self._compile_task

    @property
    def log_file(self):
        """Return a path to the file where execution logs are written."""
        return self._start_path / self._log_file_name

    @property
    def long_name(self):
        """Return a long name for this task."""
        return self._compile_task.long_name

    @property
    @abstractmethod
    def name(self):
        """Return a name for this task."""

    @property
    def short_name(self):
        """Return a short name for this task."""
        return self._compile_task.short_name

    def run(self, *args, **kwargs):
        """Execute this task."""
        self._start_path = Path.cwd().resolve()
        super().run(*args, **kwargs)

    @property
    @abstractmethod
    def _stdout(self):
        """Return an object that can be used as STDOUT."""

    @property
    def _stderr(self):
        """Return an object that can be used as STDERR."""
        return self._stdout

    def _fetch_executable(self):
        """Collect the executable for this task. Return its full path."""
        executable = self.exec_dir / self.compiled.executable.name
        try:
            shutil.copy2(self.compiled.executable, executable)
        except shutil.SameFileError:  # Already where it should be
            pass
        except OSError as exc:
            LOGGER.error(f'Error fetching {self.short_name} executable: ',
                         exc_info=True)
            exc_msg = f'Failed to fetch {self.short_name} executable.'
            raise CantFindExecutableError(exc_msg, task=self) from exc
        return executable

    def _fetch_input_files(self):
        """Collect and process input files needed for this task."""

    @contextmanager
    def _open_streams(self):
        """Return streams for STDOUT and STDERR open in write-text mode."""
        def _open_two_streams():
            stdout = self._stdout.open('w', encoding='utf-8')
            if self._stdout == self._stderr:
                return stdout, stdout
            stderr = self._stderr.open('w', encoding='utf-8')
            return stdout, stderr

        stdout = stderr = None
        try:  # pylint: disable=too-many-try-statements
            stdout, stderr = _open_two_streams()
            yield stdout, stderr
        finally:
            streams = {stdout, stderr}
            for stream in streams:
                if stream:
                    stream.close()

    def _run(self, *_, **__):
        """Execute this task in its exec_dir."""
        self._fetch_input_files()
        executable = self._fetch_executable()
        with self._open_streams() as (stdout, stderr):
            try:
                subprocess.run(str(executable),
                               input=self._piped_input,
                               encoding='ascii',
                               stdout=stdout,
                               stderr=stderr,
                               check=False)
            except Exception as exc:
                name = self.long_name
                if self.name:
                    name += f' {self.name}'
                LOGGER.error(f'Error while executing {name}. '
                             f'Also check {self.short_name} log file.',
                             exc_info=True)
                exc_msg = f'Error during {self.short_name} execution: {exc}.'
                raise RunTaskError(exc_msg, task=self) from exc


class SingleThreadRunTask(RunTask):
    """A RunTask that always executes in a non-Python-parallel manner."""

    def __init__(self, compile_task, *args, **kwargs):
        """Initialize instance."""
        kwargs.setdefault('log_name',
                          compile_task.executable.with_suffix('.log').name)
        args = compile_task, *args
        super().__init__(*args, **kwargs)

    @property
    def name(self):
        """Return a name for this task."""
        return 'calculation'

    @property
    def _stdout(self):
        """Return the log file as a sink for STDOUT."""
        return self.log_file

    def _at_startup(self):
        """Emit log messages right before executing this task."""
        super()._at_startup()
        LOGGER.info(f'Starting {self.long_name}...\n{self.short_name}'
                    f'log will be written to file {self.log_file.name}')

    def _at_teardown(self):
        """Emit log messages after finishing execution."""
        super()._at_teardown()
        LOGGER.info(TEARDOWN_LOG.format(name=self.long_name.capitalize()))


class ParallelizedRunTask(RunTask):
    """A RunTask that is executed in a parallel manner with others."""

    def run(self, *args, **kwargs):
        """Execute this task."""
        super().run(*args, **kwargs)
        # Clean up the work directory
        try:
            shutil.rmtree(self.exec_dir)
        except OSError:
            LOGGER.warning(f'Error deleting folder {self.exec_dir.name}')

    @property
    def _local_log(self):
        """The log file that is used locally by this task."""
        return self.exec_dir / f'{self.short_name}.log'

    @property
    def _stdout(self):
        """Return the local log file as a sink for STDOUT."""
        return self._local_log

    def _append_local_log_to_global(self):
        """Port the contents of the local log file to the global one."""
        log = ''
        try:
            log = self._local_log.read_text(encoding='utf-8')
        except OSError:
            LOGGER.warning(f'Could not read local {self.short_name} '
                           f'log {self._local_log}')
        if not log:
            return
        try:  # pylint: disable=too-many-try-statements
            with self.log_file.open('a', encoding='utf-8') as global_log:
                global_log.write(
                    f'\n\n### STARTING LOG FOR {self.name} ###\n\n{log}'
                    )
        except OSError:
            LOGGER.warning(f'Error writing {self.short_name} log part '
                           f'{self.name}: ', exc_info=True)

    def _collect_results(self):                                                 # TODO: find a way to do this without the need to implementing it multiple times.
        """Copy local results to a safe place."""

    def _run(self, *args, **kwargs):
        """Execute this task in its exec_dir."""
        super()._run(*args, **kwargs)
        self._collect_results()
        self._append_local_log_to_global()


class ParallelizedRunPool(ParallelizedTaskPool):
    """A collection of multiple RunTasks to be run in parallel."""

    task_type = ParallelizedRunTask

    @property
    def long_name(self):
        """Return a display name of this pool."""
        name = self._tasks[0].long_name
        if not name.endswith('s'):
            name += 's'
        return name

    # pylint: disable-next=arguments-differ  # *args catches the extra
    def run(self, rpars, *args, **kwargs):
        """Execute tasks in parallel."""
        # Ensure we have resolved paths: multiprocessing duplicates
        # objects, so the compile tasks stored in the run tasks do
        # not have yet their paths up to date.
        for task in self._tasks:
            task.compiled.resolve_paths()
        LOGGER.info(f'Running {self.long_name}...')
        args = rpars, *args
        super().run(*args, **kwargs)

    def _at_teardown(self):
        """Emit log messages after finishing execution."""
        super()._at_teardown()
        LOGGER.info(TEARDOWN_LOG.format(name=self.long_name.capitalize()))
