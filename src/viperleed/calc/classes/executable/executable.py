"""Module executable of viperleed.calc.classes.executable."""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2025-06-24'
__license__ = 'GPLv3+'

from abc import ABC
from abc import abstractmethod
import logging
from pathlib import Path

from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib import parallelization


LOGGER = logging.getLogger(__name__)


# TODO: the LOGGER calls here seem to be completely missing from the main log
# file when running in a multiprocess pool. They are probably in the section
# logs, but these are not really mentioned.
# TODO: ParallelizedTasks ABC?
# TODO: could make CompileTask more general, and give it a language
# attribute so we can log and raise consistently. Then have a
# FortranCompileTask subclass.


class ExecutableTaskError(Exception):
    """Base exception for all executable tasks."""


class ExecutableTask(ABC):
    """An abstract class for executable tasks."""

    def __init__(self, *_, **__):
        """Initialize instance."""
        self._exec_dir = Path.cwd()

    @property
    def exec_dir(self):
        """Return the path to the directory in which this task runs.

        Returns
        -------
        path
            The path in which this task runs. Notice that, before
            this task is executed, this may not be the absolute path
            to the folder where execution takes place.
        """
        return self._exec_dir

    def resolve_paths(self):
        """Ensure that all (existing) paths are resolved."""
        self._exec_dir = self._exec_dir.resolve()

    def run(self, *args, **kwargs):
        """Execute this task."""
        self._exec_dir = self._make_exec_dir()
        self._at_startup()
        with execute_in_dir(self._exec_dir):
            self._run(*args, **kwargs)
        self._at_teardown()

    def run_quiet(self, *args, **kwargs):
        """Execute this task and return error messages instead of raising."""
        try:
            self.run(*args, **kwargs)
        except ExecutableTaskError as exc:
            return str(exc)
        return ''

    def _at_startup(self):
        """Perform actions right before executing this task."""

    def _at_teardown(self):
        """Perform actions after a successful execution."""

    def _make_exec_dir(self):                                                   # Parallelized only?
        """Create the folder in which this task executes."""
        exec_dir = Path(self.exec_dir).resolve()
        if exec_dir == Path.cwd().resolve():
            return exec_dir
        try:
            exec_dir.mkdir(parents=True)
        except FileExistsError:
            LOGGER.warning(f'Folder {exec_dir} already exists. '
                           'Contents may be overwritten.')
        # Resolve again, in case it did not exist yet
        return exec_dir.resolve()

    @abstractmethod
    def _run(self, *args, **kwargs):
        """Execute this task in its exec_dir.

        Parameters
        ----------
        *args : object
        **kwargs : object

        Raises
        ------
        ExecutableTaskError
            If anything goes wrong during execution.
        """


class ExecutableTaskPool(ExecutableTask):
    """A collection of multiple tasks to be run together."""

    def __init__(self, tasks, *args, **kwargs):
        """Initialize a pool of tasks."""
        self._check_tasks(tasks)
        self._tasks = tasks
        args = tasks, *args
        super().__init__(*args, **kwargs)

    @classmethod
    def _check_tasks(cls, tasks):
        """Raise if tasks is empty."""
        if not tasks:
            raise ValueError('Need at least one task.')


class ParallelizedTaskPool(ExecutableTaskPool):
    """A collection of multiple tasks to be run in parallel."""

    task_type = None

    @classmethod
    def _check_tasks(cls, tasks):
        """Raise unless all tasks are of the same type."""
        super()._check_tasks(tasks)
        run_methods = [type(t).run for t in tasks]
        if not all(m is run_methods[0] for m in run_methods):
            raise TypeError('Can only run tasks of the same type.')
        if not cls.task_type:
            return
        # pylint: disable-next=W1116  # task_type not None
        if not all(isinstance(t, cls.task_type) for t in tasks):
            raise TypeError(f'Can only execute {cls.task_type.__name__}s.')

    # pylint: disable-next=arguments-differ  # *args catches the extra
    def _run(self, rpars, *args, **kwargs):
        """Execute all tasks in parallel."""
        poolsize = min(len(self._tasks), rpars.N_CORES)
        run_quiet = type(self._tasks[0]).run_quiet
        try:
            parallelization.monitoredPool(rpars,
                                          poolsize,
                                          run_quiet,
                                          self._tasks,
                                          *args,
                                          **kwargs)
        except Exception:    # Correct exception
            self._on_run_error(rpars, *args, **kwargs)
            raise

    def _on_run_error(self, rpars, *_, **__):
        """React to an error during execution."""
