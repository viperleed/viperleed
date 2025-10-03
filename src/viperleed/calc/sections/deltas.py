"""Section Delta Amplitudes."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Alexander M. Imre (@amimre)',
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2020-08-11'
__license__ = 'GPLv3+'

import functools
import hashlib
import itertools
import logging
from pathlib import Path
import shutil

import numpy as np

from viperleed.calc.classes.executable.compiler import Fortran77CompileTask
from viperleed.calc.classes.executable.compiler import ParallelizedCompilePool
from viperleed.calc.classes.executable.compiler import ParallelizedCompileTask
from viperleed.calc.classes.executable.runner import ParallelizedRunPool
from viperleed.calc.classes.executable.runner import ParallelizedRunTask
from viperleed.calc.classes.executable.runner import RunTaskError
from viperleed.calc.constants import DEFAULT_DELTAS
from viperleed.calc.constants import DEFAULT_TENSORS
from viperleed.calc.files import iodeltas
from viperleed.calc.files import iotensors
from viperleed.calc.files.displacements import readDISPLACEMENTS_block
from viperleed.calc.lib import leedbase
from viperleed.calc.lib.context import execute_in_dir

logger = logging.getLogger(__name__)


class DeltasError(Exception):
    """Base exception for delta-amplitudes-related errors."""


class DeltaCompileTask(ParallelizedCompileTask, Fortran77CompileTask):
    """Information to compile a delta-amplitudes executable."""

    exec_dir_fmt = '{__name__}-compile-{__id__}'
    long_name = 'delta-amplitude calculations'
    short_name = 'delta'
    src_to_oname = {
        'delta*': 'main.o',
        'lib.tleed*': 'lib.tleed.o',
        'lib.delta*': 'lib.delta.o',
        }
    static_src_files = (
        'lib/lib.tleed*',
        'lib/lib.delta*',
        'src/delta*',
        'src/GLOBAL',
        )


class DeltaRunTask(ParallelizedRunTask):
    """Information for executing a delta-amplitudes calculation.

    Attributes
    ----------
    din : str
        Contents of the input piped to the delta-amplitudes
        calculation executable.
    din_short : str
        Similar to `din`, but with repeated input replaced with
        appropriate tags.
    tensorname : str
        File name for the Tensors file that this calculation uses.
    """

    def __init__(self, compile_task, piped_input, delta_name, **kwargs):
        """Initialize instance.

        Parameters
        ----------
        compile_task : DeltaCompileTask
            The task that was used to create an executable for this
            calculation.
        piped_input : str
            Contents of the input piped to the delta-amplitudes
            executable.
        delta_name : str
            Name of the main output file of this calculation.
        **kwargs : object
            Optional arguments passed unaltered to the parent class.

        Returns
        -------
        None,
        """
        super().__init__(compile_task, piped_input, **kwargs)
        self._delta_name = delta_name
        self.din_short = ''
        self.tensorname = ''
        self._exec_dir = Path(f'calculating_{self.name}')

    @property
    def din(self):
        """Return the input to be piped to STDIN when executing."""
        return self._piped_input

    @property
    def name(self):
        """Return a name for this task."""
        return self._delta_name

    def _collect_results(self):
        """Copy local results to a safe place."""
        try:
            shutil.copy2('DELWV', self._start_path / self._delta_name)
        except OSError as exc:
            logger.error('Failed to copy delta output file DELWV to main '
                         f'folder as {self._delta_name}', exc_info=True)
            raise RunTaskError('Failed to copy result file out.',
                               task=self) from exc

    def _fetch_input_files(self):
        """Collect and process input files needed for this task."""
        # Collect tensor file
        tensor = self._start_path / DEFAULT_TENSORS / self.tensorname
        try:
            shutil.copy2(tensor, 'AMP')
        except FileNotFoundError as exc:
            logger.error(f'{DEFAULT_TENSORS} file not '
                         f'found: {self.tensorname}')
            raise RunTaskError(f'{DEFAULT_TENSORS} not found.',
                               task=self) from exc
        except OSError as exc:
            logger.error(f'Error copying {DEFAULT_TENSORS} file: ',
                         exc_info=True)
            raise RunTaskError(f'Error copying {DEFAULT_TENSORS} file.',
                               task=self) from exc


def deltas(slab, rpars):
    """Run the delta-amplitudes calculation."""
    if rpars.domainParams:
        deltas_domains(rpars)
        return
    prepare_tasks_for_slab = functools.partial(_prepare_deltas_for_one_domain,
                                               slab=slab)
    _execute_deltas(rpars, prepare_delta_tasks=prepare_tasks_for_slab)


def deltas_domains(rpars):
    """Define and run delta calculations for all domains."""
    _execute_deltas(rpars, prepare_delta_tasks=_prepare_deltas_for_domains)


def _assemble_tasks(slab, rpars, atom_element_pairs, log_name):
    """Return compilation/execution tasks for atoms that need deltas.

    Parameters
    ----------
    slab : Slab
        The slab for which delta amplitudes should be calculated.
    rpars : Rparams
        The run parameters corresponding to `slab`.
    atom_element_pairs : Sequence of (Atom, str)
        Atoms and the corresponding element names for which delta
        amplitudes should be calculated.
    log_name : str
        Name of the log file where runtime information from the
        execution tasks should be collected.

    Returns
    -------
    compile_tasks : list of DeltaCompileTask
        Information about which executables need to be compiled
        to calculate delta amplitudes for `atom_element_pairs`.
        May have fewer items than `atom_element_pairs`.
    run_tasks : list of DeltaRunTask
        Information about which executions of `compile_tasks` are
        needed to produce delta amplitudes for `atom_element_pairs`.
        As many items as there are `atom_element_pairs`.
    """
    # Collect input files that are common to all deltas
    static_files_contents = iodeltas.collect_static_input_files(slab, rpars)

    # Assemble tasks
    comp_tasks_by_hash = {}  # Which versions to compile
    run_tasks = []           # Which deltas to run
    tensordir = Path(f'{DEFAULT_TENSORS}_{rpars.TENSOR_INDEX:03d}')
    tl_path = rpars.get_tenserleed_directory().path
    for atom, element in atom_element_pairs:
        *din, param = iodeltas.generateDeltaInput(atom,
                                                  element,
                                                  slab,
                                                  rpars,
                                                  *static_files_contents)
        hash_ = hashlib.md5(param.encode()).digest()
        compile_task = comp_tasks_by_hash.setdefault(
            hash_,
            DeltaCompileTask(tl_path, len(comp_tasks_by_hash), param),
            )
        run_tasks.append(
            _create_runtask(atom, element, compile_task, log_name, *din)
            )
        _, run_tasks[-1].din_short = din
        run_tasks[-1].tensorname = str(tensordir / f'T_{atom.num}')
    return list(comp_tasks_by_hash.values()), run_tasks


def _create_runtask(atom, element, compile_task, log_name, din, *_):
    """Return a new DeltaRunTask for an (atom, element) pair."""
    delta_name = _get_unique_delta_file_name(atom, element)
    run_task = DeltaRunTask(compile_task, din, delta_name, log_name=log_name)
    atom.current_deltas.append(delta_name)
    return run_task


def _compile_and_run_deltas_in_parallel(rpars, compile_tasks, run_tasks):
    """Compile and run multiple delta-amplitude calculations in parallel."""
    rpars.updateCores()  # In case it was not known yet
    _compile_deltas_in_parallel(rpars, compile_tasks)
    if rpars.STOP:
        return
    _run_deltas_in_parallel(rpars, run_tasks)
    if rpars.STOP:
        return

    # Clean up compile folders
    for comp_task in compile_tasks:
        comp_task.remove_folder(rpars)


def _compile_deltas_in_parallel(rpars, compile_tasks):
    """Compile multiple delta-amplitudes in a parallelized manner."""
    if not compile_tasks:  # Nothing to compile
        return False
    compiler = ParallelizedCompilePool(compile_tasks)
    compiler.run(rpars)
    return True


def _ensure_tensors_loaded(slab, rpars):
    """Unpack the current Tensors and ensure `slab` is up to date with them."""
    tensors_dir = Path(DEFAULT_TENSORS)
    if not tensors_dir.is_dir():
        logger.error(f'No {tensors_dir} directory found.')
        raise FileNotFoundError(f'{tensors_dir} not found')
    iotensors.fetch_unpacked_tensor(rpars.TENSOR_INDEX)
    if 1 not in rpars.runHistory:
        load_from = tensors_dir / f'{DEFAULT_TENSORS}_{rpars.TENSOR_INDEX:03d}'
        logger.debug(
            'Running without reference calculation, checking input files '
            f'in {load_from.name} to determine original configuration.'
            )
        iotensors.getTensorOriStates(slab, load_from)
        slab.restoreOriState(keepDisp=True)


def _execute_deltas(rpars, prepare_delta_tasks):
    """Actually execute a delta-amplitude calculation.

    Parameters
    ----------
    rpars : Rparams
        The **main** run parameters of the calculation, i.e., not
        the ones of subdomains for a multi-domain calculation.
        The actual calculation (compilation and execution) is
        skipped if rpars.SUPPRESS_EXECUTION is True. However,
        input files are prepared as needed.
    prepare_delta_tasks : callable
        A function that takes `rpars` as its only argument (passed
        by keyword) and returns compile/run tasks to be executed.

    Returns
    -------
    None.
    """
    delta_tasks = prepare_delta_tasks(rpars=rpars)
    if rpars.SUPPRESS_EXECUTION:
        rpars.setHaltingLevel(3)
        return
    _compile_and_run_deltas_in_parallel(rpars, *delta_tasks)


def _find_atoms_that_need_deltas(slab, rpars):
    """Return information about atoms that need delta calculations.

    Parameters
    ----------
    slab : Slab
        The slab for which delta-amplitudes are being calculated.
    rpars : Rparams
        The current PARAMETERS.

    Returns
    -------
    attodo : list of Atom
        All atoms in `slab` that have some sort of variation, and that
        thus require delta-amplitudes to be available.
    atElTodo : list of tuples
        (Atom, element) pairs of all atoms in `slab` that require a
        new delta-amplitude calculation.
    vaclist : list of Atom
        All atoms in `attodo` that have partial occupation.
    """
    # go through atoms, remove those that have no variation whatsoever:
    attodo = [at for at in slab if not at.is_bulk]
    j = 0
    while j < len(attodo):
        found = False
        at = attodo[j]
        for el in at.disp_occ.keys():
            at.mergeDisp(el)
        for d in [at.disp_occ, at.disp_geo, at.disp_vib]:
            for el in d:
                if len(d[el]) > 1:
                    found = True
                    break
        if not found:
            for el in at.disp_vib:
                if abs(at.disp_vib[el][0]) >= 1e-4:
                    found = True
                    break
        if not found:
            for el in at.disp_geo:
                if np.linalg.norm(at.disp_geo[el][0]) >= 1e-4:
                    found = True
                    break
        if not found:
            occlists = []
            for k in at.disp_occ:
                occlists.append(at.disp_occ[k])
            for i in range(0, len(occlists[0])):
                totalocc = 0.
                for ol in occlists:
                    if len(ol) <= i:
                        break  # error - will pop up again later...
                    totalocc += ol[i]
                if totalocc < 1 - 1e-4:
                    found = True
                    break
        if not found:
            attodo.pop(j)
        else:
            j += 1

    vaclist = []    # atoms for which a vacancy delta file is needed
    for at in attodo:
        occlists = []
        for k in at.disp_occ:
            occlists.append(at.disp_occ[k])
        for i in range(0, len(occlists[0])):
            totalocc = 0.
            for ol in occlists:
                if len(ol) <= i:
                    err_msg = f'Inconsistent occupancy lists for {at}'
                    logger.error(err_msg)
                    raise ValueError(err_msg)
                totalocc += ol[i]
            if totalocc < 1 - 1e-4:
                vaclist.append(at)
                break

    # check existing delta files
    countExisting = 0
    atElTodo = []
    for at in attodo:
        checkEls = list(at.disp_occ.keys())
        if at in vaclist:
            checkEls.append('vac')
        for el in checkEls:
            dfiles = (f.name for f in Path.cwd().glob(f'DEL_{at.num}_{el}*'))
            found = False
            for df in dfiles:
                if iodeltas.checkDelta(df, at, el, rpars):
                    found = True
                    at.current_deltas.append(df)
                    countExisting += 1
                    break
            if not found:
                atElTodo.append((at, el))

    if len(atElTodo) == 0:
        logger.info('All Delta files specified in DISPLACEMENTS are '
                    'already present in the Deltas.zip file. Skipping new '
                    'calculations.')
        return attodo, atElTodo, vaclist
    if countExisting > 0:
        logger.info(f'{countExisting} of {len(atElTodo) + countExisting} '
                    'required Delta-files are already present. '
                    'Generating remaining {len(atElTodo)} files...')
    return attodo, atElTodo, vaclist


def _get_unique_delta_file_name(atom, element):
    """Return a unique name for a delta file for an (atom, element) pair."""
    def _get_delta_index(file):
        try:
            return int(file.name.split('_')[-1])
        except ValueError:
            return 0

    delta_name_prefix = f'DEL_{atom.num}_{element}'
    delta_indices = (_get_delta_index(f)
                     for f in Path.cwd().glob(f'{delta_name_prefix}_*'))
    return f'{delta_name_prefix}_{max(delta_indices, default=0) + 1}'


def _prepare_deltas_for_domains(rpars):
    """Return compile/run tasks for a multi-domain calculation."""
    compile_tasks = []
    run_tasks = []
    for domain in rpars.domainParams:
        logger.info(f'Collecting input for delta calculations: {domain}')
        if domain.rpars.domainParams:  # Nested domain
            domain_tasks = _prepare_deltas_for_domains(domain.rpars)
        else:
            with execute_in_dir(domain.workdir):
                try:
                    domain_tasks = _prepare_deltas_for_one_domain(
                        domain.slab,
                        domain.rpars,
                        subdomain=True,
                        )
                except Exception:
                    logger.error('Error while creating delta '
                                 f'input for {domain}')
                    raise
        try:
            domain_compile_tasks, domain_run_tasks = domain_tasks
        except (ValueError, TypeError) as exc:
            raise RuntimeError('Unknown error while creating '
                               f'delta input for {domain}') from exc
        compile_tasks.extend(domain_compile_tasks)
        run_tasks.extend(domain_run_tasks)
    return compile_tasks, run_tasks


def _prepare_deltas_for_one_domain(slab, rpars, subdomain=False):
    """Prepare input files and return compile/run tasks for a single slab.

    Parameters
    ----------
    slab : Slab
        The slab for which delta-amplitude calculations should be done.
    rpars : Rparams
        The parameters corresponding to `slab`.
    subdomain : bool, optional
        Whether `slab` is a domain of a multi-domain calculation.
        The default is False.

    Returns
    -------
    comp_tasks : list of DeltaCompileTask
        Information about which executables need to be compiled
        to calculate delta amplitudes for `slab`.
    run_tasks : list of DeltaRunTask
        Information about which executions of `compile_tasks`
        are needed to produce delta amplitudes for `slab`.
    """
    # read DISPLACEMENTS block
    if not rpars.disp_block_read:
        readDISPLACEMENTS_block(rpars,
                                slab,
                                rpars.disp_blocks[rpars.search_index])
        rpars.disp_block_read = True

    _ensure_tensors_loaded(slab, rpars)

    # If there are old deltas, pull them in here
    leedbase.getDeltas(rpars.TENSOR_INDEX, required=False)

    (atoms_with_displacements,
     atom_element_pairs_requiring_new_deltas,
     atoms_with_vacancies) = _find_atoms_that_need_deltas(slab, rpars)
    if not atom_element_pairs_requiring_new_deltas:
        # Nothing to calculate
        return [], []

    _remove_old_param_file()

    # Create compilation and running tasks, as well as a log
    # file for collating the runtime information of the latter.
    collated_logs_name = _prepare_run_log_file(rpars, subdomain)
    delta_tasks = _assemble_tasks(slab,
                                  rpars,
                                  atom_element_pairs_requiring_new_deltas,
                                  collated_logs_name)
    # Ensure stable sorting of the stored delta files. Do so
    # only after assembling the tasks, as this modifies the
    # current_deltas of atom_elements_todo.
    _sort_current_deltas_by_element(atoms_with_displacements,
                                    atoms_with_vacancies)
    iodeltas.write_delta_input_file(*delta_tasks)

    _, run_tasks = delta_tasks
    if run_tasks and not rpars.SUPPRESS_EXECUTION:
        rpars.manifest.add(DEFAULT_DELTAS)

    return delta_tasks


def _prepare_run_log_file(rpars, subdomain):
    """Create a log file for collating those of multiple calculations."""
    log_name = f'delta-{rpars.timestamp}.log'
    if not subdomain:
        logger.info('Generating delta files...\n'
                    'Delta log will be written to local subfolders, '
                    f'and collected in {log_name}')
    log_header = ('Logs from multiple delta calculations are collected '
                  'here. Their order may not be preserved.\n')
    try:
        Path(log_name).write_text(log_header, encoding='utf-8')
    except OSError:
        logger.warning('Error creating delta log file. This will not '
                       'affect execution, proceeding...')
    return log_name


def _remove_old_param_file():
    """Rename or delete a PARAM file in the current directory."""
    param = Path('PARAM')
    try:
        param.replace('PARAM-old')
    except FileNotFoundError:
        return  # Nothing to do
    except OSError:
        pass
    try:
        param.unlink()
    except OSError:
        logger.warning(
            'Section Delta-Amplitudes: Cannot rename/remove old PARAM file. '
            'This might cause the Delta generation to fail!'
            )


def _run_deltas_in_parallel(rpars, run_tasks):
    """Execute multiple delta-amplitude calculations in parallel."""
    if not run_tasks:  # Nothing to run
        return
    executable = ParallelizedRunPool(run_tasks)
    executable.run(rpars)


def _sort_current_deltas_by_element(atoms, atoms_with_vacancies):
    """Re-sort the current_deltas for each `atoms` by element."""
    # See bf776a37e14ece851cc8c783a7c376a44e55145f for details on
    # why sorting is needed.
    # Each (atom, element) pair should have, by now, exactly one delta
    # file. In fact, .current_deltas is cleared (i) before each refcalc
    # (in refcalc._reinitialize_deltas) and (ii) after each search
    # segment (in run_sections, after each SUPERPOS R, via calls to
    # slab.restoreOriState(keepDisp=False). The sorting we do here
    # would not be needed if we would fix #447. However, we would
    # still probably want to raise if some elements have no delta.

    def _by_element(delta_file):
        """Extract the "element" from a `delta_file` name."""
        return delta_file.split('_')[-2].lower()

    for atom in atoms:
        current_deltas = sorted(atom.current_deltas, key=_by_element)
        deltas_by_element = {
            el: tuple(fnames)
            for el, fnames in itertools.groupby(current_deltas,
                                                key=_by_element)
            }
        duplicate_deltas = {el: fnames
                            for el, fnames in deltas_by_element.items()
                            if len(fnames) > 1}
        if duplicate_deltas:
            raise DeltasError(
                f'Found multiple delta files for {atom}, elements '
                + ', '.join(duplicate_deltas)
                )
        element_names = list(atom.disp_occ)
        if atom in atoms_with_vacancies:
            element_names.append('vac')
        sorted_by_element = []
        for element in element_names:
            try:
                sorted_by_element.append(deltas_by_element[element.lower()][0])
            except KeyError:
                raise DeltasError(f'Found no delta files for {atom}, '
                                  f'element {element}') from None
        atom.current_deltas = sorted_by_element
