"""Section Reference Calculation."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Alexander M. Imre (@amimre)',
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2020-08-11'
__license__ = 'GPLv3+'

from dataclasses import dataclass
from dataclasses import field
import logging
from pathlib import Path
import shutil

import fortranformat as ff
import numpy as np

from viperleed.calc.classes.executable.compiler import Fortran77CompileTask
from viperleed.calc.classes.executable.compiler import ParallelizedCompilePool
from viperleed.calc.classes.executable.compiler import ParallelizedCompileTask
from viperleed.calc.classes.executable.runner import ParallelizedRunPool
from viperleed.calc.classes.executable.runner import ParallelizedRunTask
from viperleed.calc.classes.executable.runner import RunTaskError
from viperleed.calc.classes.executable.runner import SingleThreadRunTask
from viperleed.calc.constants import DEFAULT_TENSORS
from viperleed.calc.files import beams as iobeams
from viperleed.calc.files import iolib
from viperleed.calc.files import iorefcalc
from viperleed.calc.files.ivplot import plot_iv
from viperleed.calc.lib import fs_utils
from viperleed.calc.lib import leedbase
from viperleed.calc.lib.context import execute_in_dir

logger = logging.getLogger(__name__)
_TENSOR_INPUT_FILES = (
    # These are input/output files of the calculation that are stored
    # inside Tensors_XXX.zip files for purposes of reverting to the
    # same state without re-running a full reference calculation
    'IVBEAMS',
    'PARAMETERS',
    'PHASESHIFTS',
    'POSCAR',
    'VIBROCC',
    )
_MUFTIN_NAME = 'muftin.f'
_SMALL_LMAX = 6
_SMALL_INTENSITY = 1e-10


class RefcalcCompileTask(ParallelizedCompileTask, Fortran77CompileTask):
    """Information to compile a reference calculation executable.

    Notes
    -----
    It is important to create instances of this class while
    the current directory is the **main** work directory for
    the reference calculation to be compiled.
    """

    exec_dir_fmt = '{__name__}-compile_LMAX{__id__}'
    long_name = 'reference calculation'
    short_name = 'refcalc'
    src_to_oname = {
        'ref-calc*': 'main.o',
        'lib.tleed*': 'lib.tleed.o',
        _MUFTIN_NAME: 'muftin.o',
        }
    static_src_files = (
        'lib/lib.tleed*',
        'src/ref-calc*',
        'src/GLOBAL',
        )

    # lmax is the executable_id
    def __init__(self, source_dir, lmax, param):
        """Initialize instance.

        Parameters
        ----------
        source_dir : Path
            Path to the folder containing the static Fortran
            source files to be compiled.
        lmax : int
            The maximum angular momentum quantum number used
            for the reference calculation. This value affects
            both the .exec_dir and the .executable attributes.
        param : str
            Contents of the PARAM file, defining array dimensions
            for compilation.

        Returns
        -------
        None.
        """
        self.lmax = lmax
        self._basedir = Path.cwd()  # The main work folder
        super().__init__(source_dir, lmax, param)

    def _get_dynamic_source_files(self):
        """Yield paths to the runtime-generated source files."""
        muftin = self._basedir / _MUFTIN_NAME
        if muftin.is_file():
            yield self._source_dir / _MUFTIN_NAME


class SingleThreadedRefcalcTask(SingleThreadRunTask):
    """A refcalc that does all energies in Fortran code."""

    @property
    def name(self):
        """Return a name for this task."""
        return '(single-threaded)'

    def _at_startup(self):
        """Emit log messages right before executing this task."""
        super()._at_startup()
        logger.info(
            f'{self.long_name.capitalize()} running without parallelization. '
            'Set the N_CORES parameter to speed it up.'
            )


class ParallelizedRefcalcTask(ParallelizedRunTask):
    """A refcalc for a single energy, parallelized in Python."""

    def __init__(self,
                 compile_task,
                 piped_input,
                 energy,
                 tl_version,
                 collect_at,
                 **kwargs):
        """Initialize instance.

        Parameters
        ----------
        compile_task : RefcalcCompileTask
            The task that was used to create an executable for this
            calculation.
        piped_input : str
            Contents of the input piped to the reference-calculation
            executable. It is automatically adapted to this task's
            energy and LMAX.
        energy : float
            The electron energy (in electronvolts) for this reference
            calculation. Only used if not `single_threaded`.
        tl_version : Version
            The TensErLEED version used to compile the executable.
        collect_at : Pathlike, optional
            Folder to which the results of the calculation should be
            moved after completion.
        **kwargs : object
            Keyword arguments passed unaltered to the parent class.

        Returns
        -------
        None.
        """
        super().__init__(compile_task, piped_input, **kwargs)
        self._energy = energy
        self._tl_version = tl_version
        self._collect_at = Path(collect_at).resolve()
        self._piped_input = self._adapt_piped_input()
        self._exec_dir = Path(f'{self.short_name}-part_{energy:.2f}eV')

    @property
    def name(self):
        """Return a name for this task."""
        return self.exec_dir.name

    def _adapt_piped_input(self):
        """Return a modified version of self._piped_input to fit this task."""
        # Energy is in the second line.
        comment, _, rest = self._piped_input.split('\n', maxsplit=2)
        # pylint: disable-next=magic-value-comparison
        if self._tl_version < '1.7.0':
            e_formatter = ff.FortranRecordWriter('3F7.2')
            e_justify = 24
        else:
            e_formatter = ff.FortranRecordWriter('3F9.2')
            e_justify = 30
        egy_line = e_formatter.write([self._energy, self._energy + 0.01, 1.0])
        egy_line = f'{egy_line:<{e_justify}}EI,EF,DE'
        # Now replace LMAX, making sure 'LMAX' can be part of the directory
        # name. This works because, even if the directory were to be named
        # LMAX, there is a timestamp after it rather than a '\n'
        before_lmax, after_lmax = rest.split('   LMAX', maxsplit=1)
        before_lmax, *_ = before_lmax.rsplit('\n', maxsplit=1)
        lmax_line = str(self._compile_task.lmax).rjust(3).ljust(45) + 'LMAX'
        fin = '\n'.join(
            (comment, egy_line, before_lmax, lmax_line, after_lmax.lstrip())
            )
        return fin

    def _collect_results(self):
        """Move/copy results to global collection path."""
        dest = self._collect_at
        energy = f'_{self._energy:.2f}eV'
        tensorfiles = (f for f in Path().glob('T_*') if f.is_file())
        for tensor in tensorfiles:
            try:  # Move instead of copy: They're large.
                fs_utils.move(tensor, dest/f'{tensor.name}{energy}')
            except OSError as exc:
                logger.error(f'Failed to copy {self.short_name} output file '
                             f'{tensor} to main folder.', exc_info=True)
                raise RunTaskError('Failed to copy Tensor file out.',
                                   task=self) from exc
        try:
            shutil.copy2('fd.out', dest/f'fd{energy}.out')
        except OSError as exc:
            logger.error(f'Failed to copy {self.short_name} output file fd.out '
                         'to main folder.', exc_info=True)
            raise RunTaskError('Failed to copy fd.out file out.',
                               task=self) from exc
        try:
            shutil.copy2('amp.out', dest/f'amp{energy}.out')
        except FileNotFoundError:
            # pylint: disable-next=magic-value-comparison
            if self._tl_version >= '1.7.3':
                logger.warning(f'{self.short_name.capitalize()} output file '
                               'amp.out not found.')
        except OSError as exc:      # warn but continue
            logger.warning(f'Failed to copy {self.short_name} output file '
                           f'amp.out to main folder: {exc}')

    def _fetch_input_files(self):
        """Write local FIN to file."""
        try:
            Path(f'{self.short_name}-FIN').write_text(self._piped_input,
                                                      encoding='utf-8')
        except OSError:
            pass  # local FIN is just for information


def refcalc(slab, rpars, subdomain=False, parent_dir=None):
    """Main function to execute the reference calculation segment."""
    if rpars.domainParams:
        refcalc_domains(rpars)
        return
    slab.update_cartesian_from_fractional(update_origin=True)
    slab.update_layer_coordinates()
    # delete old refcalc-fd.out if present - not earlier because can be input
    #   for r-factor calculation if no refcalc is executed
    try:
        Path('refcalc-fd.out').unlink()
    except FileNotFoundError:
        pass
    fin = _prepare_input_files(slab, rpars)
    if rpars.SUPPRESS_EXECUTION:
        logger.warning('SUPPRESS_EXECUTION parameter is on. Reference '
                       'calculation will not proceed. Stopping...')
        rpars.setHaltingLevel(3)
        return

    energies = np.arange(rpars.THEO_ENERGIES.start,                             # TODO: use better arange
                         rpars.THEO_ENERGIES.stop+0.01,
                         rpars.THEO_ENERGIES.step)
    rpars.updateCores()
    single_threaded = rpars.N_CORES <= 1

    # first, figure out for which LMAX to compile:
    lmax_per_energy = _infer_lmax_values(rpars, energies, single_threaded)

    # collect compile tasks
    comp_tasks_by_lmax = _prepare_compile_tasks(slab,
                                                rpars,
                                                set(lmax_per_energy.values()))
    # collect run tasks
    collection_dir = _prepare_collection_directory(single_threaded)
    logname = _prepare_run_log_file(rpars, single_threaded)
    ref_tasks = _prepare_run_tasks(single_threaded,
                                   energies,
                                   comp_tasks_by_lmax,
                                   lmax_per_energy,
                                   fin,
                                   logname,
                                   collection_dir,
                                   rpars.TL_VERSION)
    should_stop = _compile_and_run_refcalc(rpars,
                                           tuple(comp_tasks_by_lmax.values()),
                                           ref_tasks,
                                           single_threaded,
                                           parent_dir or Path())
    if should_stop:
        return
    if not single_threaded:
        _combine_parallelized_results(rpars, collection_dir)
    _process_refcalc_results(rpars, slab, subdomain)


def run_refcalc_for_one_domain(domain):
    """Run the reference calculation for a single domain.

    Parameters
    ----------
    domain : DomainParameters
        Information about the domain for which the reference
        calculation should be executed.

    Raises
    ------
    Exception
        Should the reference calculation for `domain` fail.
    """
    with execute_in_dir(domain.workdir):
        try:
            refcalc(domain.slab, domain.rpars, subdomain=True)
        except Exception:
            logger.error('Exception during reference calculation '
                         f'for {domain}: ', exc_info=True)
            raise

# TODO: diffs with single-domain:
# - no warnings for small intensities
# - no plotting of combined IV curves
# - no combined complex amplitudes
def refcalc_domains(rpars):
    """Runs reference calculations for the domains that require them."""
    need_refcalc = [d for d in rpars.domainParams if d.refcalc_required]
    if not need_refcalc:
        logger.info('Found no domain which requires a reference calculation.')
        return
    # make sure there's a compiler ready, and we know the number of cores:
    if rpars.FORTRAN_COMP[0] == "":                                             # TODO: use comp_task?
        try:
            rpars.getFortranComp()
        except Exception:
            logger.error('No fortran compiler found, cancelling...')
            raise
    for dp in rpars.domainParams:                                               # TODO: probably CompileTask, or even Rparams should to this too
        dp.rpars.FORTRAN_COMP = rpars.FORTRAN_COMP
    rpars.updateCores()                                                         # TODO: would be better to also store these in the domains
    logger.info('Running reference calculations in subfolders for domains: %s',
                ', '.join(d.name for d in need_refcalc))

    for domain in need_refcalc:
        logger.info(f'Starting reference calculation for {domain}')
        run_refcalc_for_one_domain(domain)                                      # TODO: should we check STOP?
    logger.info('Domain reference calculations finished.')

    if len(need_refcalc) < len(rpars.domainParams):
        return
    # If refcalcs were done for all domains, get averaged beams                 # TODO: why not always (incl. if we run none)?
    _process_refcalc_results_domains(rpars)


def _check_theobeams_indices_consistent(rpars):
    """Emit log messages if ivbeams and theobeams have inconsistent indices."""
    theobeams = rpars.theobeams['refcalc']
    same_length = len(rpars.ivbeams) == len(theobeams)
    eps = 1e-3
    equivalent = (
        same_length
        and all(ivbeam.isEqual(theobeam, eps=eps)
                for ivbeam, theobeam in zip(rpars.ivbeams, theobeams))
        )
    if equivalent:
        return
    message = ('Number of beams is inconsistent.' if not same_length
               else 'Beam labels are inconsistent.')
    logger.error('The list of beams read from IVBEAMS is not '
                 'equivalent to the list of beams in the fd.out file '
                 f'produced by the reference calculation! {message}')
    rpars.setHaltingLevel(2)


def _clear_slab_oristate(slab):
    """Remove all refcalc-state information from `slab`."""
    for atom in slab:
        atom.oriState = None
    for site in slab.sitelist:
        site.oriState = None


def _combine_parallelized_results(rpars, collection_dir):
    """Collate results from multiple reference-calculation energies."""
    iorefcalc.combine_fdout(oripath=collection_dir)
    if 1 in rpars.TENSOR_OUTPUT:
        iorefcalc.combine_tensors(oripath=collection_dir)
    try:
        shutil.rmtree(collection_dir)
    except OSError:
        logger.warning('Failed to delete empty '
                       f'directory {collection_dir.name}')


def _compile_and_run_refcalc(rpars,
                             comp_tasks,
                             ref_tasks,
                             single_threaded,
                             parent_dir):
    """Execute a reference calculation."""
    if single_threaded:
        should_stop = _compile_and_run_refcalc_single_threaded(rpars,
                                                               comp_tasks[0],
                                                               ref_tasks[0])
    else:
        should_stop = _compile_and_run_refcalc_in_parallel(rpars,
                                                           comp_tasks,
                                                           ref_tasks,
                                                           parent_dir)
    if not should_stop:
        # Clean up compile folders
        for comp_task in comp_tasks:
            comp_task.remove_folder(rpars)
    return should_stop


def _compile_and_run_refcalc_in_parallel(rpars,
                                         comp_tasks,
                                         run_tasks,
                                         parent_dir):
    """Compile and execute a refcalc doing energies in a parallel manner."""
    compiler = ParallelizedCompilePool(comp_tasks)
    compiler.run(rpars, update_from=parent_dir)
    if rpars.STOP:
        return True
    executable = ParallelizedRunPool(run_tasks)
    executable.run(rpars, update_from=parent_dir)
    if rpars.STOP:
        return True
    return False


def _compile_and_run_refcalc_single_threaded(rpars, comp_task, run_task):
    """Compile and execute a refcalc doing all energies in series."""
    comp_task.run(rpars)
    run_task.run()
    return False


def _infer_lmax_values(rpars, energies, single_threaded):
    """Return the LMAX values needed for a refcalc with `energies`.

    Parameters
    ----------
    rpars : Rparams
        The parameters for the refcalc to be executed.
    energies : Iterable of float
        Energies (in eV) for which the reference calculation
        should be performed.
    single_threaded : bool
        Whether the calculation will use one thread.

    Returns
    -------
    lmax_per_energy : dict
        Keys are the items of energies, values the corresponding LMAX.
    """
    uses_one_lmax = (
        single_threaded
        or rpars.LMAX.has_single_value
        # pylint: disable-next=magic-value-comparison
        or rpars.TL_VERSION <= '1.6'
        )
    if uses_one_lmax:
        return {e: rpars.LMAX.max for e in energies}

    # Find appropriate LMAX per energy
    ps_energies = [(i, ps_egy_hartree*leedbase.HARTREE_TO_EV)
                   for i, (ps_egy_hartree, *_) in enumerate(rpars.phaseshifts)]
    max_ps_egy = ps_energies[-1][1]
    lmax_per_energy = {}  # lmax as a function of energy
    warn_small = True
    warn_large = True
    _, _max = rpars.get_limits('LMAX')
    for energy in energies:
        try:
            ps_ind = next(ind
                          for ind, ps_egy in ps_energies
                          if ps_egy >= energy)
        except StopIteration:
            if max_ps_egy > energy + 1:
                logger.warning(
                    f'No approriate phase shifts found for {energy:.2f} eV. '
                    'Will try highest available phase-shift energy '
                    f'{max_ps_egy:.2f} eV instead.'
                    )
            ps_ind = -1
        lmax_cands = {1, rpars.LMAX.min}
        for site_ps in rpars.phaseshifts[ps_ind][1]:
            lmax_cands.update(site_ell for site_ell, ps in enumerate(site_ps)
                              if abs(ps) > rpars.PHASESHIFT_EPS)
        lmax_per_energy[energy] = min(max(lmax_cands), rpars.LMAX.max)
        if lmax_per_energy[energy] < _SMALL_LMAX and warn_small:
            warn_small = False
            logger.debug('Found small LMAX value based on PHASESHIFT_EPS '
                         f'parameter (LMAX = {lmax_per_energy[energy]}, '
                         f'E = {energy:.2f} eV)')
        if lmax_per_energy[energy] > _max:
            lmax_per_energy[energy] = _max
            if warn_large:
                warn_large = False
                logger.info('The LMAX found based on the PHASESHIFT_EPS '
                            f'parameter is greater than {_max}, which is '
                            'currently not supported. LMAX was set to '
                            f'{_max}.')
    return lmax_per_energy


def _warn_if_small_beam_intensities(rpars):
    """Emit log messages if any calculated beam has very small intensity."""
    small_intensities = ', '.join(b.label
                                  for b in rpars.theobeams['refcalc']
                                  if max(b.intens.values()) < _SMALL_INTENSITY)
    if small_intensities:
        logger.warning(
            'Some calculated beams only contain very small intensities. This '
            'may indicate that the beams do not exist for this structure. '
            f'Consider removing them from IVBEAMS: {small_intensities}'
            )


def _pack_tensor(rpars):
    """Copy all relevant files in a subfolder of Tensors."""
    rpars.TENSOR_INDEX = leedbase.getMaxTensorIndex() + 1
    rpars.manifest.add(DEFAULT_TENSORS)
    tensor_folder = Path(DEFAULT_TENSORS)
    tensor_folder /= f'{DEFAULT_TENSORS}_{rpars.TENSOR_INDEX:03d}'
    tensor_folder.mkdir(parents=True, exist_ok=True)
    for tensor_file in Path().glob('T_*'):
        try:
            tensor_file.replace(tensor_folder / tensor_file.name)
        except OSError:
            logger.error('Error moving Tensor files: ')
            raise
    for input_file in _TENSOR_INPUT_FILES:
        try:
            shutil.copy2(input_file, tensor_folder)
        except FileNotFoundError:
            continue
        except OSError:
            logger.warning(f'Failed to add input file {input_file} to '
                           f'{DEFAULT_TENSORS} folder {tensor_folder.name}.')
    try:
        shutil.copy2('refcalc-fd.out', tensor_folder / 'refcalc-fd.out')
    except OSError:
        logger.warning('Failed to copy refcalc-fd.out '
                       f'to {DEFAULT_TENSORS} folder.')


def _prepare_collection_directory(single_threaded):
    """Return the path to the folder where results should be collected."""
    if single_threaded:
        return Path.cwd()

    collection_dir = Path('refcalc-out').resolve()
    if collection_dir.is_dir():
        try:
            shutil.rmtree(collection_dir)
        except OSError:
            logger.warning(
                f'Failed to delete existing folder {collection_dir.name}. '
                'This may cause old data to end up in the final '
                f'{DEFAULT_TENSORS}, check results!'
                )
    collection_dir.mkdir(parents=True, exist_ok=True)
    return collection_dir


def _prepare_compile_tasks(slab, rpars, which_lmax):
    """Return a list of RefcalcCompileTasks for a (`slab`, `rpars`) pair."""
    tl_source = rpars.get_tenserleed_directory()
    tl_path = tl_source.path
    comp_tasks = []
    comp_tasks_by_lmax = {}
    collect_param = ''
    for lmax in which_lmax:
        try:
            param = iorefcalc.writePARAM(slab, rpars, lmax=lmax)
        except Exception:
            logger.error('Exception during writePARAM: ',
                         exc_info=rpars.is_debug_mode)
            raise
        comp_task = RefcalcCompileTask(tl_path, lmax, param)
        comp_tasks.append(comp_task)
        comp_tasks_by_lmax[lmax] = comp_task
        collect_param += f'### PARAM file for LMAX = {lmax} ###\n\n{param}\n\n'
    try:
        Path('refcalc-PARAM').write_text(collect_param, encoding='utf-8')
    except OSError:  # Just for information, can continue
        logger.warning('Error writing refcalc-PARAM file: ', exc_info=True)
    return comp_tasks_by_lmax


def _prepare_input_files(slab, rpars):
    """Create all input files needed for a reference calculation.

    Parameters
    ----------
    slab : Slab
        The slab for which to prepare input files.
    rpars : Rparams
        The run parameters corresponding to `slab`.

    Returns
    -------
    fin_contents : str
        Contents of the FIN file, the input piped to the refcalc
        executable.
    """

    @dataclass
    class _InputBuilder:
        """How should an input file be written."""
        func: callable
        args: tuple = ()
        kwargs: dict = field(default_factory=dict)
        error_msg: str = None

        def exec_(self):
            """Execute self.func with self.args and self.kwargs."""
            try:
                return self.func(*self.args, **self.kwargs)
            except Exception:
                logger.error(self.error_msg
                             or f'Exception during {self.func.__name__}:')
                raise

    to_write = [
        _InputBuilder(iorefcalc.writeAUXLATGEO, args=(slab, rpars)),
        _InputBuilder(iorefcalc.writeAUXNONSTRUCT, args=(slab, rpars)),
        _InputBuilder(iorefcalc.writeAUXGEO, args=(slab, rpars)),
        ]
    # Now version-dependent files.
    # pylint: disable-next=magic-value-comparison
    if rpars.TL_VERSION < '1.7.3':
        to_write.append(
            _InputBuilder(iobeams.writeAUXBEAMS,
                          kwargs={'ivbeams': rpars.ivbeams,
                                  'beamlist': rpars.beamlist})
            )
    # pylint: disable-next=magic-value-comparison
    if rpars.TL_VERSION < '1.7.0':  # muftin.f deprecated in v1.7
        to_write.append(_InputBuilder(iorefcalc.writeMuftin, args=(rpars,)))

    for writer in to_write:
        writer.exec_()

    fin_collector = _InputBuilder(
        iorefcalc.collectFIN,
        kwargs={'version': rpars.TL_VERSION},
        error_msg='Exception while trying to collect input for refcalc FIN:',
        )
    fin_contents = fin_collector.exec_()
    try:
        Path('refcalc-FIN').write_text(fin_contents, encoding='utf-8')
    except OSError:
        logger.error(
            'Exception while trying to write refcalc-FIN file. '
            'Execution will proceed. The exception was: ',
            exc_info=True,
            )
    else:
        logger.debug('Wrote input for refcalc as file refcalc-FIN.')
    return fin_contents


# TODO: very similar to delta's one
def _prepare_run_log_file(rpars, single_threaded):
    """Create a log file for collating those of multiple calculations."""
    log_name = f'refcalc-{rpars.timestamp}.log'
    if single_threaded:
        return log_name
    log_header = ('Logs from multiple reference calculations are '
                  'collected here. Their order may not be preserved.\n')
    try:
        Path(log_name).write_text(log_header, encoding='utf-8')
    except OSError:
        logger.warning('Error creating refcalc log file. This will not '
                       'affect execution, proceeding...')
    return log_name


def _prepare_run_tasks(single_threaded,                                         # TODO: horrible
                       energies,
                       comp_tasks_by_lmax,
                       lmax_per_energy,
                       fin,
                       logname,
                       collection_dir,
                       tl_version):
    """Return a list of RefcalcRunTasks."""
    kwargs = {  # Those common to all tasks
        'piped_input': fin,
        'log_name': logname,
        }
    if single_threaded:
        comp_task = next(iter(comp_tasks_by_lmax.values()))
        return [SingleThreadedRefcalcTask(compile_task=comp_task, **kwargs)]
    kwargs.update({
        'collect_at': collection_dir,
        'tl_version': tl_version,
        })
    comptask_by_energy = {e: comp_tasks_by_lmax[lmax_per_energy[e]]
                          for e in sorted(energies, reverse=True)}
    return [ParallelizedRefcalcTask(comp_task, energy=energy, **kwargs)
            for energy, comp_task in comptask_by_energy.items()]


def _process_refcalc_results(rpars, slab, subdomain):
    """Store refcalc results into `rpars` and `slab`."""
    _store_refcalc_results(rpars)
    _check_theobeams_indices_consistent(rpars)
    if not subdomain:
        _warn_if_small_beam_intensities(rpars)
    _write_and_plot_calculated_beams(rpars)
    _rename_refcalc_result_files()

    # Clear oriState. Current state will be new origin
    _clear_slab_oristate(slab)
    if 1 in rpars.TENSOR_OUTPUT:
        _pack_tensor(rpars)
        _reinitialize_deltas(slab)


def _process_refcalc_results_domains(rpars):
    """Store results of a multi-domain refcalc into `rpars`."""
    _store_domain_averaged_beams(rpars)
    try:                                                                        # TODO: why not complex amplitudes? Why no plot?
        iobeams.write_theobeams(rpars)
    except Exception:
        logger.error('Error writing THEOBEAMS after reference calculation.',
                     exc_info=rpars.is_debug_mode)
    try:
        rpars.fdbeams['superpos'] = iobeams.writeFdOut(
            rpars.theobeams['refcalc'],
            rpars.beamlist,
            filename='refcalc-fd.out',
            header=rpars.systemName,
            )
    except Exception:
        logger.error('Error writing averaged refcalc-fd.out for R-factor '
                     'calculation.', exc_info=rpars.is_debug_mode)


def _reinitialize_deltas(slab):
    """Remove references to deltas from previous tensors.

    Delete old delta files in main work folder, if necessary
    (there should not be any, unless there was an error). Also,
    empty all atom.current_deltas because they would refer to
    previous tensors.

    Parameters
    ----------
    slab : Slab
    """
    # delete old delta files in main work folder, if necessary
    deltas_to_remove = (f for f in Path().glob('DEL_*') if f.is_file())
    for delta_file in deltas_to_remove:
        try:
            delta_file.unlink()
        except OSError:
            logger.warning(
                'Error deleting old Delta file in work directory. This may '
                'cause the delta file to incorrectly be labelled as belonging '
                'with the new set of tensors.'
                )

    # empty atom.current_deltas, reset displacements and constraints
    for atom in slab:
        atom.current_deltas = []
        atom.initDisp(force=True)
        atom.constraints = {1: {}, 2: {}, 3: {}}


def _rename_refcalc_result_files():
    """Give clearer names to the files generated by the Fortran code."""
    files = {'fd.out': 'refcalc-fd.out'}
    optional_files = {'amp.out': 'refcalc-amp.out'}
    iolib.rename_files('refcalc output', files, optional_files)


def _store_domain_averaged_beams(rpars):
    """Store in rpars.theobeams the average of those from domains."""
    if 3 in rpars.runHistory and rpars.searchResultConfig:
        weights = [rpars.searchResultConfig[0][i][0]
                   for i in range(0, len(rpars.domainParams))]
        logger.info(
            'Reference calculations were done for all domains. Getting '
            'weighted average over domain beams, using weights from last '
            'search result...'
            )
    else:
        weights = None
        logger.info(
            'Reference calculations were done for all domains, but no '
            'area weights for the different domains are available yet. '
            'Getting unweighted average over domain beams...'
            )
    beams_to_average = [domain.rpars.theobeams['refcalc']
                        for domain in rpars.domainParams]
    rpars.theobeams['refcalc'] = iobeams.averageBeams(beams_to_average,
                                                      weights=weights)


def _store_refcalc_results(rpars):
    """Store the results of the most-recent refcalc from CWD into `rpars`."""
    try:
        iobeams.store_fdout(rpars, 'refcalc')
    except FileNotFoundError:
        logger.error('fd.out not found after reference calculation. '
                     'Check settings and refcalc log.')
        raise
    except Exception:
        logger.error('Error reading fd.out after reference calculation. '
                     'Check settings and refcalc log.')
        raise
    if rpars.theobeams['refcalc'] is None:
        logger.error('No data found in fd.out. Check if file is empty.')
        raise RuntimeError


def _write_and_plot_calculated_beams(rpars):
    """Save to file beams (and amplitudes) produced by the refcalc."""
    try:
        theobeams_norm = iobeams.write_theobeams(rpars)
    except Exception:
        logger.error('Error writing THEOBEAMS after reference calculation: ',
                     exc_info=True)
        rpars.setHaltingLevel(2)
    if len(rpars.theobeams['refcalc'][0].complex_amplitude) != 0:
        try:
            iobeams.write_complex_amplitudes(rpars.theobeams['refcalc'])
        except Exception:
            logger.error('Error writing complex amplitudes after reference '
                         'calculation.', exc_info=rpars.is_debug_mode)
    try:
        plot_iv(theobeams_norm, 'THEOBEAMS.pdf', formatting=rpars.PLOT_IV)
    except Exception:
        logger.warning('Error writing THEOBEAMS.pdf after reference '
                       'calculation.')
