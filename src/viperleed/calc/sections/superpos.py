"""Section Superpos."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Michael Riva (@michele-riva)'
    )
__copyright__ = 'Copyright (c) 2019-2025 ViPErLEED developers'
__created__ = '2020-08-11'
__license__ = 'GPLv3+'

import logging
from pathlib import Path

from viperleed.calc.classes.executable.compiler import SingleThreadCompileTask
from viperleed.calc.classes.executable.runner import SingleThreadRunTask
from viperleed.calc.constants import DEFAULT_OUT
from viperleed.calc.files import beams as iobeams
from viperleed.calc.files import iolib
from viperleed.calc.files import iosuperpos
from viperleed.calc.files.displacements import readDISPLACEMENTS_block
from viperleed.calc.files.iosearch import readSDTL_blocks
from viperleed.calc.files.iosearch import readSDTL_end
from viperleed.calc.lib import leedbase
from viperleed.calc.lib.context import execute_in_dir


CORRECT_TEMINATION_MARKER = '.  CORRECT TERMINATION'
logger = logging.getLogger(__name__)


class SuperposError(Exception):
    """Base exception for superpos-related problems."""


class SuperposCompileTask(SingleThreadCompileTask):
    """Information to compile a superpos executable."""

    long_name = 'superpos calculation'
    short_name = 'superpos'
    src_to_oname = {
        'superpos*': 'main.o',
        'lib.superpos': 'lib.superpos.o',
        }
    static_src_files = (
        'src/superpos*',
        'src/GLOBAL',
        'lib/lib.superpos*',
        )


class SuperposRunTask(SingleThreadRunTask):
    """Information to execute a superpos calculation."""

    @property
    def out_file(self):
        """Return the path to the file that collects calculation results."""
        return self._stdout

    @property
    def _stdout(self):
        """Return the path to the file used as STDOUT."""
        return Path(f'{self.short_name}-spec.out')

    @property
    def _stdout(self):
        """Return the path to the file used as STDOUT."""
        return self.log_file

    def _run(self, *args, **kwargs):
        """Run the superpos calculation."""
        super()._run(*args, **kwargs)
        self._warn_if_terminated_incorrectly()

    def _warn_if_terminated_incorrectly(self):
        """Warn if the log contains markers for incorrect termination."""
        log_contents = self.log_file.read_text(encoding='utf-8')
        err_log = '\n'.join(line for line in log_contents.splitlines()
                            if CORRECT_TEMINATION_MARKER not in line)
        if err_log:
            logger.warning('Superpos output contained the following '
                           f'warnings/error messages:\n{err_log}')


def superpos(slab, rpars, subdomain=False, for_error=False, only_vary=None):
    """Runs the superpos calculation."""
    # check whether there is anything to evaluate
    if not for_error:
        only_vary = None  # Meant to use only for_error
    try:
        config = _fetch_best_configuration(rpars, for_error)
    except (FileNotFoundError, SuperposError) as exc:
        logger.error(str(exc))
        rpars.setHaltingLevel(2)
        return

    if rpars.domainParams:
        superpos_domains(rpars, config)
        return

    # Read DISPLACEMENTS block and fetch deltas
    try:
        _fetch_static_inputs(slab, rpars, for_error, subdomain)
    except SuperposError:  # Logged already
        return

    # now we have configuration and parameters, create input:
    try:
        contrin = _write_runtime_inputs(slab,
                                        rpars,
                                        config[0][1],
                                        for_error,
                                        only_vary)
    except SuperposError:
        rpars.setHaltingLevel(2)
        return

    # if execution is suppressed, stop here:
    if rpars.SUPPRESS_EXECUTION:
        logger.warning('SUPPRESS_EXECUTION parameter is on. Superpos '
                       'calculation will not proceed. Stopping...')
        rpars.setHaltingLevel(3)
        return

    compiler = _compile_superpos(rpars)
    out_file = _run_superpos(compiler, contrin)
    _process_superpos_results(rpars, out_file, for_error)


def superpos_domains(rpars, configs):
    """Run the superpos for a multi-domain calculation.

    Parameters
    ----------
    rpars: Rparams
        The main PARAMETERS of the multi-domain calculation.
    configs : Sequence
        One item per domain, same order as in rpars.domainParams.
        Each item has the form (domain_area, config), where
        `domain_area` is the area of the domain, and `config`
        a list of indices for the displacements of that
        domain identifying the structure to be superposed.

    Raises
    ------
    Exception
        If the superpos calculation fails for any of the domains.
    """
    # make sure search parameters are initialized
    try:
        _ensure_search_pars_available(rpars, slab=None)
    except SuperposError:  # Logged already
        return
    percentages = []
    for (percent, params), domain in zip(configs, rpars.domainParams):
        percentages.append(percent)
        domain.rpars.searchResultConfig = [[(100, params)]]
        logger.info(f'Running superpos calculation for {domain}')
        with execute_in_dir(domain.workdir):
            try:
                superpos(domain.slab, domain.rpars, subdomain=True)
            except Exception:                                                   # TODO: better exception
                logger.error('Error while running superpos '
                             f'calculation for {domain}')
                raise

    logger.info('Getting weighted average over domain beams...')
    rpars.theobeams['superpos'] = iobeams.averageBeams(
        [domain.rpars.theobeams['superpos'] for domain in rpars.domainParams],
        weights=percentages,
        )
    _write_fitbeams(rpars)

    try:
        rpars.fdbeams['superpos'] = iobeams.writeFdOut(
            rpars.theobeams['superpos'],
            rpars.beamlist,
            filename='superpos-spec.out',
            header=rpars.systemName,
            )
    except Exception:                                                           # TODO: better exception
        logger.error('Error writing averaged superpos-spec.out for R-factor '
                     'calculation.', exc_info=rpars.is_debug_mode)


def _best_config_from_sdtl(rpars):
    """Return the best configuration from the most recent search.

    Parameters
    ----------
    rpars : Rparams
        The PARAMETERS corresponding to the search for which the
        best configuration should be returned.

    Returns
    -------
    best_config : list
        One item per domain. Each has the form (domain_area, config),
        where `domain_area` is the area covered by the domain, and
        `config` the the displacements indices that realize the
        best configuration.

    Raises
    ------
    FileNotFoundError
        If no SD.TL file is found in the current directory or its OUT
        subfolder.
    SuperposError
        If reading the best configuration from an existing SD.TL file
        fails.
    """
    cwd = Path()
    sdtl_files = cwd/'SD.TL', cwd/f'{DEFAULT_OUT}/SD.TL'
    try:
        sdtl_file = next(f for f in sdtl_files if f.is_file())
    except StopIteration:
        err_msg = ('Superpos: Found no stored results from recent '
                   'search and no SD.TL file. Cancelling...')
        raise FileNotFoundError(err_msg) from None

    try:
        sdtl = readSDTL_end(filename=str(sdtl_file),
                            n_expect=rpars.SEARCH_POPULATION)
    except Exception as exc:                                                    # TODO: better exception
        err_msg = f'Superpos: Error reading SD.TL: {exc}'
        raise SuperposError(err_msg) from exc

    if sdtl is not None:
        sdtl = readSDTL_blocks('\n'.join(sdtl),
                               whichR=rpars.SEARCH_BEAMS,
                               n_expect=rpars.SEARCH_POPULATION)
    if not sdtl:
        raise SuperposError('Superpos: No data found in SD.TL')

    try:
        return sdtl[0][2][0]  # Most recent block, config, best only
    except IndexError:
        raise SuperposError(
            'Superpos: Failed to read best configuration from SD.TL'
            ) from None


def _compile_superpos(rpars):
    """Compile the Fortran source for the superpos."""
    # Get FORTRAN files and compile them
    compiler = SuperposCompileTask.from_rpars(rpars)
    compiler.run(rpars)
    return compiler


def _run_superpos(compiler, contrin):
    """Execute a compiled executable for the superpos calculation."""
    executable = SuperposRunTask(compiler, piped_input=contrin)
    executable.run()
    return executable.out_file


def _ensure_search_pars_available(rpars, slab):
    """Generate search parameters from input files if not available yet."""
    if 3 not in rpars.runHistory:
        logger.debug('Superpos calculation executed without search. '
                     'Search parameters will be inferred from input files.')
        try:
            rpars.generateSearchPars(slab)
        except Exception as exc:
            logger.error('Error getting search parameters. Superpos will '
                         'stop.')
            raise SuperposError from exc


def _fetch_best_configuration(rpars, for_error):
    """Return the most recent best configuration."""
    if for_error:
        # A configuration is a sequence of (area, indices) items
        return ((None, None),)
    if rpars.searchResultConfig is not None:
        return rpars.searchResultConfig[0]
    return _best_config_from_sdtl(rpars)


def _fetch_static_inputs(slab, rpars, for_error, subdomain):
    """Collect all necessary inputs."""
    # Interpret DISPLACEMENTS block if necessary
    if not rpars.disp_block_read:
        readDISPLACEMENTS_block(rpars,
                                slab,
                                rpars.disp_blocks[rpars.search_index])
        rpars.disp_block_read = True
    if for_error:
        return
    if not any(ind in rpars.runHistory for ind in (2, 3)):
        leedbase.getDeltas(rpars.TENSOR_INDEX, required=True)
    # make sure search parameters are initialized
    if not subdomain:
        _ensure_search_pars_available(rpars, slab)


def _process_superpos_results(rpars, out_file, for_error):
    """Analyze, store, and process superpos results."""
    logger.info('Finished Superpos calculation. Processing files...')
    _rename_input_and_output_files()
    _store_superpos_results(rpars, out_file, for_error=for_error)

    if not for_error:
        _write_fitbeams(rpars)


def _rename_input_and_output_files():
    """Rename relevant inputs/outputs of the Fortran execution."""
    noisy = {'PARAM': 'superpos-PARAM'}
    silent = {'DOC': 'superpos-DOC'}
    iolib.rename_files('R-factor output', noisy, silent_files=silent)


def _store_superpos_results(rpars, out_file, for_error):
    """Store the results of the superpos from file `out_file` into `rpars`."""
    try:
        # if for_error, theobeams will contain only the first variation
        iobeams.store_fdout(rpars, 'superpos', out_file, for_error=for_error)
    except FileNotFoundError:
        logger.error(f'{out_file} not found after superpos calculation.')
        raise
    except Exception:
        logger.error(f'Error reading {out_file} after superpos calculation.')
        raise


def _write_fitbeams(rpars):
    """Write FITBEAMS and its _norm version."""
    try:
        iobeams.write_theobeams(rpars, section='superpos', filename='FITBEAMS')
    except Exception:
        logger.error('Error writing FITBEAMS after superpos calculation.',
                     exc_info=rpars.is_debug_mode)


def _write_runtime_inputs(slab, rpars, config_indices, for_error, only_vary):
    """Write runtime-generated input files and return their contents."""
    contrin = ''
    try:
        contrin = iosuperpos.writeSuperposInput(slab, rpars, config_indices,
                                                for_error=for_error,
                                                only_vary=only_vary)
    except Exception as exc:
        logger.error('Error getting input data for Superpos: ', exc_info=True)
        raise SuperposError from exc

    if not contrin:
        logger.error('Error getting input data for Superpos:'
                     'writeSuperposInput returned empty. Cancelling'
                     'Superpos...')
        raise SuperposError

    logger.debug('Wrote Superpos input successfully')
    return contrin
