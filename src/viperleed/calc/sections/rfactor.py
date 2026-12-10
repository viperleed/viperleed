"""Section Rfactor."""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Alexandra Mia Imre (@alexmiame)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2020-08-11'
__license__ = 'GPLv3+'

import logging
import os
from pathlib import Path
import shutil
import subprocess

from viperleed.calc.constants import DEFAULT_OUT, DEFAULT_SUPP, DEFAULT_TENSORS
from viperleed.calc.files import iorefcalc
from viperleed.calc.files import iorfactor
from viperleed.calc.files import iotensors
from viperleed.calc.files.parameters.checker import (
    PYTHON_RFACTOR_INTPOL_DEG,
    )
from viperleed.calc.files.parameters.errors import ParameterConflictError
from viperleed.calc.lib import fs_utils, leedbase
from viperleed.calc.lib.checksums import validate_multiple_files
from viperleed.calc.lib.rfactor import v0r_scan
from viperleed.calc.lib.rfactor.selection import select_rfactor

logger = logging.getLogger(__name__)


def rfactor(sl, rp, index, for_error=False, only_vary=None):
    """Run the R-factor calculation for refcalc or superpos.

    Parameters
    ----------
    sl : Slab
        The slab.
    rp : Rparams
        The PARAMETERS.
    index : int
        Section index. 11 for the reference calculation, 12 for
        superpos.
    for_error : bool, optional
        Whether the calculation is meant for error curves. If so,
        rp.best_v0r must be set, and R factors are evaluated at
        that shift. Default is False.
    only_vary : list of SearchPar, optional
        The search parameters that vary in the superpos output for
        error calculations. Used only by the legacy R-factor
        calculation. Default is None.

    Returns
    -------
    list or numpy.ndarray
        If not for_error, the R factor of each experimental beam
        at the best V0r shift. Otherwise, one overall R factor
        for each structural variation (displacement step) in the
        superpos output, in the order of the variations. Both
        calculation backends follow this contract. An empty list
        is returned if no calculation could be performed.

    Raises
    ------
    RuntimeError
        If for_error and rp.best_v0r is not set, or if no spectrum
        data can be found.
    ValueError
        If the stored spectrum data are inconsistent with each other
        or, for the Python R factor, with rp.THEO_ENERGIES.
    ParameterConflictError
        If the Python R factor is used and rp.INTPOL_DEG is not 3.
    RfactorError
        If the Python R factor is used and rp.THEO_ENERGIES or
        rp.IV_SHIFT_RANGE are not fully defined, if there are no
        experimental beams, or, for_error, if rp.best_v0r is
        inconsistent with the interpolation step.
    """
    if rp.THEO_ENERGIES.n_energies < 2:
        logger.info("Only one theoretical energy found: Cannot "
                    "calculate a meaningful R-Factor. Stopping...")
        return []
    if for_error and rp.best_v0r is None:
        # Cannot proceed with planned section
        err_msg = ("Cannot calculate R-factor for error without a stored"
                   "V0r value. Execute a normal R-factor calculation first.")
        rp.setHaltingLevel(3)
        logger.error(err_msg)
        raise RuntimeError(err_msg)

    # Both refcalc (11) and superpos should work fine with new R-factor
    if index == 11:
        name = "refcalc"
    else:
        name = "superpos"
    _need_spectra = (index == 11 and not len(rp.refcalc_fdout)
                     or index == 12 and not len(rp.superpos_specout))
    if _need_spectra:
        _fetch_and_check_spectra(rp, index, name)
    theobeams = rp.theobeams[name]

    # Branch off for new R factor calculation
    if not rp.R_FACTOR_LEGACY and for_error:
        variations = iorefcalc.read_fdout_variations(rp.superpos_specout)
        return run_new_rfactor_for_error(sl, rp, variations)
    if not rp.R_FACTOR_LEGACY:
        return run_new_rfactor(sl, rp, name, theobeams)
    return run_legacy_rfactor(sl, rp, for_error, name, theobeams, index, only_vary)


def _fetch_and_check_spectra(rp, index, name):
    """Look for full-dynamic spectra, then check consistency."""
    if index == 11:
        fn = Path("refcalc-fd.out")
    else:
        fn = Path("superpos-spec.out")
    directory = None
    path = None
    if fn.is_file():
        directory = Path.cwd().name
        path = fn
    elif (DEFAULT_OUT / fn).is_file():
        directory = DEFAULT_OUT
        path = DEFAULT_OUT / fn
    elif index == 11:
        # try getting from Tensors
        iotensors.fetch_unpacked_tensor(rp.TENSOR_INDEX)
        directory = Path(f"{DEFAULT_TENSORS}_{rp.TENSOR_INDEX:03d}")
        if (DEFAULT_TENSORS / directory / fn).is_file():
            path = DEFAULT_TENSORS / directory / fn

    if path:
        logger.warning("R-factor calculation was called without stored "
                       f"spectrum data. Reading from file {fn} in {directory} "
                       "folder...")
    else:
        logger.error("Cannot execute R-factor calculation: no stored "
                     f"spectrum data and no {fn} file was found.")
        raise RuntimeError("No spectrum data found")
    try:
        theobeams, theospec = iorefcalc.readFdOut(readfile=path)
    except Exception:
        logger.error(f"Failed to read {path}")
        raise

    # if we haven't returned, then it was read. check data vs ivbeams:
    if index == 11:
        rp.refcalc_fdout = theospec
    else:
        rp.superpos_specout = theospec
    rp.theobeams[name] = theobeams

    eps = 1e-3
    consistent = (len(rp.ivbeams) == len(theobeams)
                  and all(any(ivbeam.isEqual(theobeam, eps=eps)
                              for theobeam in theobeams)
                              for ivbeam in rp.ivbeams))
    if not consistent:
        logger.error("The list of beams read from IVBEAMS is not equivalent "
                     f"to the list of beams in {path}. R-Factor calculation "
                     "cannot proceed.")
        raise ValueError("Contradiction in beam sets")


def _prepare_new_rfactor(sl, rp, theobeams, for_error):
    """Return what the Python R-factor calculations have in common.

    Parameters
    ----------
    sl : Slab
        The slab, used to find the correspondence between
        experimental and theoretical beams.
    rp : Rparams
        The PARAMETERS. IV_SHIFT_RANGE may get its step set.
    theobeams : Sequence
        Theoretical Beam objects to compare to experiment.
    for_error : bool
        Whether the V0r shift is fixed to rp.best_v0r.

    Returns
    -------
    r_func : callable
        The R-factor function for rp.R_FACTOR_TYPE.
    theo_range : TheoEnergies
        Energies of the theory data to be used.
    iv_shift : IVShiftRange
        The V0r shifts to be tried.
    beam_correspondence : tuple
        Correspondence of experimental to theoretical beams.

    Raises
    ------
    ParameterConflictError
        If rp.INTPOL_DEG is not 3, which the Python R factor requires.
        Normally rejected earlier, when PARAMETERS are interpreted.
    """
    if rp.INTPOL_DEG != PYTHON_RFACTOR_INTPOL_DEG:
        raise ParameterConflictError(
            "INTPOL_DEG",
            "R_FACTOR_LEGACY",
            message=(
                "The Python R factor supports only cubic interpolation "
                f"(INTPOL_DEG = {PYTHON_RFACTOR_INTPOL_DEG}), but "
                f"INTPOL_DEG is {rp.INTPOL_DEG}. Use R_FACTOR_LEGACY = "
                "True to use the TensErLEED R factor."
                ),
            )
    # select the R-factor function for R_FACTOR_TYPE
    r_func = select_rfactor(rp.R_FACTOR_TYPE)
    logger.info('Calculating R-factor type '
                f'{rp.R_FACTOR_TYPE.name.lower()}.')

    _, theo_range, iv_shift, _ = iorfactor.prepare_rfactor_energy_ranges(
        rp, theobeams, for_error, n_expand=(rp.INTPOL_DEG - 1) // 2
    )

    # find correspondence experimental to theoretical beams:
    beam_correspondence = leedbase.getBeamCorrespondence(sl, rp)
    beam_correspondence = tuple(beam_correspondence)
    logger.debug(f'Beam correspondence: {beam_correspondence}')
    return r_func, theo_range, iv_shift, beam_correspondence


def run_new_rfactor_for_error(sl, rp, theobeams_per_variation):
    """Run the Python R-factor calculation for error curves.

    R factors are evaluated at the fixed V0r shift rp.best_v0r.
    Nothing is stored in rp, and no files are written.

    Parameters
    ----------
    sl : Slab
        The slab, used to find the correspondence between
        experimental and theoretical beams.
    rp : Rparams
        The PARAMETERS. Attributes read include THEO_ENERGIES,
        expbeams, best_v0r, IV_SHIFT_RANGE, V0_IMAG, R_FACTOR_TYPE,
        and INTPOL_DEG. IV_SHIFT_RANGE may get its step set.
    theobeams_per_variation : Sequence
        One sequence of theoretical Beam objects for each structural
        variation (displacement step).

    Returns
    -------
    r_fac_overall : list of float
        Overall R factor of each variation, in the same order.

    Raises
    ------
    ParameterConflictError
        If rp.INTPOL_DEG is not 3, which the Python R factor requires.
        Normally rejected earlier, when PARAMETERS are interpreted.
    """
    r_func, theo_range, iv_shift, beam_correspondence = (
        _prepare_new_rfactor(sl, rp, theobeams_per_variation[0],
                             for_error=True)
        )
    r_fac_overall = []
    for theobeams in theobeams_per_variation:
        scan = v0r_scan.scan_v0r(
            r_func,
            rp.V0_IMAG,
            rp.expbeams,
            theobeams,
            beam_correspondence,
            iv_shift,
            theo_range,
        )
        r_fac_overall.append(scan.r_factor(groups=None))
    return r_fac_overall


def run_new_rfactor(sl, rp, name, theobeams):
    """Run the spline-based (Python) R-factor calculation.

    The V0r shift in rp.IV_SHIFT_RANGE that minimizes the overall R
    factor is found, and R factors are evaluated at that shift. If
    rp.PLOT_IV['plot'], PDF files with the R-factor plots are written.

    Parameters
    ----------
    sl : Slab
        The slab, used to find the correspondence between
        experimental and theoretical beams.
    rp : Rparams
        The PARAMETERS. Attributes read include THEO_ENERGIES,
        expbeams, IV_SHIFT_RANGE, V0_IMAG, R_FACTOR_TYPE, INTPOL_DEG,
        and PLOT_IV. Attributes set: best_v0r, last_R, stored_R[name].
        IV_SHIFT_RANGE may get its step set.
    name : str
        Either 'refcalc' or 'superpos'. Key under which the R factors
        are stored in rp.stored_R, and part of the PDF file names.
    theobeams : Sequence
        Theoretical Beam objects to compare to experiment.

    Returns
    -------
    r_fac_per_beam : numpy.ndarray
        R factor of each experimental beam at the best V0r shift.

    Raises
    ------
    ParameterConflictError
        If rp.INTPOL_DEG is not 3, which the Python R factor requires.
        Normally rejected earlier, when PARAMETERS are interpreted.
    """
    r_func, theo_range, iv_shift, beam_correspondence = (
        _prepare_new_rfactor(sl, rp, theobeams, for_error=False)
        )
    scan = v0r_scan.scan_v0r(
        r_func,
        rp.V0_IMAG,
        rp.expbeams,
        theobeams,
        beam_correspondence,
        iv_shift,
        theo_range,
    )
    rp.best_v0r = scan.best_v0r
    logger.info(
        f'Best inner potential shift: {scan.best_v0r:.2f} eV with '
        f'R = {scan.best_r:.4f}'
    )

    # calculate R-factors at best shift
    logger.debug('Calculating R-factors...')
    r_fac_overall = scan.r_factor(groups=None)

    integer_fractional_mask = determine_integer_or_fractional(rp)
    r_fac_integer, r_fac_fractional = scan.r_factor(
        groups=integer_fractional_mask,
        num_groups=2,
    )
    r_fac_per_beam = scan.r_factor(groups="beam")

    # plotting
    if rp.PLOT_IV['plot']:
        outname = f'Rfactor_plots_{name}.pdf'
        aname = ''  # Only R factors with Y functions have an analysis
        if rp.R_FACTOR_TYPE in iorfactor.ANALYSIS_R_FACTORS:
            aname = f'Rfactor_analysis_{name}.pdf'
        iorfactor.write_Rfactorpdf_from_splines(
            rp,
            scan.theo_spline,
            scan.exp_spline,
            scan.out_grid,
            r_fac_per_beam,
            outname=outname,
            analysis_file=aname,
        )

    # store R-factors
    rp.last_R = r_fac_overall
    rp.stored_R[name] = (r_fac_overall, r_fac_integer, r_fac_fractional)

    # return the per-beam R-factors
    return r_fac_per_beam


def run_legacy_rfactor(sl, rp, for_error, name, theobeams, index, only_vary):

    if index == 11:
        theospec = rp.refcalc_fdout
    elif index == 12:
        theospec = rp.superpos_specout
    # WEXPEL before PARAM, to make sure number of exp. beams is correct
    try:
        iorfactor.writeWEXPEL(sl, rp, theobeams, for_error=for_error)
    except Exception:
        logger.error("Exception during writeWEXPEL: ")
        raise
    try:
        iorfactor.writeRfactPARAM(rp, theobeams,
                                  for_error=for_error,
                                  only_vary=only_vary)
    except Exception:
        logger.error("Exception during writeRfactPARAM: ")
        raise

    # get fortran files and compile
    try:
        tl_source = rp.get_tenserleed_directory()
        tl_path = tl_source.path
        libpath = tl_path / "lib"
        libname = next(libpath.glob("rfacsb*"))                                 # StopIteration??
        srcpath = tl_path / "src"
        srcname = next(srcpath.glob("rfactor.*"))                               # StopIteration??
        shutil.copy2(libname, libname.name)  # Copy here from source
        shutil.copy2(srcname, srcname.name)  # Copy here from source
    except Exception:
        logger.error(
            "Error getting TensErLEED files for r-factor calculation:"
            )
        raise
    if rp.SUPPRESS_EXECUTION:
        logger.warning("SUPPRESS_EXECUTION parameter is on. R-factor "
                       "calculation will not proceed. Stopping...")
        rp.setHaltingLevel(3)
        return []
    # validate checksums
    if not rp.TL_IGNORE_CHECKSUM:
        files_to_check = (Path(libpath) / libname,
                          Path(srcpath) / srcname)
        validate_multiple_files(files_to_check, logger,
                                "R-factor", rp.TL_VERSION)

    logger.info("Compiling fortran input files...")
    rfacname = f"rfactor-{rp.timestamp}"
    if rp.FORTRAN_COMP[0] == "":
        rp.getFortranComp()
    # compile
    _pre, _post = rp.FORTRAN_COMP
    ctasks = [
        (f"{_pre} -o rfacsb.o -c", libname.name, _post),
        (f"{_pre} -o main.o -c", srcname.name, _post),
        (f"{_pre} -o {rfacname}", "rfacsb.o main.o", _post)
        ]

    # Compile
    compile_log = Path("compile-rfactor.log")
    try:
        leedbase.fortran_compile_batch(ctasks, logname=compile_log)
    except Exception:
        logger.error("Error compiling fortran files: ", exc_info=True)
        # move compile log to compile_logs directory
        leedbase.copy_compile_log(rp, compile_log, "rfactor-compile")
        raise

    # move log file to supp
    try:
        fs_utils.move(compile_log, "compile_logs" / compile_log)
    except OSError:
        logger.warning(f"Could not move {compile_log} to {DEFAULT_SUPP}")
    # run
    rfaclogname = Path(rfacname).with_suffix(".log")
    logger.info(
        "Starting R-factor calculation...\n"
        f"R-factor log will be written to file {rfaclogname}"
        )
    try:
        with rfaclogname.open("w") as log:
            subprocess.run(
                str(Path(rfacname).resolve()),
                input=theospec,
                encoding="ascii",
                stdout=log,
                stderr=log,
                )
    except Exception:
        logger.error("Error during R-factor calculation. "
                     "Also check R-factor log file.")
        raise
    logger.info("Finished R-factor calculation. Processing files...")
    # rename and move files
    try:
        os.rename("WEXPEL", "rfactor-WEXPEL")
    except OSError:
        logger.warning("Failed to rename R-factor input "
                       "file WEXPEL to rfactor-WEXPEL")
    try:
        os.rename("PARAM", "rfactor-PARAM")
    except OSError:
        logger.warning("Failed to rename R-factor input "
                       "file PARAM to rfactor-PARAM")
    if not Path("ROUT").is_file():
        logger.error("No ROUT file was found after R-Factor calculation!")
        rp.setHaltingLevel(2)
        return []

    # read output
    if for_error:
        try:
            rfaclist = iorfactor.readROUTSHORT()
        except Exception:
            logger.error("Error reading ROUTSHORT file",
                         exc_info=rp.is_debug_mode)
            rp.setHaltingLevel(2)
        return rfaclist

    try:
        (rfac, r_int, r_frac), v0rshift, rfaclist = iorfactor.readROUT()
    except Exception:  # TODO catch correct exception
        logger.error("Error reading ROUT file", exc_info=rp.is_debug_mode)
        rp.setHaltingLevel(2)
        return []

    logger.info("With inner potential shift of {:.2f} eV: "
                "R = {:.4f}\n".format(v0rshift, rfac))
    rp.best_v0r = v0rshift
    dir_list = [Path(), Path(DEFAULT_OUT)]
    for dir_name in dir_list:
        for f_name in dir_name.glob("R_OUT*"):
            if not f_name.is_file():
                continue
            try:  # delete old R_OUT files
                f_name.unlink()
            except Exception:
                pass
    if rfac <= 0.00001:
        logger.warning(
            "ROUT reports R-Factor as zero. This may mean "
            "something went wrong in the reference "
            "calculation or in the R-factor calculation. "
            "If you are comparing with pseudo-experiment data, "
            "you can ignore this warning."
            )

    f_name = f"R_OUT_{name}_R={rfac:.4f}"
    rp.last_R = rfac
    rp.stored_R[name] = (rfac, r_int, r_frac)
    try:
        os.rename("ROUT", f_name)
    except OSError:
        logger.warning("Failed to rename R-factor "
                       f"output file ROUT to {f_name}")
    if len(rfaclist) != len(rp.expbeams):
        logger.warning("Failed to read R-Factors per "
                       "beam from R-factor output file ROUT.")
        rfaclist = [-1] * len(rp.expbeams)

    if rp.PLOT_IV["plot"]:
        outname = f"Rfactor_plots_{name}.pdf"
        aname = f"Rfactor_analysis_{name}.pdf"
        labelstyle = "overbar" if rp.PLOT_IV["overbar"] else "minus"
        labelwidth = max(beam.getLabel(style=labelstyle)[1]
                         for beam in rp.expbeams)
        try:
            iorfactor.writeRfactorPdf(
                [(b.getLabel(lwidth=labelwidth, style=labelstyle)[0], r)
                 for b, r in zip(rp.expbeams, rfaclist)],
                outName=outname,
                analysisFile=aname,
                v0i=rp.V0_IMAG,
                formatting=rp.PLOT_IV,
                which_r=iorfactor.legacy_r_factor_type(rp),
                )
        except Exception:                                                       # TODO catch correct exception
            logger.warning("Error plotting R-factors.", exc_info=True)
    return rfaclist


def determine_integer_or_fractional(rpars):
    """Determine whether beams are integer or fractional."""
    iorf = []
    for beam in rpars.expbeams:
        if beam.hk[0] % 1.0 or beam.hk[1] % 1.0:
            iorf.append(1)
        else:
            iorf.append(0)
    return tuple(iorf)
