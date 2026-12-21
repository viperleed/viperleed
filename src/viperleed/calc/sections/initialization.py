"""Module initialization of viperleed.calc.sections.

ViPErLEED calculation section INITIALIZATION.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    'Alexandra Mia Imre (@alexmiame)',
    'Michele Riva (@michele-riva)',
)
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2020-08-11'
__license__ = 'GPLv3+'

import copy
import logging
import os
from pathlib import Path
import shutil

import numpy as np

from viperleed.calc import symmetry
from viperleed.calc.backends import registry as backends
from viperleed.calc.backends import roles as backend_roles
from viperleed.calc.classes.rparams.domain_params import DomainParameters
from viperleed.calc.classes.slab import AlreadyMinimalError
from viperleed.calc.classes.slab import BulkSlab
from viperleed.calc.classes.slab import NoBulkRepeatError
from viperleed.calc.classes.slab import NoVacuumError
from viperleed.calc.classes.slab import Slab
from viperleed.calc.classes.slab import VacuumError
from viperleed.calc.classes.slab import WrongVacuumPositionError
from viperleed.calc.constants import DEFAULT_DOMAIN_FOLDER_PREFIX
from viperleed.calc.constants import DEFAULT_SUPP
from viperleed.calc.constants import DEFAULT_TENSORS
from viperleed.calc.files import beams as iobeams
from viperleed.calc.files import parameters
from viperleed.calc.files import experiment_symmetry
from viperleed.calc.files import iorefcalc
from viperleed.calc.files import phaseshifts
from viperleed.calc.files import poscar
from viperleed.calc.files import vibrocc
from viperleed.calc.files.beamgen import calc_and_write_beamlist
from viperleed.calc.lib.context import execute_in_dir
from viperleed.calc.lib.math_utils import angle
from viperleed.calc.lib.matrix import NonIntegerMatrixError
from viperleed.calc.lib.matrix import rotation_matrix
from viperleed.calc.lib.version import Version
from viperleed.calc.lib.woods_notation import writeWoodsNotation
from viperleed.calc.sections.cleanup import preserve_original_inputs

logger = logging.getLogger(__name__)

# The PARAMETERS of the Tensors of a domain that are compared with
# the main ones. LMAX only matters for TensErLEED <= 1.6.0.
_LMAX = 'LMAX'
_TENSORS_CHECKED_PARAMS = frozenset({'THEO_ENERGIES', 'BEAM_INCIDENCE',
                                     _LMAX})

# Tolerance for the indices of the beams in the Tensors, which have
# few digits. Same value as used for refcalc results in refcalc.py.
_TENSORS_BEAMS_EPS = 1e-3


def initialization(sl, rp, subdomain=False):
    """Runs the initialization."""
    if not subdomain:
        rp.try_loading_expbeams_file()
    rp.initTheoEnergies()  # may be initialized based on exp. beams

    if (rp.DOMAINS or rp.domainParams) and not subdomain:
        init_domains(rp)
        return

    _check_slab_duplicates_and_vacuum(sl, rp)

    # if necessary, run findSymmetry:
    if sl.planegroup == "unknown":
        symmetry.findSymmetry(sl, rp)
        symmetry.enforceSymmetry(sl, rp)

    # check whether the slab unit cell is minimal:
    try:
        mincell = sl.get_minimal_ab_cell(rp.SYMMETRY_EPS, rp.SYMMETRY_EPS.z)
    except AlreadyMinimalError:
        transform = np.identity(2)
        reducible = False
    else:
        transform = np.dot(sl.ab_cell.T, np.linalg.inv(mincell)).round()
        reducible = True
    ws = writeWoodsNotation(transform)
    if ws:
        ws = f"= {ws}"
    else:
        ws = "M = {} {}, {} {}".format(*transform.astype(int).ravel())
    if reducible and np.isclose(rp.SYMMETRY_CELL_TRANSFORM,
                                np.identity(2)).all():
        ssl = sl.make_subcell(rp, transform=transform)
        if subdomain:
            rp.SYMMETRY_CELL_TRANSFORM = transform
            logger.info(f"Found SYMMETRY_CELL_TRANSFORM {ws}")
            sl.symbaseslab = ssl
            parameters.modify(rp, "SYMMETRY_CELL_TRANSFORM")                    # TODO: there should probably a comment in the PARAMETERS file?
        else:
            logger.warning(
                f"POSCAR unit cell is not minimal (supercell {ws}). "
                "A minimal POSCAR will be written as POSCAR_mincell for "
                "information. Consider calculating with POSCAR_mincell, "
                "or setting SYMMETRY_CELL_TRANSFORM to conserve "
                "translational symmetry."
                )
            poscar.write(ssl, filename='POSCAR_mincell')
            rp.setHaltingLevel(1)
    elif not np.isclose(rp.SYMMETRY_CELL_TRANSFORM, np.identity(2)).all():
        if not np.isclose(rp.SYMMETRY_CELL_TRANSFORM, transform).all():
            logger.warning("SYMMETRY_CELL_TRANSFORM parameter differs from "
                           f"automatically detected supercell {ws}")
            rp.setHaltingLevel(1)
        if sl.symbaseslab is None:
            try:
                sl.symbaseslab = sl.make_subcell(rp,
                                                 rp.SYMMETRY_CELL_TRANSFORM)
            except ValueError as exc:
                logger.error(f'Invalid SYMMETRY_CELL_TRANSFORM. {exc}')
                raise exc
    if sl.symbaseslab is not None:
        logger.info("A symmetry cell transformation was found. Re-running "
                    "slab symmetry search using base unit cell...")
        symmetry.getSymBaseSymmetry(sl, rp)
        try:
            poscar.write(sl.symbaseslab, filename='POSCAR_mincell',
                         comments='all')
        except OSError:
            logger.warning("Exception occurred while writing POSCAR_mincell")

    # generate new POSCAR
    tmpslab = copy.deepcopy(sl)
    tmpslab.sort_original()
    try:
        poscar.write(tmpslab, filename='POSCAR', comments='all')
    except Exception:
        logger.error("Exception occurred while writing new POSCAR")
        raise
    rp.files_to_out.add('POSCAR')
    # generate POSCAR_oricell
    tmpslab.revert_unit_cell()
    try:
        poscar.write(tmpslab, filename='POSCAR_oricell', comments='nodir')
    except OSError:
        logger.error("Exception occurred while writing POSCAR_oricell, "
                     "execution will continue...")

    # Detecting the bulk from BULK_LIKE_BELOW replaces LAYER_CUTS
    # with fractional cuts (see #121). Decide before it whether the
    # user asked for cuts to be detected automatically.
    user_auto_cuts = any(token.is_auto_cut for token in rp.LAYER_CUTS)
    if rp.BULK_LIKE_BELOW > 0:
        if rp.BULK_REPEAT is not None:
            logger.warning('Both BULK_LIKE_BELOW and BULK_REPEAT are defined.'
                           'BULK_LIKE_BELOW will be ignored in favour of the '
                           'explicitly defined bulk repeat vector.')
        else:
            # If successful, the next call updates the relevant rpars
            # attributes: SUPERLATTICE (not written to file),
            # BULK_REPEAT, LAYER_CUTS, and N_BULK_LAYERS (written
            # to file below). The slab will have .layers and the
            # freshly detected .bulkslab.
            sl.detect_bulk(rp)
            bulk_repeat = parameters.modify(
                rp, 'BULK_REPEAT',
                comment='Automatically detected repeat vector',
                )
            parameters.modify(rp, 'LAYER_CUTS')
            parameters.modify(rp, 'N_BULK_LAYERS')
            logger.info(
                f'Detected bulk repeat vector: {bulk_repeat.fmt_value}'
                )
        parameters.comment_out(rp, 'BULK_LIKE_BELOW')

    # create bulk slab:
    if sl.bulkslab is None:
        sl.make_bulk_slab(rp)
    bsl = sl.bulkslab

    # try identifying bulk repeat:
    if rp.BULK_REPEAT is None:
        try:
            rp.BULK_REPEAT = sl.identify_bulk_repeat(rp.SYMMETRY_EPS,
                                                     rp.SYMMETRY_EPS.z)
        except NoBulkRepeatError:
            pass
        else:
            bulk_repeat = parameters.modify(
                rp, 'BULK_REPEAT',
                comment='Automatically detected repeat vector'
                )
            logger.info('Detected bulk repeat vector: %s',
                        bulk_repeat.fmt_value)
            # update bulk slab vector
            sl.bulkslab.update_cartesian_from_fractional()
            sl.bulkslab.c_vector[:] = rp.BULK_REPEAT
            sl.bulkslab.collapse_cartesian_coordinates()
    if rp.BULK_REPEAT is None:
        # Failed to detect repeat vector, use fixed distance instead.
        # Assume that interlayer vector from bottom non-bulk to top
        # bulk layer is the same as between bulk units. Save
        # BULK_REPEAT value for later runs, in case atom above moves
        rp.BULK_REPEAT = sl.get_bulk_repeat(rp, only_z_distance=True)
        parameters.modify(
            rp, 'BULK_REPEAT',
            comment='Automatically detected spacing. Check POSCAR_bulk.'
            )
        logger.warning(
            'The BULK_REPEAT parameter was undefined, which may lead to '
            'unintended changes in the bulk unit cell during optimization if '
            'the lowest non-bulk atom moves.\n'
            '# Automatic detection of a bulk repeat vector failed, possibly '
            'because not enough bulk-like layers were found.\n'
            '# The BULK_REPEAT vector is assumed to be parallel to the POSCAR '
            'c vector. Check POSCAR_bulk and the BULK_REPEAT thickness '
            'written to the PARAMETERS file.'
            )
        rp.checklist.append('Check bulk repeat vector in PARAMETERS')
        rp.setHaltingLevel(2)

    if bsl.planegroup == "unknown":
        # find minimum in-plane unit cell for bulk:
        logger.info('Checking bulk unit cell...')
        try:
            sl.ensure_minimal_bulk_ab_cell(rp, warn_convention=True)
        except NonIntegerMatrixError as exc:
            logger.error(
                f'{exc}\n# User-defined SUPERLATTICE will be used instead.'
                )
            rp.setHaltingLevel(2)
        except parameters.errors.InconsistentParameterError as exc:
            # SUPERLATTICE does not match auto-detected one
            logger.warning(exc)
            rp.setHaltingLevel(2)

        if not rp.superlattice_defined:
            ws = writeWoodsNotation(rp.SUPERLATTICE)                   # TODO: replace writeWoodsNotation with gui functions
            superlattice = rp.SUPERLATTICE.astype(int)
            if ws:
                info = f"= {ws}"
            else:
                info = "M = {} {}, {} {}".format(*superlattice.ravel())
            logger.info(f"Found SUPERLATTICE {info}")

        # bulk plane group detection:
        logger.info("Starting bulk symmetry search...")
        symmetry.findSymmetry(bsl, rp, bulk=True, output=False)
        bsl.revert_unit_cell()  # keep origin matched with main slab
        logger.info(f"Found bulk plane group: {bsl.foundplanegroup}")
        symmetry.findBulkSymmetry(bsl, rp)

        # write POSCAR_bulk
        bsl = copy.deepcopy(sl.bulkslab)
        bsl.sort_original()
        try:
            poscar.write(bsl, filename='POSCAR_bulk', comments='bulk')
        except Exception:
            logger.error("Exception occurred while writing POSCAR_bulk")
            raise

    # write POSCAR_bulk_appended
    n_cells = 1
    if bsl.n_sublayers <= len(bsl.elements)*2:
        # For bulk slabs with very few layers, add a few more
        # repetitions to help the user see better the bulk part
        n_cells += 1
        if bsl.n_sublayers <= len(bsl.elements):
            n_cells += 1
    try:
        poscar.write(sl.with_extra_bulk_units(rp, n_cells)[0],
                     filename='POSCAR_bulk_appended')
    except OSError:
        logger.warning('Exception occurred while writing POSCAR_bulk_appended')

    # Check for an ambiguous angle phi
    _check_and_warn_ambiguous_phi(sl, rp, angle_eps=0.1)

    # Check that layer cuts are not too close together
    _check_and_warn_layer_cuts(rp, sl)
    _log_auto_layer_cuts(rp, sl, user_auto_cuts=user_auto_cuts)

    # check whether PHASESHIFTS are present & consistent:
    newpsGen, newpsWrite = True, True
    # True: new phaseshifts need to be generated/written
    if os.path.isfile("PHASESHIFTS") or os.path.isfile("_PHASESHIFTS"):
        try:
            (rp.phaseshifts_firstline,
             rp.phaseshifts,
             newpsGen,
             newpsWrite) = phaseshifts.readPHASESHIFTS(sl, rp,
                                                       ignoreEnRange=subdomain)
        except Exception:
            logger.warning(
                "Found a PHASESHIFTS file but could not "
                "read it. A new PHASESHIFTS file will be generated."
                "The exception during read was: ", exc_info=True)
            rp.setHaltingLevel(1)
    if rp.TL_VERSION >= Version('1.7.1') and rp.V0_REAL != 'default':
        # check V0_REAL - may have to replace firstline
        if type(rp.V0_REAL) != list:
            logger.warning("Parameter V0_REAL currently does not support "
                           "values other than Rundgren-type potentials."
                           "Input for V0_REAL will be ignored.")
            rp.setHaltingLevel(2)
            newpsGen, newpsWrite = True, True
        else:
            llist = rp.phaseshifts_firstline.split()
            try:
                flist = [float(llist[i+1]) for i in range(4)]
            except (ValueError, IndexError):
                firstline_write = True
            else:
                firstline_write = any(abs(flist[i] - rp.V0_REAL[i]) >= 1e-2
                                      for i in range(4))
            if firstline_write:
                newpsWrite = True
                rp.phaseshifts_firstline = (
                    rp.phaseshifts_firstline[:4]
                    + "{:8.2f}{:8.2f}{:8.2f}{:8.2f}".format(*rp.V0_REAL)
                    + rp.phaseshifts_firstline[36:]
                    )
    if newpsGen:
        logger.info("Generating phaseshifts data... ")
        try:
            (rp.phaseshifts_firstline,
             rp.phaseshifts) = backends.run_backend(backend_roles.PHASESHIFTS,
                                                    sl, rp)
        except Exception:
            logger.error("Exception while calling phaseshiftgen: ")
            raise
        else:
            logger.debug("Finished generating phaseshift data")
    if newpsWrite:
        try:
            phaseshifts.writePHASESHIFTS(rp.phaseshifts_firstline,
                                         rp.phaseshifts)
        except Exception:
            logger.error("Exception during writePHASESHIFTS: ")
            raise
    rp.fileLoaded["PHASESHIFTS"] = True
    rp.updateDerivedParams()
    rp.manifest.add("PHASESHIFTS")
    try:
        phaseshifts.plot_phaseshifts(sl, rp)
    except Exception:
        logger.warning("Failed to plot phaseshifts", exc_info=rp.is_debug_mode)

    # Create directory compile_logs for logs from compilation
    make_compile_logs_dir(rp)

    if subdomain:
        # everything below is dealt with in init_domains for subdomains
        return

    logger.info("Generating BEAMLIST...")
    calc_and_write_beamlist(sl, rp, beamlist_name="BEAMLIST")

    try:
        rp.beamlist = iobeams.readBEAMLIST()
        rp.fileLoaded["BEAMLIST"] = True
    except Exception:
        logger.error("Error while reading required file BEAMLIST")
        raise

    try:
        experiment_symmetry.write(sl, rp)
    except (OSError, ValueError):
        # OSError: failed to write file. It's not that critical,
        # so we can probably go ahead. We logged the problem
        # already. If it is a more fundamental issue it will
        # pop up when we try to do more file-system operations.
        # ValueError: SUPERLATTICE not integer. Probably
        # we complain already somewhere else. Surely in
        # iobeams.writeIVBEAMS, likely already earlier
        # when we work on the slab.
        pass

    # if EXPBEAMS was loaded, it hasn't been checked yet - check now
    if rp.fileLoaded["EXPBEAMS"]:
        iobeams.checkEXPBEAMS(sl, rp)
    # write and sort IVBEAMS
    if not rp.fileLoaded["IVBEAMS"]:
        try:
            rp.ivbeams = iobeams.writeIVBEAMS(sl, rp)
            rp.ivbeams_sorted = False
            rp.fileLoaded["IVBEAMS"] = True
            rp.manifest.add("IVBEAMS")
        except Exception:
            logger.error("Error while writing IVBEAMS file based on "
                         "EXPBEAMS data.")
            raise
    if rp.fileLoaded["IVBEAMS"] and not rp.ivbeams_sorted:
        rp.ivbeams = iobeams.sortIVBEAMS(sl, rp)
        rp.ivbeams_sorted = True

    return


def init_domains(rp):
    """Runs an alternative initialization for the domain search. This will
    include running the 'normal' initialization for each domain."""
    rp.try_loading_expbeams_file()
    rp.initTheoEnergies()  # may be initialized based on exp. beams
    if len(rp.DOMAINS) < 2:
        logger.error("A domain search was defined, but less than two domains "
                     "are defined. Execution will stop.")
        rp.setHaltingLevel(3)
        return
    # Make sure we always have unique work folders for all domains
    nr_unique_paths = len(set(p for p, _ in rp.DOMAINS.values()))
    must_use_auto_name = nr_unique_paths < len(rp.DOMAINS)
    for name, (path, user_given) in rp.DOMAINS.items():
        workdir = _make_domain_workdir(name,
                                       path,
                                       rp.paths.home,
                                       must_use_auto_name)
        domain = DomainParameters(workdir, name)
        # Results are copied back to a folder of the same name in home
        results_dir = (rp.paths.home / workdir.name if rp.paths.home
                       else None)
        domain.collect_input_files(path, results_dir)
        mod_path = Path(domain.workdir.name)
        mod_value = parameters.modify(rp, 'DOMAIN', f'./{mod_path}',
                                      original=user_given)
        rp.DOMAINS[name] = (mod_path, mod_value.to_assignment())
        with execute_in_dir(domain.workdir):
            try:  # Initialize for that domain
                _run_initialization_for_domain(domain, rp)
            except Exception:
                logger.error(f'Error while initializing {domain}')
                raise
    if len(rp.domainParams) < len(rp.DOMAINS):
        raise RuntimeError("Failed to read domain parameters")
    # check whether bulk unit cells match
    logger.info("Starting domain consistency check...")
    bulkuc0 = rp.domainParams[0].slab.bulkslab.ab_cell.T
    eps = 1e-4
    for dp in rp.domainParams[1:]:
        bulkuc = dp.slab.bulkslab.ab_cell.T
        if np.all(abs(bulkuc-bulkuc0) < eps):
            continue
        # if the unit cells don't match right away, try if rotation matches
        if (all(abs(np.linalg.norm(bulkuc0[i]) - np.linalg.norm(bulkuc[i]))
                < eps for i in range(0, 2))
                and abs(angle(*bulkuc) - angle(*bulkuc0)) < eps):
            logger.info(f"Bulk unit cells of {rp.domainParams[0]} "
                        f"and {dp} are mismatched, but can be "
                        f"matched by rotating {dp}.")
            ang = angle(bulkuc[0], bulkuc0[0])
            dp.slab.apply_matrix_transformation(rotation_matrix(ang, dim=3))    # TODO: this changes the coordinate frame. We need to modify BEAM_INCIDENCE! Issue #69, PR #73
        else:
            logger.error(f'Bulk unit cells of {rp.domainParams[0]} '
                         f'and {dp} are mismatched, and cannot be '
                         'matched by rotation. Domain search cannot '
                         'proceed. Execution will stop.')
            rp.setHaltingLevel(3)
            return
    logger.debug("Domain bulk unit cells are compatible.")
    uc0 = rp.domainParams[0].slab.ab_cell.T
    largestDomain = rp.domainParams[0]
    allMatched = all(np.all(abs(dp.slab.ab_cell.T - uc0) < 1e-4)
                     for dp in rp.domainParams[1:])
    supercellRequired = []
    if allMatched:
        logger.debug("Domain surface unit cells are matched.")
    else:
        maxArea = abs(np.linalg.det(uc0))
        for dp in rp.domainParams[1:]:
            uc = dp.slab.ab_cell.T
            if abs(np.linalg.det(uc)) > maxArea:
                maxArea = abs(np.linalg.det(uc))
                largestDomain = dp
        uc0 = largestDomain.slab.ab_cell.T
        for dp in [p for p in rp.domainParams if p != largestDomain]:
            uc = dp.slab.ab_cell.T
            if not np.all(abs(uc-uc0) < 1e-4):
                dp.refcalc_required = True
                trans = np.dot(uc0, np.linalg.inv(uc))
                if np.any(abs(trans - np.round(trans)) > 1e-4):
                    logger.error(
                        f'Surface unit cell of {dp} cannot be transformed '
                        f'to the largest surface unit cell ({largestDomain}) '
                        'by an integer transformation. Execution will stop. '
                        'Please supply all domain structures as matching '
                        'supercells.'
                        )
                    rp.setHaltingLevel(3)
                    return
                else:
                    supercellRequired.append(dp)
                    oldslab = dp.slab
                    dp.slab = dp.slab.make_supercell(np.round(trans))
                    dp.rpars.SUPERLATTICE = (
                        largestDomain.rpars.SUPERLATTICE.copy()
                        )
                    dp.slab.symbaseslab = oldslab
                    dp.rpars.SYMMETRY_CELL_TRANSFORM = trans
                    with execute_in_dir(dp.workdir):
                        parameters.modify(dp.rpars, 'SYMMETRY_CELL_TRANSFORM')
        logger.info("Domain surface unit cells are mismatched, but can be "
                    "matched by integer transformations.")
    # store some information about the supercell in rp:
    rp.pseudoSlab = Slab()
    rp.pseudoSlab.ucell = largestDomain.slab.ucell.copy()
    rp.pseudoSlab.bulkslab = BulkSlab()
    rp.pseudoSlab.bulkslab.ucell = largestDomain.slab.bulkslab.ucell.copy()
    rp.SUPERLATTICE = largestDomain.rpars.SUPERLATTICE.copy()
    # run beamgen for the whole system
    logger.info("Generating BEAMLIST...")                                       # TODO: this bit is largely repeated in the end of initialization
    calc_and_write_beamlist(copy.deepcopy(largestDomain.slab),
                            rp,
                            domains=True,
                            beamlist_name='BEAMLIST')
    try:
        rp.beamlist = iobeams.readBEAMLIST()
        rp.fileLoaded["BEAMLIST"] = True
    except Exception:
        logger.error("Error while reading required file BEAMLIST")
        raise
    # Each domain needs the BEAMLIST also if it does not require a
    # new reference calculation, as it may be requested explicitly
    for dp in rp.domainParams:
        shutil.copy2('BEAMLIST', dp.workdir)
        dp.rpars.fileLoaded['BEAMLIST'] = True
    # if EXPBEAMS was loaded, it hasn't been checked yet - check now
    if rp.fileLoaded["EXPBEAMS"]:
        iobeams.checkEXPBEAMS(None, rp, domains=True)
    # write and sort IVBEAMS
    if not rp.fileLoaded["IVBEAMS"]:
        try:
            rp.ivbeams = iobeams.writeIVBEAMS(None, rp, domains=True)
            rp.ivbeams_sorted = False
            rp.fileLoaded["IVBEAMS"] = True
            rp.manifest.add("IVBEAMS")
        except Exception:
            logger.error("Error while writing IVBEAMS file based on "
                         "EXPBEAMS data.")
            raise
    if not rp.ivbeams_sorted:
        rp.ivbeams = iobeams.sortIVBEAMS(None, rp)
        rp.ivbeams_sorted = True
    for dp in rp.domainParams:
        # inherit the beamlist and sort IVBEAMS if present
        dp.rpars.inherit_from(rp, 'beamlist')
        if dp.rpars.fileLoaded['IVBEAMS']:
            dp.rpars.ivbeams = iobeams.sortIVBEAMS(dp.slab, dp.rpars)
            dp.rpars.ivbeams_sorted = True

    rp.updateDerivedParams()  # Also sets LMAX
    _set_lmax_from_domains(rp)
    inconsistent_params_by_domain = {
        # Also updates domain.refcalc_required
        domain: _check_domain_consistent(domain, rp)
        for domain in rp.domainParams
        }

    rr = [dp for dp in rp.domainParams if dp.refcalc_required]
    if rr:
        logger.info("The following domains require new reference "
                    f"calculations: {', '.join(d.name for d in rr)}")
        _inherit_from_main(rr, rp, inconsistent_params_by_domain)

    # repeat initialization for all slabs that require a supercell
    for dp in supercellRequired:
        logger.info(f'Re-running initialization with supercell slab for {dp}')
        dp.slab.clear_symmetry_and_ucell_history()
        dp.rpars.SYMMETRY_FIND_ORI = True
        with execute_in_dir(dp.workdir):
            try:
                initialization(dp.slab, dp.rpars, subdomain=True)
            except Exception:
                logger.error(f'Error while re-initializing {dp}')
                raise

    sections_that_run_refcalc = {1, 4}
    sections_that_need_refcalc = {2, 3, 5}

    # Also domains that are consistent with the main PARAMETERS
    # (e.g., their Tensors cover a wider energy range) must run with
    # the main values: deltas and search are compared with the main
    # BEAMLIST, and any later reference calculation (an explicit 1,
    # or a 4 after a search) uses the main values too.
    consistent = [d for d in rp.domainParams if not d.refcalc_required]
    _inherit_from_main(consistent, rp, inconsistent_params_by_domain)

    # Check if a refcalc was explicitly requested, or one is required
    # but it is missing. A domain segment (4) is resolved later, when
    # section_loop reaches it.
    for section in rp.RUN:
        if section == 1:
            for domain in rp.domainParams:
                domain.refcalc_required = True
        if section in sections_that_run_refcalc:
            # A refcalc will be executed if needed, before other
            # segments that may require it. No need to check further.
            break
        if section in sections_that_need_refcalc and rr:
            logger.error(
                'Some domains require new reference calculations before '
                'a domain search can be executed. Please either manually '
                'execute appropriate reference calculations, or set RUN = 4'
                )
            rp.setHaltingLevel(3)
            return


def make_compile_logs_dir(rpars):
    """Create compile_logs directory where compilation logs are saved."""
    directory = rpars.paths.compile_logs
    try:
        directory.mkdir(exist_ok=True)
    except OSError:
        logger.warning(f'Could not create directory {directory}')
        rpars.setHaltingLevel(1)


def warn_if_slab_has_atoms_in_multiple_c_cells(slab, rpars, domain=None):
    """Log a WARNING if slab's atoms do not all belong to the same cell.

    It only makes sense to use this function right after `slab` has
    been loaded (e.g., via poscar.read or .from_ase) and before any
    of the c-collapsing functions are called. These include:
        .collapse_cartesian_coordinates
        .collapse_fractional_coordinates
        .full_update

    Parameters
    ----------
    slab : SurfaceSlab
        The slab to be checked.
    rpars : Rparams
        The current PARAMETERS object. Used for logging purposes only.
    domain : DomainParameters, optional
        The structural domain to which `slab` belongs. Used only for
        logging purposes. Default is None.

    Returns
    -------
    None.
    """
    _msg = 'POSCAR file ' + f'of {domain} ' if domain else ''
    _msg += ('has some atoms outside the base unit cell along the third unit '
             'vector (i.e., they have fractional c coordinates smaller/larger '
             'than 0/1). These atoms will be back-folded into the base unit '
             'cell assuming periodicity along c. This will impact layer '
             'creation and may modify the thickness of the vacuum gap '
             'detected. Check POSCAR to ensure correct layer assignment.')
    if slab.has_atoms_in_multiple_c_cells():
        logger.warning(_msg)
        rpars.setHaltingLevel(1)


def _check_and_warn_ambiguous_phi(sl, rp, angle_eps=0.1):
    """Check if phi is ambiguous and warn if so."""
    angle_between_first_uc_vec_and_x = sl.angle_between_ucell_and_coord_sys
    theta, phi = rp.BEAM_INCIDENCE
    if angle_between_first_uc_vec_and_x > angle_eps and theta > angle_eps:
        logger.info(
            f'Detected non-zero angle theta ({theta:.2f})° and '
            f"an angle of {angle_between_first_uc_vec_and_x:.2f}° "
            "between the first unit cell vector and the x direction of "
            "the coordinate system in the POSCAR file.\n"
            "Make sure the angle phi is interpreted correctly: "
            f'Phi is {phi:.2f}° from x, which is '
            f'{(phi + angle_between_first_uc_vec_and_x):.2f}° from a.\n'
            "See the ViPErLEED documentation for the parameter BEAM_INCIDENCE "
            "for details."
            )


def _check_and_warn_layer_cuts(rpars, slab):
    """Check if layer cuts are too close together and warn if so."""
    min_spacing = slab.smallest_interlayer_gap
    if min_spacing < 1.0:
        logger.warning(
            f"Layer cuts are very close together. The minimum spacing "
            f"between layers is {min_spacing:.2f} Å. This may lead to "
            "convergence issues in the reference calculation. Check the "
            "LAYERS_CUTS parameter in the PARAMETERS file."
            )


def _log_auto_layer_cuts(rpars, slab, user_auto_cuts):
    """Log the layer-cut positions if any was detected automatically.

    All the cuts are logged, both those given explicitly as fractions
    of c and those detected automatically (dz/dc LAYER_CUTS), at the
    positions used to create the layers of `slab`. Nothing is logged
    if all LAYER_CUTS were given explicitly by the user.

    Parameters
    ----------
    rpars : Rparams
        The PARAMETERS. Its LAYER_CUTS attribute holds the cuts
        used in this run. They may no longer contain the dz/dc
        cuts of the user, e.g., when the bulk was detected from
        BULK_LIKE_BELOW.
    slab : Slab
        The slab whose layers are created from `rpars`.
    user_auto_cuts : bool
        Whether the LAYER_CUTS given by the user contain cuts to
        be detected automatically. Nothing is logged otherwise.
    """
    if not user_auto_cuts:
        return
    cuts = slab.get_layer_cut_positions(rpars)
    cuts_str = ' '.join(f'{cut:.4f}' for cut in cuts)
    logger.info('Layer cuts (fractions of c), including automatically '
                f'detected ones: {cuts_str}')


def _check_domain_backends(domain, main_rpars):
    """Make sure that the backends selected for `domain` can be used.

    Only the backends of roles that run separately for each domain
    (e.g., phase shifts) can differ from those of the main PARAMETERS.
    Others are reset to those of the main PARAMETERS, with a warning.
    The log messages of an external backend selected only for
    `domain` are shown like those of viperleed.calc.

    Parameters
    ----------
    domain : DomainParameters
        The domain whose backends should be checked. Its .rpars
        must already be interpreted.
    main_rpars : Rparams
        The PARAMETERS of the **main** calculation.

    Raises
    ------
    BackendError
        If a backend selected only for `domain` cannot be used.
    """
    selected = domain.rpars.BACKEND
    for role, name in selected.items():
        main_name = main_rpars.BACKEND[role]
        if name == main_name:
            continue
        if role in backend_roles.PER_DOMAIN_ROLES:
            backends.attach_plugin_loggers(domain.rpars, (role,))
            backends.check_backends(domain.rpars, (role,))
            logger.info(f'Using {role} backend {name} for {domain}.')
            continue
        logger.warning(
            f'BACKEND {role} = {name} in the PARAMETERS of {domain} is '
            f'ignored: the {role} backend of the main PARAMETERS '
            f'({main_name}) is used for all domains.'
            )
        domain.rpars.setHaltingLevel(1)
        selected[role] = main_name


def _check_domain_consistent(domain, main_rpars):
    """Return PARAMETERS for domain that are inconsistent with main ones.

    Parameters
    ----------
    domain : DomainParameters
        The domain to be checked for consistency.
    main_rpars : Rparams
        The PARAMETERS of the **main** calculation.

    Returns
    -------
    inconsistent_params : list of str
        Names of PARAMETERS that are found to be inconsistent with
        those given in the main directory. If any is inconsistent,
        `domain.refcalc_required` is set to True.
        `inconsistent_params` is empty if `domain` was already
        identified as .refcalc_required before this call. This
        typically means that there were no/incomplete Tensors
        or that `domain` needs to be recalculated as a supercell.

    Notes
    -----
    The following is checked for consistency:
        - THEO_ENERGIES: needs to be a sub-grid of the main one
        - BEAM_INCIDENCE: equal
        - LMAX, only for TL_VERSION <= 1.6.0: same maximum value
        - IVBEAMS file: present and identical
        - Beams in the Tensors: same as the main ones, in the same
          order. The delta-amplitudes calculation identifies the
          beams in the Tensor files only by their position, and
          identical IVBEAMS do not guarantee an identical BEAMLIST.

    .. versionchanged:: 0.16.0
        THEO_ENERGIES, BEAM_INCIDENCE and LMAX are those of the
        PARAMETERS in the Tensors of `domain` (domain.tensors_dir),
        i.e., those the Tensors were calculated with, rather than
        those in domain.rpars. Values that this file does not give
        are taken from domain.rpars. If the file cannot be read, a
        new reference calculation is required.
        The order of the beams in the Tensors is checked too.
    """
    inconsistent_params = []
    if domain.refcalc_required:  # No/incomplete tensors or supercell
        return inconsistent_params
    cmessage = f'Reference calculation required for {domain}: '
    tensors_rpars = _read_tensors_parameters(domain)
    if tensors_rpars is None:
        domain.refcalc_required = True
        return inconsistent_params
    # check energies
    if not tensors_rpars.THEO_ENERGIES.contains(main_rpars.THEO_ENERGIES):
        logger.info(f'{cmessage}Energy range is mismatched.')
        domain.refcalc_required = True
        inconsistent_params.append('THEO_ENERGIES')
    # check LMAX - should be obsolete since TensErLEED version 1.6
    # The LMAX of the Tensors is derived from their PHASESHIFTS when
    # not given: use the value derived for the domain in that case
    tensors_lmax = (tensors_rpars.LMAX.max
                    if _LMAX in tensors_rpars.readParams
                    else domain.rpars.LMAX.max)
    if (main_rpars.TL_VERSION <= Version('1.6.0')
            and main_rpars.LMAX.max != tensors_lmax):
        logger.info(f'{cmessage}LMAX is mismatched.')
        domain.refcalc_required = True
        inconsistent_params.append('LMAX')
    # check beam incidence
    if tensors_rpars.BEAM_INCIDENCE != main_rpars.BEAM_INCIDENCE:
        logger.info(f'{cmessage}BEAM_INCIDENCE is mismatched.')
        domain.refcalc_required = True
        inconsistent_params.append('BEAM_INCIDENCE')
    # check IVBEAMS
    if not domain.rpars.fileLoaded['IVBEAMS']:
        logger.info(f'{cmessage}No IVBEAMS file loaded')
        domain.refcalc_required = True
        return inconsistent_params
    if not _are_same_beams(domain.rpars.ivbeams, main_rpars.ivbeams):
        logger.info(f'{cmessage}IVBEAMS file mismatched with supercell.')
        domain.refcalc_required = True
        return inconsistent_params
    # The order in the IVBEAMS file says nothing about the one in the
    # Tensors, as IVBEAMS are sorted when read
    tensors_beams = _read_tensors_beams(domain)
    if tensors_beams is None:
        domain.refcalc_required = True
    elif not _are_same_beams(tensors_beams, main_rpars.ivbeams,
                             eps=_TENSORS_BEAMS_EPS):
        logger.info(f'{cmessage}Beams in {DEFAULT_TENSORS} are mismatched '
                    'or in a different order.')
        domain.refcalc_required = True
    return inconsistent_params


def _are_same_beams(beams, other_beams, eps=1e-4):
    """Return whether beams are the same within eps, in the same order."""
    return (
        len(beams) == len(other_beams)
        and all(beam.isEqual(other, eps=eps)
                for beam, other in zip(beams, other_beams))
        )


def _read_tensors_beams(domain):
    """Return the beams in the Tensors of `domain`, in their order.

    Parameters
    ----------
    domain : DomainParameters
        The domain whose Tensors' beams should be read from
        domain.tensors_dir.

    Returns
    -------
    beams : list of Beam or None
        The beams read from the output of the reference calculation
        that produced the Tensors. None if there is no such file or
        it cannot be read, in which case a warning is logged.
    """
    fd_file = domain.tensors_dir / 'refcalc-fd.out'
    if not fd_file.is_file():  # readFdOut would log an error
        logger.warning(f'Found no {fd_file} for {domain}. A new '
                       'reference calculation is required.')
        return None
    try:
        beams, _ = iorefcalc.readFdOut(str(fd_file), ampfile=None)
    # readFdOut raises a bare Exception for some malformed files
    # pylint: disable-next=broad-exception-caught
    except Exception as exc:  # noqa: BLE001
        logger.warning(f'Could not read {fd_file} for {domain} '
                       f'({type(exc).__name__}: {exc}). A new reference '
                       'calculation is required.')
        return None
    return beams


def _read_tensors_parameters(domain):
    """Return the PARAMETERS that the Tensors of `domain` used.

    Only the parameters compared in _check_domain_consistent
    (_TENSORS_CHECKED_PARAMS) are interpreted.

    Parameters
    ----------
    domain : DomainParameters
        The domain whose Tensors' PARAMETERS should be read from
        domain.tensors_dir.

    Returns
    -------
    tensors_rpars : Rparams or None
        The PARAMETERS read from the Tensors. None if there is no
        such file or it cannot be read, in which case a warning
        is logged.
    """
    tensors_dir = domain.tensors_dir
    if tensors_dir is None:
        logger.warning(f'Found no {DEFAULT_TENSORS} folder for {domain}. '
                       'A new reference calculation is required.')
        return None
    params_file = tensors_dir / 'PARAMETERS'
    if not params_file.is_file():  # parameters.read would log an error
        logger.warning(f'Found no {params_file} for {domain}. A new '
                       'reference calculation is required.')
        return None
    try:
        return _read_parameters_checked_for_domain(params_file, domain.rpars)
    except (OSError, ValueError, parameters.errors.ParameterError) as exc:
        logger.warning(f'Could not read {params_file} for {domain} '
                       f'({type(exc).__name__}: {exc}). A new reference '
                       'calculation is required.')
    return None


def _read_parameters_checked_for_domain(params_file, domain_rpars):
    """Return an Rparams with the checked parameters in `params_file`.

    Only _TENSORS_CHECKED_PARAMS are interpreted. Other parameters
    are ignored, so that they need no slab.
    THEO_ENERGIES values that `params_file` does not give are
    taken from `domain_rpars`, i.e., those derived for the domain.

    Raises
    ------
    OSError
        If `params_file` cannot be read.
    ParameterError
        If one of the parameters is not recognized, or one of the
        parameters interpreted has an invalid value.
    ValueError
        If the THEO_ENERGIES completed from `domain_rpars` are
        inconsistent.
    """
    rpars = parameters.read(params_file)
    for param in set(rpars.readParams) - _TENSORS_CHECKED_PARAMS:
        del rpars.readParams[param]
    parameters.interpret(rpars, silent=True)
    # Tensors made without THEO_ENERGIES in PARAMETERS (e.g., with
    # energies from EXPBEAMS) do not store all the values used
    rpars.THEO_ENERGIES.set_undefined_values(*domain_rpars.THEO_ENERGIES)
    return rpars


def _check_run_wide_params_consistent(domain, main_rpars):
    """Complain if domain and main PARAMETERS differ in run-wide ones.

    Experiment-wide parameters (those in ParameterInterpreter.
    domains_experiment_wide_params) are inherited by the domains
    from the main PARAMETERS: a domain may give the same value,
    but not a different one. ATTENUATION_EPS is used in both: the
    main value sets the energy cutoff of the BEAMLIST, the domain
    value that of its reference calculation. Should a user give one
    of these in both files, the values must agree, otherwise it is
    unclear which one is meant. Per-domain parameters are not
    checked: the value of the domain wins.

    Parameters
    ----------
    domain : DomainParameters
        The domain whose (already interpreted) PARAMETERS should be
        checked.
    main_rpars : Rparams
        The PARAMETERS of the **main** calculation.

    Raises
    ------
    ParameterConflictError
        If any of these parameters is given in both the main and
        the domain PARAMETERS with different values.
    """
    must_agree = (
        parameters.ParameterInterpreter.domains_experiment_wide_params
        | {'ATTENUATION_EPS'}
        )
    for param in sorted(must_agree):
        if (param not in main_rpars.readParams
                or param not in domain.rpars.readParams):
            continue
        main_value = getattr(main_rpars, param)
        domain_value = getattr(domain.rpars, param)
        if _same_interpreted_value(main_value, domain_value):
            continue
        raise parameters.errors.ParameterConflictError(
            param,
            message=(f'{param} is given in the main PARAMETERS file of '
                     f'a DOMAIN calculation and in the one of {domain} '
                     f'with different values ({main_value!r} and '
                     f'{domain_value!r}). Give the same value in both '
                     'files, or remove it from the main one.'),
            )


def _same_interpreted_value(first, second):
    """Return whether two interpreted PARAMETERS values are the same.

    Strings (e.g., a V0_REAL formula) that differ only in white
    space are considered equal.
    """
    if isinstance(first, str) and isinstance(second, str):
        return ''.join(first.split()) == ''.join(second.split())
    return first == second


def _check_slab_duplicates_and_vacuum(slab, rpars):
    """Complain if slab has duplicate atoms or an inadequate vacuum gap."""
    # Make sure that there are no duplicate atoms
    slab.check_atom_collisions(rpars.SYMMETRY_EPS)

    # Make sure that there's enough vacuum. Stop in complex situations
    try:
        slab.check_vacuum_gap()
    except VacuumError as exc:
        exc.fixed_slab.sort_original()  # Rather than by z
        poscar.write(exc.fixed_slab, 'POSCAR_vacuum_corrected')
        exc_type = type(exc)
        _msg = exc.message
        _msg += (
            '. This may cause problems with layer assignment! You can '
            f'find a POSCAR_vacuum_corrected file in {DEFAULT_SUPP} with '
            )
        _msg += ('the correct position of vacuum. '
                 if exc_type is WrongVacuumPositionError
                 else 'a large enough vacuum gap. ')
        _msg += (
            'If you intend to use it for a new run, be careful to edit any '
            'PARAMETERS expressed as fractions of the c unit vector (e.g., '
            'LAYERS_CUTS, BULK_LIKE_BELOW, BULK_REPEAT, ...)'
            )
        # Notice the straight type check rather than isinstance, as
        # NoVacuumError is a subclass of NotEnoughVacuumError, which
        # is, instead, the acceptable case in which we warn below
        if exc_type in (NoVacuumError, WrongVacuumPositionError):
            raise exc_type(_msg, exc.fixed_slab) from None
        rpars.setHaltingLevel(1)
        logger.warning(_msg)
    if not slab.layers:
        # May have been cleared by shifting slab away from c==0
        slab.create_layers(rpars)


def _inherit_from_main(domains, main_rpars, inconsistent_params_by_domain):
    """Clone PARAMETERS and files from `main_rpars` to `domains`.

    Parameters
    ----------
    domains : Sequence of DomainParameters
        The domains that need to inherit PARAMETERS values and files
        from those of the main directory. Typically these are the
        domains for which a new reference calculation is needed.
    main_rpars : Rparams
        The PARAMETERS of the **main** directory.
    inconsistent_params_by_domain : dict
        Keys are DomainParameters, values are sequences of names
        of the PARAMETERS values that need to be overwritten in
        each domain's PARAMETERS file.

    Notes
    -----
    The following file is copied from the current directory into
    each domain.workdir:
        IVBEAMS
    The following PARAMETERS values are written to each domain if
    they were not given, they were inconsistent, or the inherited
    value differs from the one given (so that the PARAMETERS stored
    with the new Tensors match the reference calculation):
        THEO_ENERGIES
        BEAM_INCIDENCE
        LMAX (only for TL_VERSION <= 1.6.0)
    """
    inherited_params = {
        # attr to inherit: what to write
        'THEO_ENERGIES': 'THEO_ENERGIES',
        'BEAM_INCIDENCE': 'BEAM_INCIDENCE',
        'N_CORES': None,  # Don't write: determined at runtime
        }
    inherited = (
        *inherited_params,
        'ivbeams', 'ivbeams_sorted',
        )
    # The order is that in which lines are written to PARAMETERS
    params_to_write = list(dict.fromkeys(
        p for p in inherited_params.values() if p
        ))
    if main_rpars.TL_VERSION <= Version('1.6.0'):
        params_to_write.append('LMAX')
    for domain in domains:
        given_values = {attr: copy.deepcopy(getattr(domain.rpars, attr))
                        for attr, param in inherited_params.items()
                        if param}
        domain.rpars.inherit_from(main_rpars, *inherited, override=True)
        changed_params = {
            inherited_params[attr]
            for attr, given in given_values.items()
            if getattr(domain.rpars, attr) != given
            }
        if main_rpars.TL_VERSION <= Version('1.6.0'):
            domain.rpars.LMAX.max = main_rpars.LMAX.max
        # Copy over the IVBEAMS from the main work, otherwise
        # follow-up runs will again require a refcalc
        shutil.copy2('IVBEAMS', domain.workdir)
        domain.rpars.fileLoaded['IVBEAMS'] = True
        # Edit the PARAMETERS file of this domain
        # for inconsistent or missing PARAMETERS.
        with execute_in_dir(domain.workdir):
            write_this_domain = (
                p for p in params_to_write
                # Don't overwrite user-given parameters
                # as long as they're consistent and unchanged
                if p not in domain.rpars.readParams
                or p in inconsistent_params_by_domain[domain]
                or p in changed_params
                )
            for param_to_write in write_this_domain:
                parameters.modify(domain.rpars, param_to_write)


def _make_domain_workdir(name, src, calc_started_at, must_use_auto_name):
    """Create a work directory (as a subfolder of CWD) for a domain.

    The work directory is named 'Domain_<name>', unless
    `must_use_auto_name` is False and the inputs for this
    domain come from a direct subfolder of the path at
    which viperleed.calc was originally started.

    Parameters
    ----------
    name : str
        The user-given (or auto-generated) name of the domain for which
        the work folder should be created. Typically the left-side flag
        in a DOMAIN assignment.
    src : Path
        The path from where the domain input files should be collected.
    calc_started_at : Path or None
        The path in which viperleed.calc was started.
    must_use_auto_name : bool
        Whether 'Domain_<name>' should be used irrespective of the
        value of `src`. This is used to ensure that there always
        is one unique path for each domain.

    Returns
    -------
    workdir : Path
        Absolute path to the work directory that was created.
    """
    should_use_src = (
       not must_use_auto_name
       and calc_started_at is not None
       and src.is_dir()
       and src.parent == calc_started_at
       )
    workdir = Path(src.name if should_use_src
                   else f'{DEFAULT_DOMAIN_FOLDER_PREFIX}{name}')
    try:
        workdir.mkdir()
    except FileExistsError:
        logger.warning(f'Folder {workdir} already exists. '
                       'Contents may get overwritten.')
    return workdir.resolve()


def _inherit_run_wide_params(rpars, main_rpars):
    """Copy run-wide parameters given in the main PARAMETERS to rpars.

    Only parameters in ParameterInterpreter.domains_run_wide_params
    that the main PARAMETERS gives are copied (the main value of
    the others may be derived rather than user-given), and only
    those that `rpars` does not give itself. Call before interpreting
    the PARAMETERS of the domain, so that, e.g., a V0_REAL copied
    from the main file is not replaced, while a 'default' one is still
    resolved from the PHASESHIFTS of the domain.

    Parameters
    ----------
    rpars : Rparams
        The PARAMETERS of a domain, just read from file.
    main_rpars : Rparams
        The PARAMETERS of the **main** calculation.

    Returns
    -------
    inherited : tuple of str
        Names of the parameters that were copied, sorted.
    """
    run_wide = parameters.ParameterInterpreter.domains_run_wide_params
    inherited = tuple(sorted(
        param for param in run_wide
        if param in main_rpars.readParams and param not in rpars.readParams
        ))
    rpars.inherit_from(main_rpars, *inherited)
    return inherited


def _read_inputs_for_domain(domain, main_rpars):
    """Read input files for a single domain.

    Parameters
    ----------
    domain : DomainParameters
        The parameters for this domain. At the end of this call,
        domain.rpars and domain.slab are updated to contain the
        Rparams and Slab objects read (and updated) from file.
        domain.rpars is also up to date with respect to other
        input files loaded.
    main_rpars : Rparams
        The run parameters of the **main** viperleed.calc run.

    Raises
    ------
    ParameterConflictError
        If parameters in the PARAMETERS file of `domain` conflict
        with each other (the message names `domain`), or with those
        in the main PARAMETERS file.
    Exception
        If reading VIBROCC or an existing IVBEAMS fails.
    """
    # NB: this PARAMETERS is the one in the domain source folder,
    # if there is one, else the copy stored in the Tensors (see
    # DomainParameters.collect_input_files). The consistency check
    # reads the copy in the Tensors (domain.tensors_dir) instead.
    domain.rpars = rpars = parameters.read()
    run_wide_inherited = _inherit_run_wide_params(rpars, main_rpars)

    # Inherit some values from the main PARAMETERS:
    # For some of these, keep user-given ones if they were:
    inherited = (
        'paths',
        'timestamp',
        'ZIP_COMPRESSION_LEVEL',
        )
    rpars.inherit_from(main_rpars, *inherited)
    # It is crucial that some others are identical:
    inherit_and_override = (
        'BACKEND',  # The domain's PARAMETERS may change some roles
        'backend_settings',  # The domain's PARAMETERS may change values
        'TL_VERSION',
        )
    rpars.inherit_from(main_rpars, *inherit_and_override, override=True)

    # Store input files for each domain, BEFORE any edit
    preserve_original_inputs(rpars)

    domain.slab = slab = poscar.read()
    warn_if_slab_has_atoms_in_multiple_c_cells(slab, rpars, domain)

    silent = rpars.LOG_LEVEL > logging.DEBUG
    try:
        parameters.interpret(rpars, slab=slab, silent=silent)
    except parameters.errors.ParameterConflictError as exc:
        raise parameters.errors.ParameterConflictError(
            exc.parameter,
            message=f'In the PARAMETERS of {domain}: {exc.message}',
            ) from exc
    if 'MAX_TL_DISPLACEMENT' in rpars.readParams:
        logger.warning(
            f'MAX_TL_DISPLACEMENT is given in the PARAMETERS of {domain}. '
            'It is ignored: the value in the main PARAMETERS file applies '
            'to all domains.'
            )
    parameters.note_inherited(rpars, main_rpars, run_wide_inherited)
    _check_run_wide_params_consistent(domain, main_rpars)
    _check_domain_backends(domain, main_rpars)
    slab.full_update(rpars)
    rpars.fileLoaded['POSCAR'] = True
    rpars.updateDerivedParams()
    try:
        vibrocc.readVIBROCC(rpars, slab)
    except Exception:
        logger.error('Error while reading required file VIBROCC')
        raise
    rpars.fileLoaded['VIBROCC'] = True
    slab.full_update(rpars)
    try:
        rpars.ivbeams = iobeams.readIVBEAMS()
    except FileNotFoundError:
        pass
    except Exception:
        logger.error(f'Error while reading IVBEAMS for {domain}')
    else:
        rpars.ivbeams_sorted = False
        rpars.fileLoaded['IVBEAMS'] = True


def _run_initialization_for_domain(domain, main_rpars):
    """Execute initialization for a specific domain.

    Parameters
    ----------
    domain : DomainParameters
        The parameters for the domain to be initialized.
    main_rpars : Rparams
        The run parameters of the **main** viperleed.calc run.

    Raises
    ------
    Exception
        If reading input files or executing the initialization fail.
    """
    logger.info(f'Reading input files for {domain}')
    try:
        _read_inputs_for_domain(domain, main_rpars)
    except Exception:
        logger.error(f'Error loading input files for {domain}')
        raise

    logger.info(f'Running initialization for {domain}')
    try:
        initialization(domain.slab, domain.rpars, subdomain=True)
    except Exception:
        logger.error(f'Error running initialization for {domain}')
        raise

    main_rpars.domainParams.append(domain)


def _set_lmax_from_domains(main_rpars):
    """Use the largest LMAX of all domains if LMAX is not given.

    A single LMAX value given in the main PARAMETERS is kept: it is
    used at all energies, like in a single-domain calculation. The
    calculations of each domain use the LMAX of that domain. The main
    LMAX matters only for TL_VERSION <= 1.6.0, and then only via its
    maximum, which all domains must share. Its minimum is never used.

    Parameters
    ----------
    main_rpars : Rparams
        The PARAMETERS of the **main** calculation. Its .domainParams
        are used to determine the largest LMAX.
    """
    if main_rpars.LMAX:  # Given in the main PARAMETERS
        return
    main_rpars.LMAX.max = max(
        dp.rpars.LMAX.max for dp in main_rpars.domainParams
        )
