"""Module domain_params of viperleed.calc.classes.rparams.

Defines the DomainParameters class. Contains of information useful
when a calculation with multiple structural domains is carried out.
This module was originally (2019-06-13) part of the rparams.py module,
refactored by Michele Riva in Oct 2023.
"""

__authors__ = (
    'Florian Kraushofer (@fkraushofer)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2023-10-23'
__license__ = 'GPLv3+'

import logging
from pathlib import Path
import re
import shutil
from zipfile import BadZipFile

from viperleed.calc.constants import DEFAULT_DELTAS
from viperleed.calc.constants import DEFAULT_TENSORS
from viperleed.calc.constants import SKIP_IN_DOMAIN_MAIN
from viperleed.calc.files import iotensors
from viperleed.calc.lib import leedbase


_LOGGER = logging.getLogger(__name__)
_DOMAIN_INPUT_FILES = (
    'PARAMETERS',
    # Plus all those that should not be in the main directory
    *SKIP_IN_DOMAIN_MAIN,
    )


class DomainParameters:
    """Information about one structural domain.

    Attributes
    ----------
    keep_tensors : bool
        Whether the Tensors archive of this domain should be handed
        back to the user with the results, even if no reference
        calculation is run for it. Set when the domain inputs come
        from a Tensors archive, or from a folder other than the one
        that receives the results.
    """

    def __init__(self, workdir, name):
        """Initialize instance.

        Parameters
        ----------
        workdir : pathlike
            Path to the sub-directory of the main work directory
            where calculations for this domain are performed.
        name : str
            The name of this domain (e.g., the one defined by
            the user via the DOMAIN parameter).
        """
        self.workdir = Path(workdir).resolve()
        self.name = name
        self.slab = None
        self.rpars = None
        self.refcalc_required = False
        self.keep_tensors = False
        self._results_dir = None

    def __str__(self):
        """Return a string representation for this domain."""
        return f'domain {self.name}'

    def collect_input_files(self, src, results_dir=None):
        """Fetch input files from the source given by the user.

        Parameters
        ----------
        src : Path
            The folder or Tensors archive given by the user.
        results_dir : Path, optional
            The folder to which the results of this domain are handed
            back. When it differs from a source folder `src`, the
            Tensors used are handed back too, next to their Deltas.
            A warning is emitted if Tensors or Deltas in `results_dir`
            may be overwritten. Default is None, i.e., the results
            go back to a source folder.

            .. versionadded:: 0.15.0
        """
        _LOGGER.info(f'Fetching input files for {self}')
        self._results_dir = (Path(results_dir).resolve() if results_dir
                             else None)
        if not src.is_dir() and not src.is_file():
            return
        _collect = (self._collect_inputs_from_directory if src.is_dir()
                    else self._collect_inputs_from_tensor_file)
        try:
            _collect(src)
        except (OSError, BadZipFile) as exc:
            raise RuntimeError('Error getting domain input files') from exc

    def _collect_inputs_from_directory(self, src):
        """Fetch input files from a user-given source directory."""
        if (src / 'IVBEAMS').is_file():
            _LOGGER.info(f'Ignoring IVBEAMS in {src} for {self}: the '
                         'beams of the main calculation are used.')
        # Try first to pull the inputs from the most recent tensor file
        try:
            self._collect_inputs_from_most_recent_tensor(src)
        except (OSError, BadZipFile):
            pass
        else:
            self._overlay_inputs_from_directory(src)
            return

        # No usable tensors in src; fetch inputs from src directly
        self.refcalc_required = True
        _LOGGER.info(f'No previous {DEFAULT_TENSORS} found, '
                     'reference calculation is required.')
        may_auto_generate = {'PHASESHIFTS'}
        for file in _DOMAIN_INPUT_FILES:
            try:
                shutil.copy2(src / file, self.workdir)
            except FileNotFoundError:
                if file in may_auto_generate:
                    continue
                _LOGGER.error(f'Required file {file} for {self} '
                              f'not found in origin folder {src}')
                raise
            except OSError:
                if file in may_auto_generate:
                    continue
                _LOGGER.error(f'Error copying required file {file} for '
                              f'{self} from origin folder {src}')
                raise

    def _overlay_inputs_from_directory(self, src):
        """Prefer input files in the root of `src` over Tensors ones.

        The inputs unpacked from the most recent Tensors are replaced
        by those found directly in `src`, when present. Files that
        are missing in `src` keep their copy from the Tensors. IVBEAMS
        is never replaced: the copy in the Tensors describes the beams
        for which they were calculated, which is what is compared with
        the other domains.
        """
        from_root = [f for f in _DOMAIN_INPUT_FILES if (src / f).is_file()]
        for file in from_root:
            try:
                shutil.copy2(src / file, self.workdir)
            except OSError:
                _LOGGER.error(f'Error copying file {file} for {self} '
                              f'from origin folder {src}')
                raise
        if from_root:
            _LOGGER.info(f'Using input files from {src} for {self} rather '
                         f'than from {DEFAULT_TENSORS}: '
                         f'{", ".join(from_root)}')

    def _collect_inputs_from_most_recent_tensor(self, src):
        """Fetch the most recent tensor at `src` and copy its input files."""
        tensor_index = leedbase.getMaxTensorIndex(src)
        if not tensor_index:
            raise FileNotFoundError(f'No {DEFAULT_TENSORS} at {src}')
        # Unpack the most recent tensor at self.workdir
        try:
            iotensors.fetch_unpacked_tensor(tensor_index, base_dir=src,
                                            target_dir=self.workdir)
        except (OSError, BadZipFile) as exc:
            _LOGGER.warning(f'Error fetching {DEFAULT_TENSORS}: {exc}')
            raise
        # Finally, pull the input files there into the domain root
        tensor_dir = (
            self.workdir
            / f'{DEFAULT_TENSORS}/{DEFAULT_TENSORS}_{tensor_index:03d}'
            )
        try:
            self._collect_inputs_from_tensor_folder(tensor_dir)
        except FileNotFoundError as exc:
            file = Path(exc.filename).name
            _LOGGER.warning(f'Input file {file} is missing in '
                            f'{DEFAULT_TENSORS} directory. A new '
                            'reference calculation is required.')
            raise
        src_deltas_dir = src / DEFAULT_DELTAS
        if self._results_dir not in (None, src.resolve()):
            src_zip = (src / DEFAULT_TENSORS
                       / _archive_name(DEFAULT_TENSORS, tensor_index))
            src_deltas = src_deltas_dir / _archive_name(DEFAULT_DELTAS,
                                                        tensor_index)
            self._keep_tensors(tensor_dir, tensor_index, src_zip, src_deltas)
        self._copy_deltas(src_deltas_dir, tensor_index, tensor_index)

    def _collect_inputs_from_tensor_file(self, src_zip):
        """Fetch input files from a user-given tensor archive."""
        tensor_index = leedbase.getMaxTensorIndex(self.workdir)
        tensor_dir = (
            self.workdir
            / f'{DEFAULT_TENSORS}/{DEFAULT_TENSORS}_{tensor_index + 1:03d}'
            )
        try:
            iotensors.unpack_tensor_file(src_zip, tensor_dir)
        except (OSError, BadZipFile):
            _LOGGER.error(f'Failed to unpack {DEFAULT_TENSORS} '
                          f'for {self} from file {src_zip}')
            raise
        try:
            self._collect_inputs_from_tensor_folder(tensor_dir)
        except FileNotFoundError as exc:
            file = Path(exc.filename).name
            _LOGGER.error(f'Required file {file} for {self} not found '
                          f'in {DEFAULT_TENSORS} directory {tensor_dir}')
            raise
        # Deltas may sit next to the Tensors folder (same index)
        match = re.fullmatch(rf'{DEFAULT_TENSORS}_(\d+)', src_zip.stem)
        src_deltas_dir = src_zip.parent.parent / DEFAULT_DELTAS
        src_index = (int(match.group(1))
                     if src_zip.parent.name == DEFAULT_TENSORS and match
                     else None)
        src_deltas = (src_deltas_dir / _archive_name(DEFAULT_DELTAS, src_index)
                      if src_index is not None else None)
        # Keep the archive too, so that Tensors and Deltas stay together
        self._keep_tensors(tensor_dir, tensor_index + 1, src_zip, src_deltas)
        if src_index is not None:
            self._copy_deltas(src_deltas_dir, src_index, tensor_index + 1)

    def _keep_tensors(self, tensor_dir, work_index, src_zip, src_deltas):
        """Hand back the Tensors in `tensor_dir` with the results.

        Parameters
        ----------
        tensor_dir : Path
            The unpacked Tensors folder in self.workdir.
        work_index : int
            The index of `tensor_dir`.
        src_zip : Path
            The source Tensors archive. If it does not exist,
            an archive is made from `tensor_dir`.
        src_deltas : Path or None
            The source Deltas archive that belongs to `src_zip`.
        """
        sources = {f.resolve() for f in (src_zip, src_deltas) if f}
        self._warn_if_results_exist(work_index, sources)
        if src_zip.is_file():
            shutil.copy2(src_zip, tensor_dir.with_suffix('.zip'))
        else:  # Only the unpacked folder exists
            shutil.make_archive(str(tensor_dir), 'zip', root_dir=tensor_dir)
        self.keep_tensors = True

    def _warn_if_results_exist(self, index, sources):
        """Warn if Tensors or Deltas `index` exist in the results folder.

        Parameters
        ----------
        index : int
            The index of the Tensors and Deltas in self.workdir,
            which they keep in the results folder.
        sources : set of Path
            Resolved paths of the archives that are copied to the
            work folder. They are not reported.
        """
        if self._results_dir is None:
            return
        for folder in (DEFAULT_TENSORS, DEFAULT_DELTAS):
            existing = self._results_dir / folder / _archive_name(folder,
                                                                  index)
            if existing.is_file() and existing.resolve() not in sources:
                _LOGGER.warning(f'{existing} already exists. It may be '
                                f'overwritten with the results for {self}. '
                                'Move it elsewhere to keep it.')

    def _copy_deltas(self, src_deltas_dir, src_index, work_index):
        """Copy a Deltas archive to self.workdir/Deltas, if it exists.

        Parameters
        ----------
        src_deltas_dir : Path
            The folder with the Deltas archive to be copied.
        src_index : int
            The index of the Deltas archive to be copied.
        work_index : int
            The index of the Tensors in self.workdir that the archive
            belongs to. Used to name the copy.
        """
        delta_zip = src_deltas_dir / _archive_name(DEFAULT_DELTAS, src_index)
        if not delta_zip.is_file():
            _LOGGER.debug(f'No {DEFAULT_DELTAS} found at {delta_zip}')
            return
        target = (self.workdir / DEFAULT_DELTAS
                  / _archive_name(DEFAULT_DELTAS, work_index))
        try:
            target.parent.mkdir(exist_ok=True)
            shutil.copy2(delta_zip, target)
        except OSError as exc:
            _LOGGER.warning(f'Failed to copy {delta_zip} for {self}: {exc}. '
                            f'{DEFAULT_DELTAS} will be recalculated.')

    def _collect_inputs_from_tensor_folder(self, tensor_dir):
        """Fetch input files from an unpacked `tensor_dir`."""
        for file in (_DOMAIN_INPUT_FILES + ('IVBEAMS',)):
            source = tensor_dir / file
            try:
                shutil.copy2(source, self.workdir)
            except FileNotFoundError as exc:
                # Callers report exc.filename, but shutil does not
                # always set it (e.g., on Windows with Python 3.12+)
                if exc.filename is None:
                    exc.filename = str(source)
                raise


def _archive_name(folder, index):
    """Return the name of the Tensors or Deltas archive with `index`."""
    return f'{folder}_{index:03d}.zip'
