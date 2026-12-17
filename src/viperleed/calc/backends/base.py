"""Module base of viperleed.calc.backends.

Defines the base classes of the backends of viperleed.calc, one for
each role, i.e., for each step of a calculation that can be performed
by different implementations. These classes are part of the plugin
API: see the "Plugins" page of the documentation. The exceptions are
in module errors.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-08'
__license__ = 'GPLv3+'

from abc import ABC
from abc import abstractmethod
from contextlib import nullcontext

from viperleed.calc.backends import roles as backend_roles
from viperleed.calc.backends.errors import BackendError

__all__ = (
    'Backend',
    'DeltasBackend',
    'ErrorcalcBackend',
    'PhaseshiftsBackend',
    'RefcalcBackend',
    'SearchBackend',
    )


class Backend(ABC):
    """Base class of all the backends of viperleed.calc.

    Do not subclass Backend directly. Subclass instead the base class
    of the role your backend plays (e.g., SearchBackend), and register
    the subclass as an entry point with key 'calc.backend.<role>.<name>'
    in group 'viperleed.plugins'.

    Backends are instantiated without arguments every time they are
    used. Importing the module that defines a backend must be cheap:
    perform heavy imports in the methods. The types of the class
    attributes are checked when a subclass is defined.

    Attributes
    ----------
    aliases : tuple of str
        Alternative names that users may give in the BACKEND parameter
        to select this backend. Names and aliases are case-insensitive.
        Default is no alias.
    name : str
        The unique name of this backend. This is the default value
        that users give on the right-hand side of BACKEND to select
        it (i.e., BACKEND <role> = <name>), unless they use one of the
        aliases. It must be the same as the last part of the key of
        its entry point.
    out_files : tuple of str
        Glob patterns, relative to the work directory, of the files
        and directories produced by this backend that should be stored
        in the OUT folder at the end of a calculation. Default is none.
    supp_files : tuple of str
        Glob patterns, relative to the work directory, of the files
        and directories produced by this backend that should be stored
        in the SUPP folder at the end of a calculation. Default is none.
    supports_domains : bool
        Whether this backend can be used in a calculation with multiple
        structural domains. If True, the run method receives the Rparams
        of the main calculation, whose .domainParams hold the Slab and
        Rparams of each domain. Default is False.
    """

    aliases = ()
    name = ''
    out_files = ()
    supp_files = ()
    supports_domains = False
    _bool_attributes = ('supports_domains',)
    _role = ''  # Set by the base class of each role
    _str_tuple_attributes = ('aliases', 'out_files', 'supp_files')

    def __init_subclass__(cls, **kwargs):
        """Check the class attributes of a new backend class.

        Parameters
        ----------
        **kwargs : object
            Passed on to the __init_subclass__ of the parent class.

        Raises
        ------
        TypeError
            If `cls` derives directly from Backend rather than from
            the base class of a role, or if any of its class attributes
            has the wrong type (e.g., a string rather than a tuple of
            strings for aliases).
        """
        super().__init_subclass__(**kwargs)
        if not cls._role:
            raise TypeError(
                f'Backend {cls.__name__} must derive from the base class of '
                'a role (e.g., SearchBackend), not from Backend directly.'
                )
        if not isinstance(cls.name, str):
            raise TypeError(f'{cls.__name__}.name must be a string, '
                            f'not {cls.name!r}.')
        for attr in cls._str_tuple_attributes:
            items = getattr(cls, attr)
            if (not isinstance(items, tuple)
                    or not all(isinstance(item, str) for item in items)):
                raise TypeError(f'{cls.__name__}.{attr} must be a tuple of '
                                f'strings, not {items!r}.')
        for attr in cls._bool_attributes:
            flag = getattr(cls, attr)
            if not isinstance(flag, bool):
                raise TypeError(f'{cls.__name__}.{attr} must be True or '
                                f'False, not {flag!r}.')

    @property
    def role(self):
        """Return the role this backend plays (e.g., 'search').

        The role is set by the base class of each role, and cannot
        be changed.
        """
        return self._role

    def check(self, rpars):
        """Raise if this backend cannot be used for a calculation.

        This method is called once for each backend that may be used,
        before the first section of a calculation runs. Override it to
        check, e.g., that the values of PARAMETERS are supported, or
        that the inputs required are available. The default
        implementation does nothing.

        Parameters
        ----------
        rpars : Rparams
            The parameters of the calculation.

        Raises
        ------
        BackendCheckError
            If this backend cannot be used. The message should explain
            why, and what users can do about it.
        """

    def numerical_library(self):
        """Return a context manager that the core enters around run.

        Override it, e.g., to select the numerical library used by
        ViPErLEED while this backend runs. The default does nothing.

        Returns
        -------
        context_manager : contextlib.AbstractContextManager
            The context in which run is executed.
        """
        return nullcontext()


class DeltasBackend(Backend):
    """Base class of the backends for delta amplitudes (section 2)."""

    _role = backend_roles.DELTAS

    @abstractmethod
    def run(self, slab, rpars):
        """Calculate the delta amplitudes.

        Parameters
        ----------
        slab : Slab
            The structure of the calculation. None for a calculation
            with multiple structural domains.
        rpars : Rparams
            The parameters of the calculation. The displacements to be
            calculated are those of the current block of DISPLACEMENTS
            (rpars.search_index).

        Returns
        -------
        None.
        """


class ErrorcalcBackend(Backend):
    """Base class of the backends for error calculations (section 5).

    An error calculation estimates the statistical errors of the
    parameters in DISPLACEMENTS from how the R factor changes when
    they are varied around their best values (e.g., each of them on
    its own, as the TensErLEED backend does).
    """

    _role = backend_roles.ERRORCALC

    @abstractmethod
    def run(self, slab, rpars):
        """Calculate the errors of the parameters in DISPLACEMENTS.

        Parameters
        ----------
        slab : Slab
            The structure of the calculation. None for a calculation
            with multiple structural domains.
        rpars : Rparams
            The parameters of the calculation.

        Returns
        -------
        None.
        """


class PhaseshiftsBackend(Backend):
    """Base class of the backends that calculate phase shifts.

    Phase shifts are calculated during initialization (section 0),
    if no suitable PHASESHIFTS file is available. In a calculation with
    multiple structural domains, they are calculated separately for
    each domain: supports_domains is not used for this role.
    """

    _role = backend_roles.PHASESHIFTS

    @abstractmethod
    def run(self, slab, rpars):
        """Calculate phase shifts for the atoms in `slab`.

        Parameters
        ----------
        slab : Slab
            The structure for which phase shifts are calculated.
        rpars : Rparams
            The parameters of the calculation.

        Returns
        -------
        firstline : str
            The first line of the PHASESHIFTS file.
        phaseshifts : list
            The phase shifts, in the same format as returned by
            viperleed.calc.files.phaseshifts.readPHASESHIFTS.
        """


class RefcalcBackend(Backend):
    """Base class of the backends for reference calculations.

    Reference calculations run in section 1 and during the full-dynamic
    optimization (section 6).
    """

    _role = backend_roles.REFCALC

    @abstractmethod
    def run(self, slab, rpars, parent_dir=None):
        """Run a reference calculation.

        Parameters
        ----------
        slab : Slab
            The structure to be calculated. None for a calculation with
            multiple structural domains.
        rpars : Rparams
            The parameters of the calculation.
        parent_dir : Path, optional
            The directory of the main calculation, if the reference
            calculation runs in a subfolder of it (e.g., during a
            full-dynamic optimization). User updates of PARAMETERS
            (e.g., STOP) should be looked for there. If None, the
            current directory. Default is None.

        Returns
        -------
        None.
        """


class SearchBackend(Backend):
    """Base class of the backends for structure searches (section 3).

    A search backend owns the search unit: the structure search
    (section 3), and the calculation of the I(V) curves of the best
    structure found (superpos, section 31) that is used for its R
    factor (section 12). Section 31 runs automatically after a search,
    and can also be requested on its own in RUN: both run the
    superpos method of the search backend. The R factor (section 12)
    is calculated by the core.

    Attributes
    ----------
    includes_superpos_and_rfactor : bool
        Whether the run method also calculates the I(V) curves of the
        best structure found and their R factor, i.e., the work of
        sections 31 and 12 that otherwise follow a search. If True,
        run must store the R factor in rpars.last_R, and the core does
        not run sections 31 and 12 after a search. Default is False.
    requires_deltas : bool
        Whether the search needs the delta amplitudes of section 2.
        If False, section 2 does not run before searches: a section 2
        that comes before a search in RUN is skipped (e.g., RUN = 1-3
        runs sections 0, 1, and 3), with a warning if users listed it
        explicitly. Section 2 still runs if no search follows it
        (e.g., RUN = 1-2). Default is True.
    """

    includes_superpos_and_rfactor = False
    requires_deltas = True
    _bool_attributes = (
        *Backend._bool_attributes,
        'includes_superpos_and_rfactor',
        'requires_deltas',
        )
    _role = backend_roles.SEARCH

    @classmethod
    def can_run_superpos(cls):
        """Return whether this backend can run superpos on its own.

        Returns
        -------
        bool
            True if the superpos method is implemented, i.e., if
            sections 31 and 12 can run without a search before them.
        """
        return cls.superpos is not SearchBackend.superpos

    @abstractmethod
    def run(self, slab, rpars):
        """Run the structure search for one block of DISPLACEMENTS.

        Parameters
        ----------
        slab : Slab
            The structure of the calculation. None for a calculation
            with multiple structural domains. At the end, it should
            hold the best structure found.
        rpars : Rparams
            The parameters of the calculation. The block of
            DISPLACEMENTS to be optimized is rpars.search_index.

        Returns
        -------
        None.
        """

    def superpos(self, slab, rpars):
        """Calculate the I(V) curves of the best structure (section 31).

        The curves are calculated from the delta amplitudes, for the
        best structure found by the last search or, if no search ran
        before, for the one in the search output files of an earlier
        calculation. Override this method unless the run method also
        calculates superpos and the R factor (i.e., if
        includes_superpos_and_rfactor is False). The default raises
        BackendError.

        Parameters
        ----------
        slab : Slab
            The structure of the calculation. None for a calculation
            with multiple structural domains.
        rpars : Rparams
            The parameters of the calculation.

        Returns
        -------
        None.

        Raises
        ------
        BackendError
            If this backend cannot run superpos on its own.
        """
        raise BackendError(
            f'Search backend {self.name!r} cannot run superpos on its own.'
            )
