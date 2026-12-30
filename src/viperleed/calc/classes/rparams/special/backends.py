"""Module backends of viperleed.calc.classes.rparams.special.

Defines the Backends class, which holds the backends selected via
the BACKEND parameter, one for each role.
"""

__authors__ = (
    'Michele Riva (@michele-riva)',
    )
__copyright__ = 'Copyright (c) 2019-2026 ViPErLEED developers'
__created__ = '2026-12-12'
__license__ = 'GPLv3+'

from viperleed.calc.backends import registry
from viperleed.calc.backends import roles as backend_roles
from viperleed.calc.backends.errors import UnknownBackendError

from .base import SpecialParameter


class Backends(dict, SpecialParameter, param='BACKEND'):
    """The names of the backends selected, as {role: name}.

    It is a dict, except that its keys can only be known roles (a
    ValueError is raised otherwise, e.g., for a mistyped role in a
    preset), and that looking up a role that has no backend selected
    raises UnknownBackendError rather than KeyError.
    """

    def __init__(self, *args, **kwargs):
        """Initialize instance from the same arguments as a dict."""
        super().__init__()
        self.update(*args, **kwargs)

    def __missing__(self, role):
        """Complain that no backend is selected for `role`."""
        self._check_role(role)
        raise UnknownBackendError(
            f'No {role} backend is selected. Select one via '
            f'BACKEND {role} = <name>.'
            )

    def __setitem__(self, role, name):
        """Select backend `name` for `role`, if `role` is known."""
        self._check_role(role)
        super().__setitem__(role, name)

    def get_backend(self, role):
        """Return an instance of the backend selected for `role`.

        Raises
        ------
        ValueError
            If `role` is not one of the known roles.
        UnknownBackendError
            If no backend is selected for `role`, or if the one
            selected is not available.
        """
        return self.get_class(role)()

    def get_class(self, role):
        """Return the class of the backend selected for `role`.

        Raises
        ------
        ValueError
            If `role` is not one of the known roles.
        UnknownBackendError
            If no backend is selected for `role`, or if the one
            selected is not available.
        """
        return registry.get_backend_class(role, self[role])

    def setdefault(self, role, name=None):
        """Select `name` for `role`, unless a backend is selected."""
        if role not in self:
            self[role] = name
        return self[role]

    def update(self, *args, **kwargs):
        """Select backends from the same arguments as dict.update."""
        for role, name in dict(*args, **kwargs).items():
            self[role] = name

    @staticmethod
    def _check_role(role):
        """Raise ValueError if `role` is not a known role."""
        if role not in backend_roles.ROLES:
            raise ValueError(
                f'Unknown backend role {role!r}. Known roles are: '
                + ', '.join(backend_roles.ROLES)
                )
